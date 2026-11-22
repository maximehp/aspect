"""Offline whole/split attachment test. Input files must be frozen before attachment.

Run the two freeze commands in TRANSPORT.md, then pass the JSON and NPZ paths.
The continuum JSON has no settled response evaluator. The NPZ is a midpoint
negative control. The optional physical reference reads the authored scene anew.
"""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import runpy

import mpmath as mp
import numpy as np
from scipy import fft, linalg
from scipy.sparse.linalg import LinearOperator, cg


ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "benchmarks/frozen-cavity-attachment.json"
GAINS = (0., .35, .70)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def corners(lo, hi):
    return [complex(x, y) for x, y in ((lo, 2.07), (hi, 2.07), (hi, 2.23), (lo, 2.23))]


def bare_patch(h):
    primitive = runpy.run_path(str(ROOT / "scripts/check-finite-cavity.py"))
    a, b = complex(-.754, 2.107), complex(-.689, 2.176)
    apertures = [corners(-.81, -.65), corners(-.81, -.73), corners(-.73, -.65)]
    with mp.workdps(40):
        whole, left, right = [primitive["wall_eliminated"](a, b, v, h) for v in apertures]
        error = abs(whole-left-right)
    direct = primitive["area_check"](a, b, apertures[0], h, 26)
    assert error < 1e-32 and abs(float(whole)-direct) < 1e-11
    return dict(geometric_kernel=float(whole), split_error=float(error), quadrature=float(direct))


def attachment(lo, hi):
    # Endpoints in centimetres. Exact integer lattice labels make the coarse
    # whole and split verification rules share every midpoint and area weight.
    u = np.arange(3*lo+2, 3*hi, 4)/300
    v = np.arange(3*207+2, 3*223, 4)/300
    return np.stack(np.meshgrid(u, v, indexing="ij"), axis=-1).reshape(-1, 2)


def continuum_witness():
    # All rectangle coordinates and the gap are in millimetres in this bound.
    lit = (-631, -611, 980, 1000)
    left, right = (-750, -730, 2080, 2100), (-730, -710, 2080, 2100)
    middle, out = (-740, -720, 2080, 2100), (-631, -611, 2080, 2100)
    hidden = (-609, -589, 2080, 2100)
    def mass(dst, src):
        dx = max(abs(dst[0]-src[1]), abs(dst[1]-src[0]))
        dy = max(abs(dst[2]-src[3]), abs(dst[3]-src[2]))
        return Fraction(7*(src[1]-src[0])*(src[3]-src[2])*40**2,
                        22*(40**2+dx*dx+dy*dy)**2)
    rp, rw = Fraction(92,100), Fraction(82,100)
    values = {}
    for r in (Fraction(35,100), Fraction(70,100)):
        seed = r*mass(left, lit)/4
        ab = rw*mass(middle, left)*r*mass(right, middle)
        ba = rw*mass(middle, right)*r*mass(left, middle)
        loop = ab*ba
        assert 0 < loop < 1
        point = seed*loop/(1-loop)*rw*mass(out, left)*rp*mass(hidden, out)
        # The normalized projection weight exceeds one across the hidden box.
        values[str(float(r))] = [float(point), float(point/2500)]
    return values


def coarse(file, api):
    with np.load(file) as f:
        p, w, pa, wa, A, G, p0, w0, e, rp, rw, h = [
            f[k] for k in ("p", "w", "pa", "wa", "A", "G", "p0", "w0", "direct", "rp", "rw", "h")]
    ja = 1/75**2

    def connect(lo, hi):
        pts = attachment(lo, hi)
        C = api["common"].kernel(w, pts, h)*np.sqrt(wa*ja)
        Yp = G @ (rp*rw*(A.T @ C))
        Yw = rw*(C+A @ Yp)
        return dict(C=C, Yp=Yp, Yw=Yw, D=C.T @ Yw, g=C.T @ w0)

    def factor(D, r):
        return linalg.cho_factor(np.eye(len(D))-r*D)

    joined = connect(-81, -65)
    rows = api["readouts"](w, p, attachment(-81, -65), wa, pa, ja, h, rp, rw)
    observation = np.stack((rows[0][1], rows[4][1]))/np.sqrt(wa)
    reference = json.loads(ARCHIVE.read_text())["frozen_join"]["rho_cases"]
    out = {}
    for r in GAINS:
        j = linalg.cho_solve(factor(joined["D"], r), r*joined["g"]) if r else np.zeros(144)
        paper, wall = p0+joined["Yp"] @ j, w0+joined["Yw"] @ j
        levels = observation @ wall
        readings = reference[str(r)]["values"]
        assert max(abs(levels-np.array([readings[1], readings[7]]))) < 2e-11
        residual = max(np.max(abs(paper-rp*(A.T @ wall))),
                       np.max(abs(wall-np.sqrt(wa)*e-rw*(A @ paper+joined["C"] @ j))),
                       np.max(abs(j-r*(joined["C"].T @ wall))))
        assert residual < 2e-13
        orders = {}
        for first, second in (((-81, -73), (-73, -65)), ((-73, -65), (-81, -73))):
            # Settle the first half before building the second connector. Its
            # stored factor handles the light that the second half sends back.
            a = connect(*first)
            fa = factor(a["D"], r)
            ja0 = linalg.cho_solve(fa, r*a["g"])
            b = connect(*second)
            Dab, Dba = a["C"].T @ b["Yw"], b["C"].T @ a["Yw"]
            return_to_a = linalg.cho_solve(fa, r*Dab)
            fb = factor(b["D"] + Dba @ return_to_a, r)
            jb = linalg.cho_solve(fb, r*(b["g"]+Dba @ ja0))
            ja_total = ja0+return_to_a @ jb
            ps = p0+a["Yp"] @ ja_total+b["Yp"] @ jb
            ws = w0+a["Yw"] @ ja_total+b["Yw"] @ jb
            # Mark the portion originally driven on A (linearity). Send it to
            # B and back to A at least once. B-only initial drive is separate.
            jb_from_a = linalg.cho_solve(fb, r*(Dba @ ja0))
            ja_back = return_to_a @ jb_from_a
            fb_alone = factor(b["D"], r)
            jb_after_back = linalg.cho_solve(fb_alone, r*(Dba @ ja_back))
            tag_wall = a["Yw"] @ ja_back+b["Yw"] @ jb_after_back
            jb_alone = linalg.cho_solve(fb_alone, r*b["g"])
            mixed = observation @ (ws-w0-a["Yw"] @ ja0-b["Yw"] @ jb_alone)
            paper_error = float(np.max(abs(ps-paper))/np.sqrt(pa))
            camera_error = float(abs(observation[1] @ (ws-wall)))
            tagged = observation @ tag_wall
            assert paper_error < 1e-12 and camera_error < 1e-14
            assert not r or (min(mixed) > 0 and min(tagged) > 0)
            orders[str(first)] = dict(max_abs_paper=float(paper_error), camera_error=camera_error,
                                      first_second_first=tagged.tolist(), mixed=mixed.tolist())
        out[str(r)] = dict(hidden_and_clip=levels.tolist(), orders=orders,
                           original_equation_residual=float(residual))
    return out


def physical(api):
    # Separate 1 cm reference. Solve in the combined rear-plane coordinates
    # with the original masked flights and compare with archived wall iteration.
    common = api["common"]
    strip = common.load_strip()
    scene = strip.studio(24)
    h, rp, rw = strip.h, strip.rp, strip.rw
    step = .01
    x, y = np.meshgrid(-3.4+step*(np.arange(680)+.5), step*(np.arange(370)+.5), indexing="ij")
    P = (x>-.61)&(x<1.11)&(y>.96)&(y<2.92)
    J = (x>-.81)&(x<-.65)&(y>2.07)&(y<2.23)
    left, right = J&(x<-.73), J&(x>=-.73)
    shape = tuple(fft.next_fast_len(2*n) for n in x.shape)
    dx, dy = [step*np.minimum(np.arange(n), n-np.arange(n)) for n in shape]
    symbol = fft.rfft2(step**2*h*h/(np.pi*(h*h+dx[:,None]**2+dy**2)**2))

    def flight(v):
        return fft.irfft2(fft.rfft2(v, s=shape)*symbol, s=shape)[:len(x), :x.shape[1]]

    drive = np.zeros_like(x)
    for u in (np.arange(4)+.5)/4-.5:
        for v in (np.arange(4)+.5)/4-.5:
            drive += common.lamp_at_wall(strip, x+u*step, y+v*step, scene)/16
    coords = np.stack((x.ravel(), y.ravel()), axis=1)
    rows = api["readouts"](coords, coords[P.ravel()], coords[J.ravel()], step**2, step**2,
                           step**2, h, rp, rw)
    read = np.stack((rows[0][1], rows[4][1]))
    supply = flight(drive)

    def case(coating):
        mask = coating > 0
        v = np.sqrt(coating[mask])
        def to_wall(z):
            f = np.zeros_like(x)
            f[mask] = v*z
            return rw*flight(f)
        def act(z):
            return z-v*flight(to_wall(z))[mask]
        matrix = LinearOperator((len(v), len(v)), dtype=float, matvec=act)
        rear, status = cg(matrix, v*supply[mask], rtol=5e-13, atol=0.)
        assert status == 0
        return read @ (drive+to_wall(rear)).ravel()

    base = case(rp*P)
    out = {}
    reference = json.loads(ARCHIVE.read_text())["physical_10mm"]["rho_cases"]
    for r in GAINS:
        both = case(rp*P+r*J) if r else base
        mixed = both-case(rp*P+r*left)-case(rp*P+r*right)+base if r else np.zeros(2)
        assert max(abs(both-np.array(reference[str(r)]["values"])[[1,7]])) < 2e-10
        assert not r or min(mixed) > 0
        out[str(r)] = dict(hidden_and_clip=both.tolist(), mixed=mixed.tolist())
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("continuum", type=Path)
    parser.add_argument("midpoint", type=Path)
    parser.add_argument("--physical", action="store_true")
    args = parser.parse_args()
    old = (digest(args.continuum), digest(args.midpoint))
    assert old[0] == "9e1954bd7382ef77dfd86637b325a1f2401c7000eaf9ec43066963b692de4cb5"
    descriptor = json.loads(args.continuum.read_text())
    gap = abs(descriptor["paper"]["center"][2]-descriptor["wall"]["center"][2])
    api = runpy.run_path(str(ROOT / "research/lighting/attach-cavity-reference.py"))
    results = dict(sha256=old, bare=bare_patch(gap), witness=continuum_witness(),
                   coarse=coarse(args.midpoint, api))
    if args.physical:
        results["physical_10mm"] = physical(api)
    assert old == (digest(args.continuum), digest(args.midpoint))
    print(json.dumps(results, indent=2))
