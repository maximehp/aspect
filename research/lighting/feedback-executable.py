"""Offline nested Galerkin feedback test on clear parallel rectangular sheets.

uv run --with numpy --with scipy --with python-flint research/lighting/feedback-executable.py
No stored finite grade represents the continuum. Measurements use binary64.
"""
from fractions import Fraction
import json
import math
import resource
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

from flint import arb, ctx
import numpy as np
from scipy.linalg import cholesky, cho_solve, solve_triangular

ROOT = Path(__file__).resolve().parents[2]


@dataclass(frozen=True)
class Face:
    bounds: tuple
    gain: float
    side: int


def studio():
    program = """import {buildRoom} from './src/room.js';
    const scene = buildRoom({slats:1, angle:24*Math.PI/180});
    console.log(JSON.stringify(['north-wall','print-paper'].map(
        id => scene.rectangles.find(r => r.id === id))));"""
    wall, paper = json.loads(subprocess.check_output(
        ["node", "--input-type=module", "-e", program], cwd=ROOT))
    faces = []
    for side, record in enumerate([wall, paper]):
        c = np.array(record["center"])
        d = abs(np.array(record["axisU"])) + abs(np.array(record["axisV"]))
        faces.append(Face((c[0]-d[0], c[0]+d[0], c[1]-d[1], c[1]+d[1]),
                          record["color"][0], side))
    return faces, abs(wall["center"][2]-paper["center"][2])


def haar(lo, hi, index):
    """Endpoint coefficients for one normalized interval constant or Haar wavelet."""
    if index == 0:
        return np.array([lo, hi, hi]), np.array([-1., 1., 0.]) / math.sqrt(hi-lo)
    base = 2**(index.bit_length()-1)
    length = (hi-lo)/base
    start = lo+(index-base)*length
    return (np.array([start, start+length/2, start+length]),
            np.array([-1., 2., -1.])/math.sqrt(length))


def modes(faces, old_width, width):
    return [(face, haar(x0, x1, i), haar(y0, y1, j))
            for face in faces for x0, x1, y0, y1 in [face.bounds]
            for i in range(width) for j in range(width) if max(i,j) >= old_width]


def primitive(x, y, h):
    # Differentiating twice in each coordinate gives the physical K_h.
    a = np.hypot(h, x)
    b = np.hypot(h, y)
    return (y*a*np.arctan(y/a)+x*b*np.arctan(x/b)
            -h*h/2*np.log(h*h+x*x+y*y))/(2*np.pi)


def exchange(rows, cols, h):
    """Exact 4D rectangle coupling by corner arithmetic, evaluated in binary64."""
    result = np.zeros((len(rows), len(cols)))
    for side in (0, 1):
        ii = [i for i, (f, *_) in enumerate(rows) if f.side == side]
        jj = [j for j, (f, *_) in enumerate(cols) if f.side != side]
        if not ii or not jj:
            continue
        r = [rows[i] for i in ii]
        c = [cols[j] for j in jj]
        def axis_pairs(k):
            x, u = np.array([m[k] for m in r]).transpose(1, 2, 0)
            y, v = np.array([m[k] for m in c]).transpose(1, 2, 0)
            return [(a[:, None]-b, p[:, None]*q) for a, p in zip(x, u)
                    for b, q in zip(y, v) if p.any() and q.any()]
        block = sum(w*v*primitive(x, y, h)
                    for x,w in axis_pairs(1) for y,v in axis_pairs(2))
        gains = np.sqrt(np.array([m[0].gain for m in r])[:,None]*
                        np.array([m[0].gain for m in c]))
        result[np.ix_(ii,jj)] = block*gains
    return result


def extend(factor, cross, diag):
    """Append orthonormal modes. Old triangular entries are copied unchanged."""
    if not factor.size:
        return cholesky(diag, lower=True)
    link = solve_triangular(factor, cross, lower=True).T
    last = cholesky(diag-link@link.T, lower=True)
    return np.block([[factor, np.zeros((len(factor), len(last)))], [link, last]])


def load(modes_, half=False):
    # Symmetrized outgoing drive: one on W or only its left half.
    result = []
    for f, (x,w), (y,v) in modes_:
        edge = (f.bounds[0]+f.bounds[1])/2 if half else f.bounds[1]
        result.append(0. if f.side else (w@np.minimum(x,edge))*(v@y)/math.sqrt(f.gain))
    return np.array(result)


def native_bounds():
    # Outward-rounded endpoint evaluation of the exactly aligned square-to-square
    # factor. Length / gap = 4. Continuum bound on the normalized port response.
    ctx.prec = 160
    q = arb(4)
    a = (1+q*q).sqrt()
    view = 2/(arb.pi()*q*q)*(((1+q*q)/(1+2*q*q).sqrt()).log()
                             +2*q*a*(q/a).atan()-2*q*q.atan())
    bound = arb(70)/100*arb(82)/100*view**2
    assert bound > arb(2292958080)/10**10

    # A separate positive contribution that actually visits the old paper.
    # All three marked boxes (in millimetres) have area 400 mm².
    j = (-670,-650,2120,2140)
    w = (-647,-627,2120,2140)
    p = (-609,-589,2120,2140)
    def mass(a,b):
        dx = max(abs(a[0]-b[1]),abs(a[1]-b[0]))
        dy = max(abs(a[2]-b[3]),abs(a[3]-b[2]))
        return Fraction(400*7*40**2,22*(40**2+dx*dx+dy*dy)**2)
    old_paper = (Fraction(70,100)*Fraction(82,100)**2*Fraction(92,100)
                 *Fraction(400,160**2)*(mass(j,w)*mass(w,p))**2)
    assert old_paper > Fraction(64,10**12)
    return str(bound),str(old_paper)


def run(faces, h, choose_port):
    frozen = []
    old = []
    lower = np.empty((0,0))
    prev = 0
    start = perf_counter()
    for width in (2,4,8,16):
        new = modes(faces, prev, width)
        cross = -exchange(old, new, h)
        diag = np.eye(len(new))-exchange(new, new, h)
        factor = extend(lower, cross, diag)
        assert np.array_equal(factor[:len(lower),:len(lower)], lower)
        old = old+new
        frozen.append((old, factor, perf_counter()-start))
        lower, prev = factor, width

    # Supply a new ordinary coplanar patch only after freezing the old factors.
    attach = choose_port()
    port = modes([attach], 0, 2)
    results, previous = [], None
    for old, lower, build_time in frozen:
        start = perf_counter()
        link = exchange(old, port, h)
        v = solve_triangular(lower, link, lower=True)
        dressed = v.T@v
        joined_port = cholesky(np.eye(len(port))-dressed, lower=True)
        attach_time = perf_counter()-start
        def apply(b):
            interior = cho_solve((lower, True), b)
            first = link.T@interior
            j = cho_solve((joined_port, True), first)
            settled = interior+cho_solve((lower, True), link@j)
            return first, j, settled

        start_apply = perf_counter()
        b = load(old)
        first, j, u = apply(b)
        b_half = load(old, half=True)
        _, j_half, u_half = apply(b_half)
        elapsed = perf_counter()-start_apply
        # Independent direct assembly and factorization of this finite grade.
        joined = old+port
        system = np.eye(len(joined))-exchange(joined, joined, h)
        rhs = np.vstack((np.column_stack((b,b_half)), np.zeros((len(port),2))))
        bordered = np.column_stack((np.r_[u,j], np.r_[u_half,j_half]))
        direct = np.linalg.solve(system, rhs)
        defect = float(np.max(abs(direct-bordered)))
        residual = float(np.max(abs(system@bordered-rhs)))
        assert max(defect,residual) < 2e-10
        if previous is not None:
            assert np.linalg.eigvalsh(dressed-previous)[0] > -2e-10
        previous = dressed
        area = (attach.bounds[1]-attach.bounds[0])*(attach.bounds[3]-attach.bounds[2])
        scale = math.sqrt(attach.gain/area)
        results.append(dict(old_modes=len(old), new_modes=len(port),
            old_factor_bytes=lower.nbytes, cumulative_old_build_s=build_time,
            attach_s=attach_time, two_drives_s=elapsed, unit_mode_return_gain=dressed[0,0],
            mean_port_first=scale*first[0], mean_port_settled=scale*j[0],
            mean_port_independent_left_drive=scale*j_half[0],
            max_joint_solution_difference=defect, max_joint_equation_residual=residual))
    return results


if __name__ == "__main__":
    print('native continuum bounds (aligned first return and visiting old paper)', *native_bounds())
    faces, h = studio()
    # Second geometry has two disconnected old rear apertures with separate
    # materials, one wall and a gap large relative to the smaller apertures.
    split = [Face((-1.,1.,-.7,.7),.50,0), Face((-.82,-.43,-.34,.13),.75,1),
             Face((.11,.76,.22,.47),.32,1)]
    for label, result in [
        ("native_4cm_unit_drive", run(faces, h, lambda: Face((-.81,-.65,2.07,2.23),.70,1))),
        ("disconnected_backs", run(split,.27, lambda: Face((-.18,.05,-.44,-.28),.61,1)))]:
        print(label, json.dumps(result, indent=2))

    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("peak RSS bytes (both scenes and independent checks)", rss if sys.platform=="darwin" else rss*1024)
