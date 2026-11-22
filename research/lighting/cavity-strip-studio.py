"""Independent numerical checks of R20 in the native four-edge lamp cavity.

Run from the repository root. Only auxiliary scalar rates enter normal_tables.
The spatial mesh, finite-degree reciprocal and physical solves in main are
verification tools. They do not construct a renderer illumination field.
"""

import argparse
import itertools
import json
import subprocess
import time
from time import perf_counter

import numpy as np
from numpy.polynomial.chebyshev import chebinterpolate
from scipy import fft, linalg, special
from scipy.sparse.linalg import LinearOperator, cg

h = 0.04
rp = 0.92
rw = 0.82
q = rp * rw


def studio(angle):
    command = (
        "import {buildRoom} from './src/room.js'; "
        "console.log(JSON.stringify(buildRoom({slats:1, angle:Number(process.argv[1])*Math.PI/180})));"
    )
    return json.loads(
        subprocess.check_output(
            ["node", "--input-type=module", "-e", command, "--", str(angle)]
        )
    )


def normal_tables(xs, L, mus, q, du=0.115, degree=3):
    # Rates and weights apply only to the scalar auxiliary frequency integrals.
    v = np.arange(np.floor(-28 / du), np.ceil(4.25 / du) + 1) * du
    r = np.exp(v)
    n = len(v)
    u = np.arange(np.floor(-34 / du), np.ceil(17 / du) + 1) * du
    t = np.exp(u)
    m = len(u)
    theta = 0.20
    phi = 0.42
    gamma = np.exp(1j * theta)
    z = gamma * r
    orient = np.array([-1j * gamma, (-1j * gamma).conj()])
    rates = (orient[:, None] * r[None, :]).ravel()
    loglen = fft.next_fast_len(3 * n - 2)
    lag = np.arange(1 - n, n) * du
    T = {}
    for i in range(2):
        for j in range(2):
            val = np.where(
                lag > 0,
                np.exp(-lag) / (orient[i] + orient[j] * np.exp(-lag)),
                1 / (orient[i] * np.exp(lag) + orient[j]),
            )
            T[i, j, 1] = fft.fft(val, loglen)
            T[i, j, 2] = fft.fft(val**2, loglen)

    def cauchy(b, power=1):
        b = np.asarray(b)
        shape = b.shape
        f = fft.fft(b.reshape(2, n, -1) / r[None, :, None] ** power, loglen, axis=1)
        ret = [
            fft.ifft(
                T[i, 0, power][:, None] * f[0] + T[i, 1, power][:, None] * f[1], axis=0
            )[n - 1 : 2 * n - 1]
            for i in range(2)
        ]
        return np.array(ret).reshape(shape)

    def mvalue(mu, z):
        w = np.sqrt(mu * mu + z * z)
        out = np.zeros_like(w)
        ok = w.real < 700
        out[ok] = w[ok] * special.kv(1, w[ok])
        return out**2

    directions = [np.exp(1j * phi), -np.exp(-1j * phi)]
    # W(iz) and W(-iz) by Cauchy sums on the same inner contours.
    off = v[0] - u[0]
    di = np.arange(1 - m, n) * du + off
    length = fft.next_fast_len(n + 2 * m - 2)
    F = {
        (sg, j): fft.fft(1 / (sg * gamma * np.exp(di) - nu), length)
        for sg in (-1, 1)
        for j, nu in enumerate(directions)
    }
    ph = np.exp(-rates[:, None] * xs[None, :])
    pr = np.exp(-rates[:, None] * (L - xs[None, :]))
    Lrate = np.exp(-rates * L)
    tabs = []
    norm = []
    start = perf_counter()
    for mu in mus:
        sq = (mu * special.kv(1, mu)) ** 2 if mu > 0 else 1.0
        l0 = np.log1p(-q * sq)
        logs = []
        for nu in directions:
            y = t * nu
            diff = np.log1p(-q * mvalue(mu, y)) - l0 / (1 + y * y)
            logs.append(fft.fft(diff, length))

        def canonical_factor(sg, log_at_zero, transformed_logs):
            v = log_at_zero / (2 * (1 + sg * 1j * z))
            for j, nu in enumerate(directions):
                v += (
                    (-1) ** j
                    * nu
                    * du
                    / (2j * np.pi)
                    * fft.ifft(F[sg, j] * transformed_logs[j])[m - 1 : m + n - 1]
                )
            return np.exp(v)

        sym = mvalue(mu, z)
        WA, WB = canonical_factor(1, l0, logs), canonical_factor(-1, l0, logs)

        def pair(x):
            return np.r_[x, x.conj()]

        b = pair(du * z / (2 * np.pi) * q * sym / WA)
        eta = (
            pair(
                du * z / (2 * np.pi) * (q * sym * WB / WA - q * sq / (1 - 1j * z) ** 2)
            )
            * Lrate
        )
        # Traces of the Cauchy matrix use ZK+KZ=ss^T; no dense matrix powers.
        ss = np.sqrt(eta)
        vectors = [ss]
        for j in range(degree - 1):
            vectors.append(ss * cauchy(ss * vectors[-1]))
        trace = [0.0]
        for j in range(1, degree + 1):
            if j % 2:
                trace.append(
                    sum(
                        (-1) ** l
                        * np.sum(vectors[l] * vectors[j - 1 - l] / (2 * rates))
                        for l in range(j)
                    )
                )
            else:
                trace.append(
                    sum(
                        (-1) ** l
                        * (ss * vectors[l])
                        @ cauchy(ss * vectors[j - 2 - l], 2)
                        for l in range(j - 1)
                    )
                )
        e = [1.0]
        for j in range(1, degree + 1):
            e.append(
                sum((-1) ** (k - 1) * trace[k] * e[j - k] for k in range(1, j + 1)) / j
            )
        corr = np.zeros((len(xs), len(xs)), complex)
        for sign in [-1, 1]:
            V = b[:, None] * (ph + sign * pr)
            CV = cauchy(V)
            G = ss[:, None] * CV
            E = G.copy()
            poly = G.copy()
            for j in range(1, degree):
                E = e[j] * G - ss[:, None] * cauchy(ss[:, None] * E)
                poly += sign**j * E
            corr -= 0.5 * (
                V.T @ CV
                - sign * G.T @ poly / sum(sign**j * ee for j, ee in enumerate(e))
            )
        tabs.append(corr.real)
        norm.append(np.sum(abs(eta) / (2 * rates.real)))
    return tabs, norm, perf_counter() - start


def clear_wall(x, y, scene):
    lamp = np.asarray(scene["lightPosition"])
    X, Y = np.broadcast_arrays(x, y)
    delta = np.array(
        [X.ravel() - lamp[0], Y.ravel() - lamp[1], np.full(X.size, -4.4 - lamp[2])]
    )
    ok = np.ones(X.size, dtype=bool)
    for rect in scene["rectangles"]:
        if rect["id"] == "north-wall":
            continue
        u, v, c = map(np.asarray, (rect["axisU"], rect["axisV"], rect["center"]))
        normal = np.cross(u, v)
        dn = normal @ delta
        t = np.divide(
            normal @ (c - lamp), dn, out=np.full(X.size, 2.0), where=abs(dn) > 1e-15
        )
        p = (lamp - c)[:, None] + t * delta
        ok &= ~(
            (t > 1e-10)
            & (t < 1 - 1e-10)
            & (abs(u @ p) <= u @ u)
            & (abs(v @ p) <= v @ v)
        )
    for box in scene["roundedBoxes"]:
        rot = np.asarray(box["axes"])
        o = rot @ (lamp - np.asarray(box["center"]))
        d = rot @ delta
        rad = box["radius"]
        half = np.array(box["halfSize"]) - rad
        stops = np.empty((8, X.size))
        stops[0] = 0
        stops[7] = 1
        for i in range(3):
            for j, sign in enumerate((-1, 1)):
                np.divide(
                    sign * half[i] - o[i],
                    d[i],
                    out=stops[1 + 2 * i + j],
                    where=abs(d[i]) > 1e-15,
                )
                stops[1 + 2 * i + j, abs(d[i]) <= 1e-15] = 0
        np.clip(stops, 0, 1, out=stops)
        stops.sort(axis=0)
        for low, hi in itertools.pairwise(stops):
            mid = o[:, None] + d * ((low + hi) / 2)
            mask = abs(mid) > half[:, None]
            aa = d * mask
            bb = (o[:, None] - np.sign(mid) * half[:, None]) * mask
            den = (aa * aa).sum(axis=0)
            t = np.maximum(
                low,
                np.minimum(
                    hi,
                    np.divide(
                        -(aa * bb).sum(axis=0), den, out=low.copy(), where=den > 0
                    ),
                ),
            )
            val = np.maximum(abs(o[:, None] + t * d) - half[:, None], 0)
            ok &= ~((val * val).sum(axis=0) <= rad**2)
    return ok.reshape(X.shape)


def floor_port(paper, x, y, step, scene):
    """Compare reciprocal spectral delivery of real paper light with the native floor kernel."""
    floor_red = next(
        face["color"][0] for face in scene["rectangles"] if face["id"] == "floor"
    )
    gap = 0.04
    receiver_x, receiver_depth = -0.5, 0.02
    points = (x[:, None] - receiver_x) ** 2 + y[None, :] ** 2 + receiver_depth**2
    normal = floor_red * step**2 * paper * y[None, :] / np.pi
    original_point = np.sum(normal * receiver_depth / points**2)

    # Integrate the native optical kernel first over z, then over floor x.
    def primitive(scale):
        return (
            np.arctan((3.4 - x[:, None]) / scale)
            - np.arctan((-3.4 - x[:, None]) / scale)
        ) / scale

    original_area = np.sum(normal * (primitive(y) - primitive(np.hypot(y, gap))) / 2)
    node, weight = special.roots_legendre(88)
    radial_node, radial_weight = special.roots_legendre(14)
    value, area = 0.0, 0.0
    for lo, hi in itertools.pairwise([0.0, 0.5, 2.0, 6.0, 12.0, 23.0, 40.0, 64.0]):
        for t, dt in zip(radial_node, radial_weight):
            omega = (lo + hi + t * (hi - lo)) / 2
            xi = omega * node
            rho = omega * np.sqrt(1 - node**2)
            # Only this validation obtains the source moment from a mesh.
            along_x = paper @ (y * np.exp(-omega * y))
            moment = step**2 * (np.exp(-1j * xi[:, None] * x) @ along_x)
            measure = floor_red * dt * (hi - lo) / 2 * omega * weight / (4 * np.pi)
            value += np.sum(
                measure
                * rho
                * special.j1(rho * receiver_depth)
                * (np.exp(1j * xi * receiver_x) * moment).real
            )
            area += np.sum(
                measure
                * (1 - special.j0(rho * gap))
                * 6.8
                * np.sinc(3.4 * xi / np.pi)
                * moment.real
            )
    print(
        "paper-to-floor point and whole strip",
        value,
        area,
        "maximum original-kernel difference",
        max(abs(value - original_point), abs(area - original_area)),
    )
    assert max(abs(value - original_point), abs(area - original_area)) < 1e-12


def main(step, direct, angle, additional_colors):
    scene = studio(angle)
    start = time.perf_counter()
    # align all four actual boundaries using independently uniform subintervals
    # for this oracle use step dividing all rectangle endpoints.
    nx, ny = round(6.8 / step), round(3.7 / step)
    x = -3.4 + (np.arange(nx) + 0.5) * step
    y = (np.arange(ny) + 0.5) * step
    X, Y = np.meshgrid(x, y, indexing="ij")
    # Integrate the authored source on a 4 by 4 subgrid, including its true curved shadow.
    f = np.zeros_like(X)
    for i in range(4):
        for j in range(4):
            xx = X + step * ((i + 0.5) / 4 - 0.5)
            yy = Y + step * ((j + 0.5) / 4 - 0.5)
            f += (
                clear_wall(xx, yy, scene)
                * rw
                * 30
                * 5.6
                / (5.6**2 + (xx + 5.5) ** 2 + (yy - 3.95) ** 2) ** 1.5
                / 16
            )
    ix = np.where((x > -0.61) & (x < 1.11))[0]
    iy = np.where((y > 0.96) & (y < 2.92))[0]
    ps = np.ix_(ix, iy)
    shape = (len(ix), len(iy))
    sx, sy = fft.next_fast_len(2 * nx), fft.next_fast_len(2 * ny)
    xx = np.minimum(np.arange(sx), sx - np.arange(sx)) * step
    yy = np.minimum(np.arange(sy), sy - np.arange(sy)) * step
    kernel = (
        h * h / np.pi / (h * h + xx[:, None] ** 2 + yy[None, :] ** 2) ** 2 * step**2
    )
    fk = fft.rfft2(kernel)

    def leg(v):
        return fft.irfft2(fft.rfft2(v, s=(sx, sy)) * fk, s=(sx, sy))[:nx, :ny]

    def finite_round(p):
        pad = np.zeros((nx, ny))
        pad[ps] = p
        return q * leg(leg(pad))[ps]

    g = rp * leg(f)[ps]
    # Independent normal Nyström for the reference strip, using its true bulk symbol.
    # y is padded/periodized only in this numerical validation.
    ty = fft.next_fast_len(round(12.0 / step))
    tx = fft.next_fast_len(round(18.0 / step))
    kx = fft.rfftfreq(tx, step) * 2 * np.pi
    ky = fft.rfftfreq(ty, step) * 2 * np.pi
    radius = h * np.hypot(ky[:, None], kx[None, :])
    m = np.ones_like(radius)
    mask = radius > 0
    m[mask] = radius[mask] * special.kv(1, radius[mask])
    coeff = fft.irfft(m * m, n=tx, axis=1)[:, : len(ix)]
    cols = -q * coeff
    cols[:, 0] += 1
    if direct:
        selected = np.where(h * ky < 6.5)[0]
        tables, taus, tabletime = normal_tables(
            (x[ix] + 0.61) / h, 1.72 / h, h * ky[selected], q, du=0.13, degree=3
        )
        # Use the known FULL-PLANE response multiplier for the bulk part.
        bulk = fft.irfft(q * m * m / (1 - q * m * m), n=tx, axis=1)[:, : len(ix)]
        lag = np.abs(np.subtract.outer(np.arange(len(ix)), np.arange(len(ix))))
        for j, c in enumerate(tables):
            tables[j] = np.ascontiguousarray(bulk[j][lag] + step / h * c)
        print(
            "R20 normal frequencies",
            len(tables),
            "setup seconds",
            tabletime,
            "maximum auxiliary mass",
            max(taus),
            flush=True,
        )

    def strip(p, forceoracle=False):
        src = fft.rfft(p, n=ty, axis=1)
        out = src.copy()
        for i, s in enumerate(src.T):
            if direct and not forceoracle and i < len(tables):
                out[:, i] = s + tables[i] @ s
            elif direct and not forceoracle and i >= len(tables):
                if h * ky[i] < 13:
                    out[:, i] = s + bulk[i][lag] @ s
            elif h * ky[i] < 15:
                out[:, i] = linalg.solve_toeplitz(cols[i], s, check_finite=False)
        return fft.irfft(out, n=ty, axis=1)[:, : shape[1]]

    def errorop(p):
        b = strip(p)
        return b - finite_round(b) - p

    def actualpaper(p, x0, y0):
        # reconstruct at free native position by direct evaluation of the finite wall leg
        pad = np.zeros_like(f)
        pad[ps] = p
        wall = f + rw * leg(pad)
        return rp * (
            h
            * h
            / np.pi
            * step**2
            * np.sum(wall / (h * h + (X - x0) ** 2 + (Y - y0) ** 2) ** 2)
        )

    points = [(0.25, 1.94), (-0.58, 0.99), (-0.609, 0.961), (1.11, 2.92)]

    def observ(p):
        return np.array([actualpaper(p, *pt) for pt in points])

    ref, info = cg(
        LinearOperator(
            (g.size, g.size),
            matvec=lambda v: (
                v.reshape(shape) - finite_round(v.reshape(shape))
            ).ravel(),
        ),
        g.ravel(),
        rtol=2e-11,
    )
    ref = ref.reshape(shape)
    print(
        "step",
        step,
        "shapes",
        shape,
        (nx, ny),
        "ref",
        observ(ref),
        "cg",
        info,
        "illum area",
        step**2 * (f > 0).sum(),
        flush=True,
    )
    if direct:
        print(
            "R20 strip drive vs independent normalized strip",
            np.linalg.norm(strip(g) - strip(g, True)) / np.linalg.norm(strip(g, True)),
            flush=True,
        )
    # Test the normalized algebra on the actual physical drive, independently of its trace expansion.
    # Polynomial approximates scalar 1/(1+t) on [0,q/(1-q)], only in this oracle.
    extent = q / (1 - q)
    degree = 20
    co = chebinterpolate(lambda z: 1 / (1 + extent * (1 + z) / 2), degree)
    p = g.copy()
    p0 = co[0] * p
    p1 = 2 / extent * errorop(p) - p
    normed = p0 + co[1] * p1
    for c in co[2:]:
        p2 = (4 / extent) * errorop(p1) - 2 * p1 - p
        normed += c * p2
        p, p1 = p1, p2
    cut = strip(normed)
    bn = strip(g)
    print(
        "uncorrected postleg",
        observ(bn),
        "corrected postleg",
        observ(cut),
        "max probe difference",
        max(abs(observ(cut) - observ(ref))),
        "relative discrete residual",
        np.linalg.norm(cut - finite_round(cut) - g) / np.linalg.norm(g),
        "seconds",
        time.perf_counter() - start,
        flush=True,
    )
    # The eye for this hidden-region test is inside the gap. The light field is
    # held fixed across the native surface and the tilted camera moment.
    sin_tilt = 0.005
    depth = 0.02 * np.sqrt(1 - sin_tilt**2) + sin_tilt * (X[ps] - 0.25)
    camera_weight = 0.02**3 / depth**3

    def region_and_wall(p):
        area = step**2 * np.sum(p)
        projected = step**2 * np.sum(p * camera_weight)
        wall_probes = [(0.25, 1.94), (-0.65, 0.92)]
        wall = []
        for px, py in wall_probes:
            direct_source = (
                clear_wall(px, py, scene)
                * rw
                * 30
                * 5.6
                / (5.6**2 + (px + 5.5) ** 2 + (py - 3.95) ** 2) ** 1.5
            )
            return_kernel = (
                h**2 / np.pi / (h**2 + (X[ps] - px) ** 2 + (Y[ps] - py) ** 2) ** 2
            )
            wall.append(direct_source + rw * step**2 * np.sum(return_kernel * p))
        return np.r_[area, projected, wall]

    print(
        "area, virtual tilted camera, two wall probes",
        region_and_wall(cut),
        "same-mesh max difference",
        max(abs(region_and_wall(cut) - region_and_wall(ref))),
    )

    floor_port(cut, x[ix], y[iy], step, scene)
    if additional_colors:
        faces = {s["id"]: s for s in scene["rectangles"]}
        for channel in (1, 2):
            pw = faces["print-paper"]["color"][channel]
            ww = faces["north-wall"]["color"][channel]
            drive_scale = (ww * scene["lampRGB"][channel]) / (rw * scene["lampRGB"][0])
            rhs = g * (pw / rp) * drive_scale
            scale = (pw * ww) / q
            operator = LinearOperator(
                (g.size, g.size),
                matvec=lambda v, scale=scale: (
                    v.reshape(shape) - scale * finite_round(v.reshape(shape))
                ).ravel(),
            )
            solution, flag = cg(operator, rhs.ravel(), rtol=2e-11)
            if flag:
                raise ArithmeticError("Independent chromatic solve did not converge")
            pc = solution.reshape(shape)
            pad = np.zeros_like(f)
            pad[ps] = pc
            wc = drive_scale * f + ww * leg(pad)
            probes = [
                pw
                * h**2
                * step**2
                / np.pi
                * np.sum(wc / (h * h + (X - px) ** 2 + (Y - py) ** 2) ** 2)
                for px, py in points
            ]
            print(
                "original color",
                channel,
                "paper",
                probes,
                "area",
                step**2 * pc.sum(),
                "tilted camera",
                step**2 * np.sum(pc * camera_weight),
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", type=float, choices=(0.01, 0.005), default=0.01)
    parser.add_argument(
        "--reference-strip",
        action="store_true",
        help="use a physical normal solve in the strip check",
    )
    parser.add_argument("--angle", type=float, default=24.0)
    parser.add_argument("--additional-colors", action="store_true")
    args = parser.parse_args()
    main(args.step, not args.reference_strip, args.angle, args.additional_colors)
