"""Compare the spatial Schur kernel against independent area integration."""

from pathlib import Path
import argparse, json, runpy, math, time
from fractions import Fraction as Q
import mpmath as mp
from flint import ctx, arb_poly
from scipy.integrate import quad
import numpy as np
from concurrent.futures import ProcessPoolExecutor

base = Path(__file__).resolve().parents[1]
conic = runpy.run_path(base / "research/lighting/conic-lamp.py")
two = runpy.run_path(base / "research/lighting/two-pole-aperture.py")
ref = runpy.run_path(base / "scripts/check-studio-curved-weight.py")
dom = conic["domain"]


def num(a):
    if hasattr(a, "mid"):
        v = a.mid().fmpq()
        return mp.mpf(int(v.p)) / int(v.q)
    v = Q(a)
    return mp.mpf(v.numerator) / v.denominator


def vector(a):
    return mp.matrix([num(x) for x in a])


def normalized(v):
    return v / mp.norm(v)


def cross(a, b):
    return mp.matrix(
        [
            a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
            for i in range(3)
        ]
    )


def triangles(cells):
    for c in cells:
        for i in range(1, len(c["poly"]) - 1):
            tri = [c["poly"][j] for j in [0, i, i + 1]]
            P = [[Q(int(y), int(x[3])) for y in x[:3]] for x in tri]
            if any(
                (P[1][i] - P[0][i]) * (P[2][j] - P[0][j])
                != (P[1][j] - P[0][j]) * (P[2][i] - P[0][i])
                for i, j in [(0, 1), (1, 2), (2, 0)]
            ):
                yield tri, P, c


def bands(tri, c, solids):
    return dom["aperture"](
        [dom["make_leg"](solids[l["owner"]], l["eye"], tri) for l in c["cuts"]]
    )[0]


def check(job):
    rec, solids = job
    info = {
        k: rec[k]
        for k in ["source", "receiver", "other", "native", "side", "p", "q", "n", "m"]
    }
    with ctx.workprec(320), mp.workdps(75):
        w = normalized(vector(rec["sheetNormal"]))
        i = min(range(3), key=lambda k: abs(w[k]))
        h = mp.matrix(3, 1)
        h[i] = 1
        u = normalized(cross(w, h))
        v = cross(w, u)
        # Any point on the exact intermediate plane fixes an origin.
        c = next(triangles(rec["reference"]))[1][0]
        o = vector(c)

        def chart(z):
            return tuple(mp.fdot(z, k) for k in (u, v, w))

        pos = [chart(vector(rec[k]) - o) for k in ("p", "q")]
        ns = [chart(normalized(vector(rec[k]))) for k in ("n", "m")]
        if not all(p[2] > 0 for p in pos):
            raise ValueError("Wrong physical side")

        def xy(p):
            a, b, _ = chart(vector(p) - o)
            return mp.mpc(a, b)

        arcs = []
        for tri, P, cell in triangles(rec["cells"]):
            z = list(map(xy, P))
            det = mp.im(mp.conj(z[1] - z[0]) * (z[2] - z[0]))
            ori = (1 if det > 0 else -1) * cell["weight"]
            if not cell["cuts"]:
                for a, b in zip(z, z[1:] + z[:1]):
                    if ori < 0:
                        a, b = b, a
                    arcs.extend([([a, b - a], [1])] * abs(ori))
                continue
            b = bands(tri, cell, solids)
            for X, Y, W, line, sg in conic["edges"](
                [[0, 0, 0], [0, 1, 0], [0, 0, 1]], 0, b
            ):
                t = arb_poly([-1, 2]) if ori * sg > 0 else arb_poly([1, -2])
                if line:
                    pts = [
                        z[0]
                        + (z[1] - z[0]) * num(X(t(k)) / W(t(k)))
                        + (z[2] - z[0]) * num(Y(t(k)) / W(t(k)))
                        for k in [0, 1]
                    ]
                    if pts[0] != pts[1]:
                        arcs.extend([([pts[0], pts[1] - pts[0]], [1])] * abs(ori))
                    continue
                x, y, d = X(t), Y(t), W(t)
                Z = [
                    z[0] * num(d[j])
                    + (z[1] - z[0]) * num(x[j])
                    + (z[2] - z[0]) * num(y[j])
                    for j in range(max(len(x), len(y), len(d)))
                ]
                arcs.extend([(Z, [num(k) for k in d])] * abs(ori))
        now = time.monotonic()
        try:
            value = float(
                two["_wall_kernel"](*pos, *ns, [], arcs=arcs, signed_chain=True)
            )
        except (ValueError, ArithmeticError, mp.mp.NoConvergence) as ex:
            value = None
            info["unresolved"] = str(ex)
        secs = time.monotonic() - now
        p, q = [np.array([float(Q(x)) for x in rec[k]]) for k in ["p", "q"]]
        n, m = [np.array([float(Q(x)) for x in rec[k]]) for k in ["n", "m"]]
        n /= np.linalg.norm(n)
        m /= np.linalg.norm(m)
        total = 0.0
        for tri, P, cell in triangles(rec["reference"]):
            A, B, C = np.array(P, float)
            U, V = B - A, C - A
            scale = (
                float(pos[0][2] * pos[1][2])
                * np.linalg.norm(np.cross(U, V))
                / math.pi**2
            )

            def density(t, s):
                a, b = A + s * U + t * V - p, A + s * U + t * V - q
                return (
                    scale * max(0, a @ n) * max(0, b @ m) / (a @ a) ** 2 / (b @ b) ** 2
                )

            def strip(lo, hi, left, right):
                return quad(
                    lambda t: quad(
                        lambda s: density(t, s),
                        left(t),
                        right(t),
                        epsabs=1e-17,
                        epsrel=2e-10,
                    )[0],
                    lo,
                    hi,
                    epsabs=1e-16,
                    epsrel=1e-9,
                )[0]

            if not cell["cuts"]:
                total += strip(0, 1, lambda _: 0, lambda t: 1 - t)
                continue
            for lo, hi, spans in bands(tri, cell, solids):
                a, b = [float(dom["root_value"](j)) for j in (lo, hi)]
                for l, r in spans:
                    total += strip(
                        a,
                        b,
                        lambda t: float(ref["numeric_x"](l, mp.mpf(t))),
                        lambda t: float(ref["numeric_x"](r, mp.mpf(t))),
                    )
        ok = (
            value is not None
            and abs(value - total) < max(2e-15, 2e-8 * total)
            and value >= 0
            and math.isfinite(value)
        )
        return dict(
            info,
            unitSchur=value if value is not None and math.isfinite(value) else None,
            independent=total,
            agreement=ok,
            arcs=len(arcs),
            endpointSeconds=secs,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input", type=Path)
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    d = json.loads(a.input.read_text())
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        results = list(pool.map(check, [(r, d["solids"]) for r in d["kernelRows"]]))
    print(json.dumps(results, indent=2, allow_nan=False))
    if not all(x["agreement"] for x in results):
        raise SystemExit(1)
