"""Exercise the analytic two-distance primitive on spatial fields of the discovered block.

The independent area reference samples native segment visibility; precision
agreement of the contour code is numerical evidence, never a publication.
"""

from fractions import Fraction as Q
from pathlib import Path
import argparse
import json
import math
import multiprocessing
import runpy
import subprocess
import time
import mpmath as mp
from flint import ctx, arb, acb, arb_poly

here = Path(__file__).resolve().parents[1]
aperture = runpy.run_path(here / "research/lighting/exterior-aperture.py")
m = aperture["model"]
two = runpy.run_path(here / "research/lighting/two-pole-aperture.py")
from types import SimpleNamespace


def real(x):
    if isinstance(x, Q):
        return mp.mpf(x.numerator) / x.denominator
    if isinstance(x, arb):
        r = x.mid().fmpq()
        return mp.mpf(int(r.p)) / int(r.q)
    return mp.mpf(x)


def plane(group, axis, dims, depth):
    order = [axis, *dims]
    frame = [group.frame[k] for k in order]
    c = [group.c[axis] + group.scale * depth, *[group.c[k] for k in dims]]
    return SimpleNamespace(
        c=c,
        scale=group.scale,
        frame=frame,
        local=lambda p: m["geometry"]["coordinate"](p, frame),
    )


def polynomial(rows, weights):
    result = {}
    for v, w in zip(rows, weights):
        for key, a in aperture["complex_coeffs"](v).items():
            result[key] = result.get(key, acb(0)) + a * w
    return {key: mp.mpc(real(z.real), real(z.imag)) for key, z in result.items()}


def prepare(group, solver):
    # Every group member exports its actual spatial rational numerator, support
    # and denominator to the same free-receiver operation. Both trial fields
    # use the true physical receiving kernel throughout this test.
    M = group.degree + 2
    parts = []
    h = []
    for s in group.bases:
        pol = []
        for sign in (-1, 1):
            coeff = solver.models[0, sign][1]
            weights = [
                coeff[s["offset"] + j, 0] / arb.pi() for j in range(len(s["pol"]))
            ]
            pol.append(polynomial(s["pol"], weights))
        h.append((s["xb"], pol))
    parts.append((plane(group, 0, [1, 2], 0), mp.mpf(1), h))
    for s in group.faces:
        H = m["one"] * m["fq"](1 + s["d"] ** 2) + m["U"] ** 2 + m["V"] ** 2
        polys = [
            m["fq"](s["gain"]) * m["U"] ** i * m["V"] ** j * H ** (M - d)
            for i, j, d in s["features"]
        ]
        pairs = []
        for sign in (-1, 1):
            _, _, incident, factor = solver.models[0, sign]
            weights = [
                incident[s["offset"] + j, 0]
                * m["ball"](factor * Q(s["trace"]["color"][0]))
                for j in range(len(polys))
            ]
            pairs.append(polynomial(polys, weights))
        parts.append(
            (
                plane(group, s["axis"], s["dims"], s["d"]),
                mp.sqrt(real(1 + s["d"] ** 2)),
                [(s["yb"], pairs)],
            )
        )
    return parts


def mp_arcs(rows):
    t = arb_poly([-1, 2])
    arcs = []
    for x, y, w, line, sign in rows:
        start = len(arcs)
        if line:
            vals = [mp.mpc(real(x(k) / w(k)), real(y(k) / w(k))) for k in (-1, 1)]
            if sign < 0:
                vals.reverse()
            if vals[0] != vals[1]:
                arcs.append(([vals[0], vals[1] - vals[0]], [1]))
        else:
            at = t if sign > 0 else -t
            X, Y, W = [v(at) for v in [x, y, w]]
            arcs.append(
                (
                    [
                        mp.mpc(real(X[i]), real(Y[i]))
                        for i in range(max(len(X), len(Y)))
                    ],
                    [real(v) for v in W],
                )
            )
        arcs.extend(arcs[start:] * (abs(sign) - 1))
    return arcs


def contraction(rec, port, cells):
    chart, h, patches = parts[port]
    a, y, z = [
        real((u - c) / group.scale) for u, c in zip(chart.local(rec["p"]), chart.c)
    ]
    n = list(map(real, chart.local(rec["normal"])))
    mag = mp.sqrt(sum(v * v for v in n))
    normal = (n[1] / mag, n[2] / mag, mp.sign(a) * n[0] / mag)
    rho = real(Q(rec["color"][0]))
    ans = [mp.mpf(0), mp.mpf(0)]
    arcs = 0
    for box, polys in patches:
        curves = mp_arcs(
            aperture["contours"](chart, scene, dict(rec, cells=cells), box)
        )
        if not curves:
            continue
        arcs += len(curves)
        for si, (side, poly) in enumerate(zip((-1, 1), polys)):
            degree = group.degree + 2
            value = two["_wall_kernel"](
                (0, 0, h),
                (y, z, abs(a)),
                (0, 0, -1),
                normal,
                [],
                curves,
                (degree, poly),
                signed_chain=True,
            )
            ans[si] += rho * mp.pi / h * value / real(1 - side * solver.source_error)
    values = list(map(float, ans))
    if not all(math.isfinite(v) for v in values) or not 0 <= values[0] <= values[1]:
        raise ArithmeticError(
            f"Unresolved positive source contraction at {rec['owner']} port {port}: {values}"
        )
    return dict(port=port, radiance=values, arcs=arcs)


def calculate(job):
    j, rec, indices = job
    start = time.perf_counter()
    result = []
    for port in indices:
        cells = rec["ports"][port]
        if not cells:
            continue
        try:
            result.append(contraction(rec, port, cells))
        except (ArithmeticError, ValueError, mp.mp.NoConvergence) as e:
            result.append(dict(port=port, unresolved=str(e)))
    return dict(
        index=j,
        owner=rec["owner"],
        native=bool(rec.get("native")),
        p=rec["p"],
        ports=result,
        seconds=time.perf_counter() - start,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--graphs", type=Path, required=True)
    p.add_argument("--study", default="studio")
    p.add_argument("--degree", type=int, default=6)
    p.add_argument("--mode", choices=("members", "all", "probe"), default="members")
    p.add_argument("--receiver-index", type=int)
    p.add_argument("--port", type=int)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--digits", type=int, default=65)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    ctx.prec = 160 + 32 * args.degree
    mp.mp.dps = args.digits
    graph = next(
        r for r in json.loads(args.graphs.read_text()) if r["name"] == args.study
    )
    group = m["ExteriorExchange"](graph, args.degree)
    solver = m["PreparedExterior"](group, channels=(0,))
    ports = [group.wall] + [(s["owner"], s["trace"]["side"]) for s in group.faces]
    node = [
        "node",
        "scripts/studio-exterior-apertures.mjs",
        args.study,
        json.dumps(ports, separators=(",", ":")),
    ]
    scene = json.loads(subprocess.check_output(node, cwd=here))
    parts = prepare(group, solver)
    jobs = []
    for j, r in enumerate(scene["receivers"]):
        if args.receiver_index is not None and j!=args.receiver_index:
            continue
        ix = list(range(len(parts)))
        if args.mode == "members":
            ix = ix[1:]
        if args.mode == "probe" and not (r.get("floorOffset") == 0 or r.get("native")):
            continue
        if args.port is not None:
            ix=[args.port]
        jobs.append((j, r, ix))
    with multiprocessing.get_context("fork").Pool(args.workers) as pool:
        rows = list(pool.imap(calculate, jobs, chunksize=1))
    args.output.write_text(
        json.dumps(
            dict(
                study=args.study,
                ports=ports,
                degree=args.degree,
                decimalDigits=args.digits,
                mode=args.mode,
                checkedPorts=[args.port] if args.port is not None else None,
                receivers=rows,
            ),
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )

    if any("unresolved" in v for row in rows for v in row["ports"]):
        raise SystemExit(1)
