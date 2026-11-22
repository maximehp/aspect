"""Compare all changed room couplings and the fixed source with physical area integrals."""

import json
import math
import runpy
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

from flint import ctx
from scipy.integrate import quad

root = Path(__file__).resolve().parents[1]
law = runpy.run_path(root / "research/lighting/finite-sheet-feedback.py")


def point(bounds, a=Q(2, 5), b=Q(4, 7)):
    uv = iter([a, b])
    return [lo if lo == hi else lo + (hi - lo) * next(uv) for lo, hi in bounds]


def area(sheet, x, y, n, m, source=None):
    """Independent integration in Cartesian surface coordinates."""
    limits = [
        (
            min(float(p[k]) for p, _ in sheet.edges),
            max(float(p[k]) for p, _ in sheet.edges),
        )
        for k in range(2)
    ]
    x, y = list(map(float, x)), list(map(float, y))
    p = [0.0] * 3
    p[sheet.axis] = float(sheet.level)

    def kernel(v, u):
        p[sheet.dims[0]], p[sheet.dims[1]] = u, v
        a, b = [t - z for t, z in zip(p, x)], [t - z for t, z in zip(p, y)]
        dot = lambda a, b: sum(p * q for p, q in zip(a, b))
        K = abs(a[sheet.axis]) * max(0, dot(n, a)) / (math.pi * dot(a, a) ** 2)
        return K * (
            source(p)
            if source
            else abs(b[sheet.axis]) * max(0, dot(m, b)) / (math.pi * dot(b, b) ** 2)
        )

    cuts = [
        [w for w in {x[k], y[k]} if a < w < b] for k, (a, b) in zip(sheet.dims, limits)
    ]
    # Supply geometry has a near-grazing lamp. Its projected centre is also
    # a natural breakpoint for the independent spatial quadrature.
    return quad(
        lambda u: quad(
            kernel, *limits[1], args=(u,), points=cuts[1], epsabs=1e-14, epsrel=2e-10
        )[0],
        *limits[0],
        points=cuts[0],
        epsabs=1e-13,
        epsrel=2e-10,
    )[0]


def interval(x):
    return (
        [0.0, 0.0]
        if x.is_zero()
        else [
            math.nextafter(float(x.lower()), -math.inf),
            math.nextafter(float(x.upper()), math.inf),
        ]
    )


def check(analytic, physical, witness=None):
    for (a, b), v in zip(analytic, physical, strict=True):
        e = max(3e-15, abs(v) * 2e-10)
        assert a - e <= v <= b + e, (analytic, physical, witness)


def measure(g):
    equations = law["StudioEquations"](g)
    reduction = equations.reduction
    traces = {(t["receiver"], t["side"]): t for t in g["traces"]}
    rows = []

    def reference(**data):
        request = dict(name=g["name"], sceneHash=g["sceneHash"], **data)
        return json.loads(
            subprocess.check_output(
                ["node", str(root / "scripts/studio-equation-reference.mjs")],
                input=json.dumps(request),
                text=True,
            )
        )

    points = []
    location = {}

    def add(port, x, normal=None):
        key = (tuple(port), tuple(map(Q, x)))
        if key not in location:
            location[key] = len(points)
            points.append(dict(owner=port, p=key[1], normal=normal or []))
        return location[key]

    for port, t in traces.items():
        if port in reduction.sheets:
            continue
        vs = [[Q(int(x), int(v[3])) for x in v[:3]] for v in t["vertices"]]
        add(
            port,
            [
                a + Q(37, 83) * (b - a) + Q(46, 107) * (c - a)
                for a, b, c in zip(vs[0], vs[1], vs[-1])
            ],
        )
    for native in reference(native=True):
        points.append(native)
    count = len(points)
    pairs = [(a, b) for a in range(count) for b in range(count)]

    def append_pair(a, x, b, y):
        pair = add(a, x), add(b, y)
        pairs.append(pair)
        return len(pairs) - 1

    def compare(a, x, b, y, label):
        rgb = list(map(interval, reduction.feedback(a, x, b, y)))
        physical = [0.0, 0.0, 0.0]
        paths = []
        for owner in reduction.edges[(a, b)]:
            sheet = reduction.sheets[owner]
            A, n = sheet.ports[a]
            B, m = sheet.ports[b]
            if not all(
                all(lo <= t <= hi for t, (lo, hi) in zip(p, bounds))
                for p, bounds in [(x, A), (y, B)]
            ):
                continue
            unit = area(sheet, x, y, n, m)
            paths.append(dict(owner=owner, unitAreaReference=unit))
            for k in range(3):
                physical[k] += (
                    float(reduction.colors[a[0]][k] * reduction.colors[owner[0]][k])
                    * unit
                )
        check(rgb, physical)
        reverse = reduction.feedback(b, y, a, x)
        with ctx.workprec(192):
            for j, actual in enumerate(reduction.feedback(a, x, b, y)):
                assert (actual * law["ball"](reduction.colors[b[0]][j])).overlaps(
                    reverse[j] * law["ball"](reduction.colors[a[0]][j])
                )
        return dict(
            receiver=a,
            source=b,
            x=list(map(float, x)),
            y=list(map(float, y)),
            case=label,
            physicalIntermediates=paths,
            equationProbe=append_pair(a, x, b, y),
            feedbackRGB=rgb,
            areaReference=physical,
        )

    for (a, b), owners in reduction.edges.items():
        for owner in owners:
            sheet = reduction.sheets[owner]
            x = point(sheet.ports[a][0])
            y = x if a == b else point(sheet.ports[b][0], Q(1, 3), Q(5, 8))
            rows.append(compare(a, x, b, y, owner))
        for i, j in combinations(owners, 2):
            pair = []
            for port in (a, b):
                I, J = [reduction.sheets[k].ports[port][0] for k in (i, j)]
                bounds = [(max(l, s), min(r, t)) for (l, r), (s, t) in zip(I, J)]
                if any(l > r for l, r in bounds) or sum(l < r for l, r in bounds) != 2:
                    break
                pair.append(bounds)
            if len(pair) == 2:
                rows.append(
                    compare(
                        a,
                        point(pair[0]),
                        b,
                        point(pair[1], Q(3, 5), Q(1, 4)),
                        "overlapping physical supports",
                    )
                )

    def supplied_reference(port, x):
        actual = [0.0, 0.0, 0.0]
        for owner, lit, _ in reduction.drives.get(port, ()):
            sheet = reduction.sheets[owner]
            bounds, n = sheet.ports[port]
            if (
                any(v < a or v > b for v, (a, b) in zip(x, bounds))
                or x[sheet.axis] == sheet.level
            ):
                continue
            t = traces[owner]
            for k in range(3):

                def source(p):
                    delta = [v - w for v, w in zip(g["lamp"], p)]
                    lamp = (
                        t["color"][k]
                        * g["intensity"][k]
                        * max(0, sum(i * j for i, j in zip(t["normal"], delta)))
                        / math.hypot(*delta) ** 3
                        if lit
                        else 0
                    )
                    return lamp + sum(
                        term["rgb"][k]
                        * math.prod(
                            (a - b) ** c
                            for a, b, c in zip(p, t["center"], term["powers"])
                        )
                        for term in t["emission"]
                    )

                actual[k] += float(reduction.colors[port[0]][k]) * area(
                    sheet, x, g["lamp"], n, None, source
                )
        return actual

    forcing = []
    for port, drives in reduction.drives.items():
        for owner, lit, emitted in drives:
            sheet = reduction.sheets[owner]
            bounds, n = sheet.ports[port]
            for u, v in [(Q(1, 2), Q(1, 2)), (Q(1, 8), Q(4, 5)), (Q(5, 6), Q(1, 9))]:
                x = point(bounds, u, v)
                rgb = list(map(interval, reduction.supply(port, x)))
                actual = supplied_reference(port, x)
                check(rgb, actual)
                forcing.append(
                    dict(
                        owner=owner,
                        receiver=port,
                        x=list(map(float, x)),
                        equationProbe=add(port, x),
                        addedSupplyRGB=rgb,
                        areaReference=actual,
                    )
                )
            edge = point(bounds)
            edge[sheet.axis] = sheet.level
            assert all(z.is_zero() for z in reduction.supply(port, edge))
            outside = edge.copy()
            outside[sheet.axis] -= sheet.sign * Q(1, 2**72)
            assert all(z.is_zero() for z in reduction.supply(port, outside))
    rhs, kernels = equations.evaluate(points, pairs)

    def approximate(t, p):
        if isinstance(t, dict):
            return float(Q(t["a"])) + math.sqrt(p["radical"]) * float(Q(t["b"]))
        return float(Q(t))

    numerical_points = [
        dict(
            owner=p["owner"],
            p=[approximate(t, p) for t in p["p"]],
            normal=[approximate(t, p) for t in p["normal"]],
        )
        for p in points
    ]
    orig = reference(points=numerical_points, pairs=pairs)

    # Validate the complete matrix, including unchanged room pairs and the
    # two true caps of each native slat. Quadrature supplies the added terms.
    def added_kernel(a, b):
        left, right = points[a], points[b]
        p, q = tuple(left["owner"]), tuple(right["owner"])
        total = [0.0, 0.0, 0.0]
        for owner in reduction.edges.get((p, q), ()):
            sheet = reduction.sheets[owner]
            if not all(
                all(lo <= z <= hi for z, (lo, hi) in zip(pt["p"], sheet.ports[k][0]))
                for pt, k in [(left, p), (right, q)]
            ):
                continue
            v = area(sheet, left["p"], right["p"], sheet.ports[p][1], sheet.ports[q][1])
            for k in range(3):
                total[k] += v * float(
                    reduction.colors[p[0]][k] * reduction.colors[owner[0]][k]
                )
        return total

    extras = {r["equationProbe"]: r["areaReference"] for r in rows}
    disputed = []
    for i, (a, b) in enumerate(pairs):
        extra = extras[i] if i in extras else added_kernel(a, b)
        try:
            check(
                list(map(interval, kernels[i])),
                [x + y for x, y in zip(orig["kernel"][i], extra)],
                (a, b),
            )
        except AssertionError:
            disputed.append((i, extra))
    witnesses = []
    if disputed:

        def encoded(x):
            return x if isinstance(x, dict) else str(Q(x))

        endpoints = [
            dict(
                owner=p["owner"], p=list(map(encoded, p["p"])), radical=p.get("radical")
            )
            for p in points
        ]
        exact_reference = reference(
            points=numerical_points,
            exactPoints=endpoints,
            pairs=[pairs[i] for i, _ in disputed],
        )
        for j, (i, extra) in enumerate(disputed):
            a, b = pairs[i]
            independent = exact_reference["kernel"][j]
            check(
                list(map(interval, kernels[i])),
                [x + y for x, y in zip(independent, extra)],
                (g["name"], points[a], points[b], exact_reference["blockers"][j]),
            )
            witnesses.append(
                dict(
                    a=endpoints[a],
                    b=endpoints[b],
                    binary64Kernel=orig["kernel"][i],
                    independentExactSegmentKernel=independent,
                    blocker=exact_reference["blockers"][j],
                )
            )
    for r in rows:
        idx = r.pop("equationProbe")
        r["physicalReducedKernelRGB"] = list(map(interval, kernels[idx]))
    for r in forcing:
        idx = r.pop("equationProbe")
        r["physicalReducedSupplyRGB"] = list(map(interval, rhs[idx]))
        check(
            r["physicalReducedSupplyRGB"],
            [x + y for x, y in zip(orig["supplied"][idx], r["areaReference"])],
        )
    # General RHS probes also see the ordinary lamp and authored emission.
    # All nonzero corrections come from a single certified emitting face here.
    for i, p in enumerate(points):
        delta = supplied_reference(tuple(p["owner"]), p["p"])
        check(
            list(map(interval, rhs[i])),
            [x + y for x, y in zip(orig["supplied"][i], delta)],
            (g["name"], p),
        )
    return dict(
        name=g["name"],
        sceneHash=g["sceneHash"],
        eliminated=[
            dict(
                owner=k,
                ports=list(s.ports),
                lamp=traces[k]["lamp"],
                emission=bool(traces[k]["emission"]),
            )
            for k, s in reduction.sheets.items()
        ],
        binary64VisibilityDisagreements=witnesses,
        remainingPositions=count,
        checkedRHSPositions=len(points),
        allOrderedPositionPairs=count**2,
        checkedPairs=len(pairs),
        changedOrderedCouplings=len(reduction.edges),
        pairs=rows,
        addedForcing=forcing,
    )


if __name__ == "__main__":
    geometry = json.loads(Path(sys.argv[1]).read_text())
    with ProcessPoolExecutor(max_workers=5) as pool:
        results = list(pool.map(measure, geometry))
    print(
        json.dumps(
            dict(
                scope="Simultaneous elimination of complete mutually non-exchanging sheet sides in the full room. Both the added physical RGB kernel and the added actual supply have free continuous endpoints. Remaining equilibrium unresolved.",
                studies=results,
            ),
            indent=2,
        )
    )
