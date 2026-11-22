"""Evaluate the complete fixed-lamp return from planar owners at the hidden paper.

The only approximations in these research measurements are a stated scalar tail,
outward arithmetic, and the separate independent numerical integrations.
"""

from fractions import Fraction as Q
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json, math, runpy, sys
import mpmath as mp
from scipy.integrate import quad

root = Path(__file__).resolve().parents[1]
m = runpy.run_path(root / "research/lighting/curved-domain.py")
area = runpy.run_path(root / "research/lighting/lamp-area.py")
curved = runpy.run_path(root / "research/lighting/curved-moments.py")

numeric_x = m["branch_value"]


def integral_reference(tri, axis, lamp, p, n, domain, surface=None):
    import numpy as np

    P = np.array(tri, dtype=float)
    U, V = P[1] - P[0], P[2] - P[0]
    jac = abs(np.cross(U, V)[axis])
    a = P[0] - lamp
    b = P[0] - p
    h = abs(a[axis] * b[axis]) * jac / math.pi
    aa, ab, bb = [float(v) for v in (U @ U, U @ V, V @ V)]

    def distance(c):
        return float(c @ c), float(2 * (U @ c)), float(2 * (V @ c))

    A, B = distance(a), distance(b)
    N = [float(x @ n) for x in (b, U, V)]
    total = 0.0
    for lo, hi, spans in domain:
        z, w = map(float, (m["root_value"](lo), m["root_value"](hi)))
        if z == w:
            continue
        for l, r in spans:

            def line(v):
                # The original inverse distances are integrated afresh, independently
                # of the polynomial coefficients and their endpoint primitives.
                with mp.workdps(65):
                    left, right = map(
                        float, (numeric_x(l, mp.mpf(v)), numeric_x(r, mp.mpf(v)))
                    )

                def value(u):
                    sq = u * u * aa + 2 * u * v * ab + v * v * bb
                    receiver = (N[0] + N[1] * u + N[2] * v) / (
                        sq + B[0] + B[1] * u + B[2] * v
                    ) ** 2
                    if surface is not None:
                        center, terms, k = surface
                        y = P[0] + u * U + v * V - center
                        emission = sum(
                            t["rgb"][k]
                            * math.prod(
                                y[i] ** a for i, a in enumerate(t["powers"]) if a
                            )
                            for t in terms
                        )
                        return jac * abs(b[axis]) * receiver * emission / math.pi
                    return h * receiver / (sq + A[0] + A[1] * u + A[2] * v) ** 1.5

                return quad(value, left, right, epsabs=1e-20, epsrel=2e-10)[0]

            total += quad(line, z, w, epsabs=1e-18, epsrel=2e-10)[0]
    return total


def outward(q, up):
    x = float(q)
    return (
        math.nextafter(x, math.inf if up else -math.inf)
        if ((up and Q(x) < q) or (not up and Q(x) > q))
        else x
    )


def triangle(job):
    name, source, axis, lamp, p, n, vs, legs = job
    P = [[Q(int(x), int(v[3])) for x in v[:3]] for v in vs]
    d = area["descriptor"](
        P, list(map(Q, lamp)), list(map(Q, p)), list(map(Q, n)), axis
    )
    if not d:
        return Q(), Q(), 0.0, 0, 0
    domain, _ = m["aperture"]([m["make_leg"](s, eye, vs) for s, eye in legs])
    lo, hi, bits, order = curved["accelerated_weight"](m, area, d, domain, Q(1, 10**6))
    check = integral_reference(P, axis, lamp, p, n, domain)
    assert (
        float(lo) * (1 - 2e-10) - 1e-20 <= check <= float(hi) * (1 + 2e-10) + 1e-20
    ), (name, source, float(lo), check, float(hi))
    return lo, hi, check, order, bits


def spatial_triangle(job):
    axis, p, n, center, terms, vs, legs = job
    P = [[Q(int(x), int(v[3])) for x in v[:3]] for v in vs]
    domain, _ = m["aperture"]([m["make_leg"](s, eye, vs) for s, eye in legs])
    result, degree = curved["spatial_weight"](
        m, area, P, list(map(Q, p)), list(map(Q, n)), axis, center, terms, domain
    )
    refs = [
        integral_reference(P, axis, p, p, n, domain, (center, terms, k))
        for k in range(3)
    ]
    for (lo, hi, _), v in zip(result, refs):
        assert float(lo) * (1 - 2e-10) - 1e-19 <= v <= float(hi) * (1 + 2e-10) + 1e-19
    return result, degree, refs


def main():
    data = json.loads(Path(sys.argv[1]).read_text())
    clear = json.loads(Path(sys.argv[2]).read_text())
    ref = json.loads((root / "benchmarks/studio-paper-points.json").read_text())
    supply = json.loads(Path(sys.argv[3]).read_text())
    studies = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for study, straight in zip(data, clear):
            if study["name"] not in sys.argv[4:]:
                continue
            assert (
                straight["name"] == study["name"]
                and straight["sceneHash"] == study["sceneHash"]
            )
            dst = next(
                d
                for d in study["receivers"]
                if d["id"] == "print-paper" and d["n"][2] < 0
            )
            direct = next(
                d
                for d in straight["receivers"]
                if d["id"] == dst["id"] and d["n"] == dst["n"]
            )
            values = []
            pending = []
            L = [Q()] * 3
            H = L.copy()
            for row, old in zip(dst["rows"], direct["rows"]):
                if row["status"] == "zero":
                    continue
                if row["status"] == "missing curved source":
                    pending.append(row["source"])
                    continue
                clear_cells = old["cells"] if old["status"] == "clear" else row["cells"]
                area_cells = [{"poly": v, "cuts": []} for v in clear_cells] + row.get(
                    "curvedCells", []
                )
                jobs = []
                for cell in area_cells:
                    vs = cell["poly"]
                    legs = [
                        (study["solids"][cut["owner"]], cut["eye"])
                        for cut in cell["cuts"]
                    ]
                    for i in range(1, len(vs) - 1):
                        jobs.append(
                            (
                                study["name"],
                                row["source"],
                                row["normalAxis"],
                                study["lamp"],
                                dst["p"],
                                dst["n"],
                                [vs[0], vs[i], vs[i + 1]],
                                legs,
                            )
                        )
                measured = list(pool.map(triangle, jobs))
                lo, hi = [sum(r[k] for r in measured) for k in (0, 1)]
                weights = [
                    Q(I) * Q(r) * Q(d)
                    for I, r, d in zip(study["intensity"], row["albedo"], dst["color"])
                ]
                intervals = [
                    [outward(lo * w, False), outward(hi * w, True)] for w in weights
                ]
                check = sum(r[2] for r in measured)
                mc = row.get("reference") or old.get("reference")
                if mc and mc["hits"] >= 128:
                    assert abs(check - mc["mean"]) <= 7 * mc["se"] + abs(check) * 2e-10
                for k, w in enumerate(weights):
                    L[k] += lo * w
                    H[k] += hi * w
                values.append(
                    {
                        "source": row["source"],
                        "rgbInterval": intervals,
                        "independentQuadrature": [check * float(w) for w in weights],
                        "independentSheetReference": mc,
                        "degree": max(r[3] for r in measured),
                        "precisionBits": max(r[4] for r in measured),
                        "sourceTriangles": len(measured),
                    }
                )
            spatial = next(s for s in supply if s["sceneHash"] == study["sceneHash"])
            target = next(
                d
                for d in spatial["receivers"]
                if d["id"] == dst["id"] and d["n"] == dst["n"]
            )
            for row in target["rows"]:
                if row["status"] == "zero":
                    continue
                if "emission" not in row or row["status"] == "missing curved source":
                    pending.append(row["source"])
                    continue
                jobs = []
                for c in [{"poly": p, "cuts": []} for p in row["cells"]] + row[
                    "curvedCells"
                ]:
                    vs = c["poly"]
                    legs = [
                        (spatial["solids"][x["owner"]], x["eye"]) for x in c["cuts"]
                    ]
                    for i in range(1, len(vs) - 1):
                        jobs.append(
                            (
                                row["normalAxis"],
                                dst["p"],
                                dst["n"],
                                row["center"],
                                row["emission"],
                                [vs[0], vs[i], vs[i + 1]],
                                legs,
                            )
                        )
                result = list(pool.map(spatial_triangle, jobs))
                intervals = []
                checks = []
                for k, w in enumerate(map(Q, dst["color"])):
                    low = sum(t[0][k][0] for t in result) * w
                    high = sum(t[0][k][1] for t in result) * w
                    L[k] += low
                    H[k] += high
                    intervals.append([outward(low, False), outward(high, True)])
                    checks.append(sum(t[2][k] for t in result) * float(w))
                values.append(
                    {
                        "source": row["source"],
                        "rgbInterval": intervals,
                        "independentQuadrature": checks,
                        "degree": max(t[1] for t in result),
                        "sourceTriangles": len(result),
                    }
                )
            point = next(r for r in ref if r["sceneHash"] == study["sceneHash"])
            if not pending:
                for k, se in enumerate(point["orders"][0]["standardError"]):
                    x = point["firstReflected"][k]
                    assert float(L[k]) - 5 * se <= x <= float(H[k]) + 5 * se

            studies.append(
                {
                    "name": study["name"],
                    "sceneHash": study["sceneHash"],
                    "receiver": dst["id"],
                    "normal": dst["n"],
                    "p": dst["p"],
                    "sourceContributions": values,
                    "unresolvedOwners": pending,
                    "firstReflectedRGB": None
                    if pending
                    else [[outward(a, False), outward(b, True)] for a, b in zip(L, H)],
                    "independentPathFirstReflected": point["firstReflected"],
                    "firstReflectedSE": point["orders"][0]["standardError"],
                    "independentSettled": point["reference"],
                    "independentSettledSE": point["standardError"],
                }
            )
    print(
        json.dumps(
            {
                "scope": "Supplied lamp and surface emission integrated over every visible owner at the paper-back centre. The all-order return remains open.",
                "studies": studies,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
