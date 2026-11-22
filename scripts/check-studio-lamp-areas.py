"""Verify complete finite source areas for the physically visible lamp."""

import json
import math
import runpy
import subprocess
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

from scipy.integrate import dblquad

kernel = runpy.run_path(
    Path(__file__).resolve().parents[1] / "research/lighting/lamp-area.py"
)
descriptor, interval, terms_needed = (
    kernel[k] for k in ("descriptor", "interval", "terms_needed")
)
dot, sub = kernel["dot"], kernel["sub"]


def check_triangle(v, lamp, p, n, axis):
    a, b = sub(v[1], v[0]), sub(v[2], v[0])
    i, j = (axis + 1) % 3, (axis + 2) % 3
    jac = float(abs(a[i] * b[j] - a[j] * b[i]))
    vertices = [list(map(float, r)) for r in v]

    def original(t, s):
        y = [(1 - s) * x + s * ((1 - t) * y + t * z) for x, y, z in zip(*vertices)]
        l, d = sub(lamp, y), sub(y, p)
        return (
            jac
            * s
            * abs(l[axis] * d[axis])
            * dot(d, n)
            / (math.pi * dot(l, l) ** 1.5 * dot(d, d) ** 2)
        )

    return dblquad(
        original, 0, 1, lambda _: 0, lambda _: 1, epsabs=1e-14, epsrel=2e-12
    )[0]


def outward(q, up):
    x = float(q)
    if (up and Q(x) < q) or (not up and Q(x) > q):
        return math.nextafter(x, math.inf if up else -math.inf)
    return x


def study(record):
    counts = Counter()
    measurements = []
    unverified = []
    largest = 0
    lamp = record["lamp"]
    I = Q(record["intensity"][0])
    for dst in record["receivers"]:
        p, n = dst["p"], dst["n"]
        for row in dst["rows"]:
            counts[row["status"]] += 1
            if row["status"] != "clear":
                continue
            terms = []
            order = 0
            axis = row["normalAxis"]
            for poly in row["cells"]:
                vs = [[Q(int(x), int(v[3])) for x in v[:3]] for v in poly]
                for i in range(1, len(vs) - 1):
                    v = [vs[0], vs[i], vs[i + 1]]
                    d = descriptor(
                        v, list(map(Q, lamp)), list(map(Q, p)), list(map(Q, n)), axis
                    )
                    if d:
                        degree = terms_needed(d["q"], 1.0e-13)
                        order = max(order, degree)
                        terms.append((v, d, degree))
            # The identity applies at all these orders. Resources here select
            # only which complete area enclosures to independently verify.
            if order > 25:
                unverified.append(
                    {
                        "source": row["source"],
                        "receiver": dst["id"],
                        "normal": n,
                        "estimatedDegree": order if math.isfinite(order) else None,
                    }
                )
                continue
            lo = hi = Q(0)
            reference = 0.0
            for v, d, degree in terms:
                a, b = interval(d, degree)
                lo += a
                hi += b
                reference += check_triangle(v, lamp, p, n, axis)
            assert lo > 0 and lo <= hi
            centre = float((lo + hi) / 2)
            error = abs(reference - centre)
            assert error <= float(hi - lo) / 2 + abs(reference) * 2e-12
            mc = row["reference"]
            # Sampling uncertainty comes from the independent full authored
            # source. Sparse observations are retained as such in the record.
            if mc["hits"] >= 128:
                assert abs(centre - mc["mean"]) <= 7 * mc["se"] + abs(centre) * 1e-13
            rgb = I * Q(row["albedo"][0]) * Q(dst["color"][0])
            largest = max(largest, error)
            measurements.append(
                {
                    "source": row["source"],
                    "receiver": dst["id"],
                    "normal": n,
                    "nativeCells": len(row["cells"]),
                    "triangles": len(terms),
                    "maxDegree": order,
                    "redInterval": [outward(lo * rgb, False), outward(hi * rgb, True)],
                    "independentQuadratureRed": reference * float(rgb),
                    "fullSheetPathReference": mc,
                    "normalizedAreaDifference": error,
                }
            )
    return {
        "name": record["name"],
        "sceneHash": record["sceneHash"],
        "rows": dict(counts),
        "verifiedFullAreas": len(measurements),
        "slowAreaEvaluations": unverified,
        "maxNormalizedDifference": largest,
        "measurements": measurements,
    }


if __name__ == "__main__":
    scene = json.loads(
        Path(sys.argv[1]).read_text()
        if len(sys.argv) > 1
        else subprocess.check_output(["node", "scripts/studio-lamp-areas.mjs"])
    )
    print(
        json.dumps(
            {
                "scope": "Fixed lamp through the entire finite planar source area. Certified series tails and independent 2D quadrature are research evidence. Each incomplete native curved aperture or source remains open. No spatial field is published.",
                "studies": [study(r) for r in scene],
            },
            indent=2,
        )
    )
