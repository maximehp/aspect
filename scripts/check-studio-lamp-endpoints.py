"""Test the fixed lamp's scalar endpoint law on whole products and room apertures."""

import json
import math
import runpy
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

root = Path(__file__).resolve().parents[1]
law = runpy.run_path(root / "research/lighting/lamp-endpoint.py")
oracle = runpy.run_path(root / "scripts/check-studio-lamp-areas.py")["check_triangle"]


def vertices(poly):
    return [[Q(int(v), int(p[3])) for v in p[:3]] for p in poly]


def enclosing(v):
    if v.is_zero():
        return [0.0, 0.0]
    return [
        math.nextafter(float(v.lower()), -math.inf),
        math.nextafter(float(v.upper()), math.inf),
    ]


def check(polys, lamp, p, n, axis, prepared=None):
    at = prepared or law["compile_aperture"](polys, lamp, n, axis)
    value, order, bits = law["evaluate"](at(p))
    reference = sum(
        oracle(
            [poly[0], poly[i - 1], poly[i]],
            list(map(float, lamp)),
            list(map(float, p)),
            list(map(float, n)),
            axis,
        )
        for poly in polys
        for i in range(2, len(poly))
    )
    lo, hi = enclosing(value)
    assert lo - abs(reference) * 4e-12 <= reference <= hi + abs(reference) * 4e-12, (
        p,
        n,
        lo,
        hi,
        reference,
    )
    return value, {
        "order": order,
        "precisionBits": bits,
        "unitInterval": [lo, hi],
        "independentAreaIntegral": reference,
    }


def rectangle_fraction(poly, axis):
    from flint import arb

    ball = law["ball"]
    chart = [i for i in range(3) if i != axis]
    ranges = [[min(v[i] for v in poly), max(v[i] for v in poly)] for i in chart]

    def at(p):
        h = abs(p[axis] - poly[0][axis])
        # div(r/(h²+|r|²))=2h²/(h²+|r|²)².
        total = arb(0)
        for j in range(2):
            k = 1 - j
            for sign, bound in zip([-1, 1], ranges[j]):
                d = ball(bound - p[chart[j]])
                c = (ball(h * h) + d * d).sqrt()
                lo, hi = [ball(v - p[chart[k]]) / c for v in ranges[k]]
                total += sign * d * (hi.atan() - lo.atan()) / c
        return total / (2 * arb.pi())

    return at


def fraction_range(src, dst, axis):
    # For each transverse coordinate the derivative is the difference of
    # the two opposite edge densities. Its sign points towards the centre.
    centre = [(x + y) / 2 for x, y in zip(dst[0], dst[2])]
    near = src[0].copy()
    far = src[0].copy()
    for k in range(3):
        if k == axis:
            continue
        lo, hi = min(v[k] for v in src), max(v[k] for v in src)
        near[k] = max(lo, min(centre[k], hi))
        far[k] = max([lo, hi], key=lambda x: abs(x - centre[k]))
    at = rectangle_fraction(dst, axis)
    return at(far), at(near)


def window_power(prepared, poly, target, axis, lamp):
    """Independent flux measurement of the prepared physical law on a whole face.

    All scalar samples belong only to this verifier. Tensor Gauss error uses
    a uniform complex strip for the two physical kernels and positive weights.
    """
    from flint import arb, ctx

    ball = law["ball"]
    chart = [i for i in range(3) if i != axis]
    centre = [(x + y) / 2 for x, y in zip(target[0], target[2])]
    half = [abs(target[2][i] - centre[i]) for i in chart]
    h = abs(centre[axis] - poly[0][axis])
    a = abs(lamp[axis] - poly[0][axis])
    # On a complex shift of either coordinate with |Im v| <= h/2, the
    # finite area kernel has modulus integral <= 4/3 on the whole plane.
    sigma = h / 2
    M = Q(16, 9) / a**2
    area = 4 * half[0] * half[1]
    view_fraction = rectangle_fraction(poly, axis)
    with ctx.workprec(128):
        nodes = []
        tail = arb(0)
        rounding = arb(0)
        for width in half:
            v = ball(sigma / width)
            R = v + (1 + v * v).sqrt()
            # Exactness through degree 2n-1. Both the normalized integration
            # functional and the positive Gaussian sum have norm one.
            n = 1
            error = 4 * ball(M) / (1 - 1 / R)
            while error * R ** (-2 * n) > ball(Q(1, 10**6)):
                n += 1
            tail += error * R ** (-2 * n)
            row = []
            for i in range(n):
                x, w = arb.legendre_p_root(n, i, weight=True)
                q = Q(float(x))
                rounding += w * abs(x - ball(q)) * ball(width * M / (2 * sigma))
                row.append((q, w / 2))
            nodes.append(row)
        received = returned = arb(0)
        for u, wu in nodes[0]:
            for v, wv in nodes[1]:
                p = centre.copy()
                for k, width, z in zip(chart, half, [u, v]):
                    p[k] += width * z
                field, _, _ = law["evaluate"](prepared(p))
                light = wu * wv * field
                received += light
                returned += light * view_fraction(p)
        remainder = arb(0, (tail + rounding).abs_upper())
        return [(x + remainder) * ball(area) for x in [received, returned]], [
            len(row) for row in nodes
        ]


def main():
    products = json.loads(
        subprocess.check_output(["node", "scripts/studio-clear-products.mjs"], cwd=root)
    )
    records = json.loads(
        Path(sys.argv[1]).read_text()
        if len(sys.argv) > 1
        else subprocess.check_output(
            ["node", "scripts/studio-lamp-areas.mjs"], cwd=root
        )
    )
    old = json.loads((root / "benchmarks/studio-lamp-areas.json").read_text())[
        "studies"
    ]
    # Coincident distance functions have scalar order zero on the whole rectangle.
    square = [
        [list(map(Q, v)) for v in [[0, -1, -1], [0, -1, 1], [0, 1, 1], [0, 1, -1]]]
    ]
    _, coincident = check(square, [Q(1), Q(0), Q(0)], [Q(1), Q(0), Q(0)], [-1, 0, 0], 0)
    assert coincident["order"] == 0
    studies = []
    fluxes = {}
    for s, r, b in zip(products, records, old, strict=True):
        assert s["sceneHash"] == r["sceneHash"] == b["sceneHash"]
        lamp = list(map(Q, s["lamp"]))
        continuous, measured = [], []
        cycles = {}
        for prod in s["products"]:
            source, target = [s["patches"][prod[k]] for k in ("source", "receiver")]
            poly, receiver = [vertices(v["vertices"]) for v in (source, target)]
            axis, n = prod["axis"], prod["normal"]
            uniform = max(
                law["ratio_bound"](lamp, p, axis, poly[0][axis]) for p in receiver
            )
            gain = [
                Q(x) * Q(y) * Q(z)
                for x, y, z in zip(s["intensity"], source["albedo"], target["albedo"])
            ]
            prepared = law["compile_aperture"]([poly], lamp, n, axis, receiver)
            samples = []
            for u, v in [
                (0, 0),
                (-1, -1),
                (-1, 1),
                (1, -1),
                (1, 1),
                (Q(-2, 3), Q(4, 7)),
                (Q(11, 17), Q(-3, 5)),
            ]:
                p = [
                    a + (1 + Q(u)) * (z - a) / 2 + (1 + Q(v)) * (b - a) / 2
                    for a, z, b in zip(receiver[0], receiver[1], receiver[3])
                ]
                value, row = check([poly], lamp, p, n, axis, prepared)
                samples.append(
                    dict(
                        uv=[str(u), str(v)],
                        rgb=[enclosing(value * law["ball"](k)) for k in gain],
                        **row,
                    )
                )
            power = None
            if any(gain):
                key = (str(poly), str(receiver), tuple(lamp), axis, tuple(n))
                if key not in fluxes:
                    fluxes[key] = window_power(prepared, poly, receiver, axis, lamp)
                (received, returned), orders = fluxes[key]
                counts = prod["pathCounts"]
                physical = []
                for kind, unit_value in [("arrived", received), ("returned", returned)]:
                    probability = counts[kind] / counts["launched"]
                    factor = 4 * math.pi
                    mean = factor * probability
                    se = factor * math.sqrt(
                        probability * (1 - probability) / counts["launched"]
                    )
                    assert abs(float(unit_value) - mean) < 6 * se
                    weights = [
                        g * (Q(s) if kind == "returned" else 1)
                        for g, s in zip(gain, source["albedo"])
                    ]
                    physical.append(
                        {
                            "event": kind,
                            "integratedRGB": [
                                enclosing(unit_value * law["ball"](g)) for g in weights
                            ],
                            "independentRGB": [mean * float(g) for g in weights],
                            "standardError": [se * float(g) for g in weights],
                        }
                    )
                power = {
                    "orders": orders,
                    "directionCounts": counts,
                    "powers": physical,
                }
                low, high = fraction_range(poly, receiver, axis)
                back_low, back_high = fraction_range(receiver, poly, axis)
                contributions = cycles.setdefault(source["id"], [])
                rho = [
                    law["ball"](Q(x) * Q(y))
                    for x, y in zip(source["albedo"], target["albedo"])
                ]
                contributions.append(
                    (
                        [low * back_low * z for z in rho],
                        [high * back_high * z for z in rho],
                        [
                            returned * law["ball"](g * Q(c))
                            for g, c in zip(gain, source["albedo"])
                        ],
                    )
                )
            continuous.append(
                {
                    "source": source["id"],
                    "receiver": target["id"],
                    "normal": n,
                    "normalAxis": axis,
                    "sourceVertices": source["vertices"],
                    "receiverVertices": target["vertices"],
                    "channelMultiplier": list(map(str, gain)),
                    "uniformRatioSquared": str(uniform),
                    "independentSegmentPairs": prod["independentSegmentPairs"],
                    "samples": samples,
                    "completeFacePower": power,
                }
            )
        for d in r["receivers"]:
            p, n = list(map(Q, d["p"])), list(map(Q, d["n"]))
            for row in d["rows"]:
                if row["status"] != "clear":
                    continue
                value, test = check(
                    [vertices(poly) for poly in row["cells"]],
                    lamp,
                    p,
                    n,
                    row["normalAxis"],
                )
                gain = Q(r["intensity"][0]) * Q(row["albedo"][0]) * Q(d["color"][0])
                ref = row["reference"]
                if ref["hits"] >= 128:
                    assert (
                        abs(float(value) - ref["mean"])
                        <= 7 * ref["se"] + abs(float(value)) * 1e-13
                    )
                measured.append(
                    dict(
                        source=row["source"],
                        receiver=d["id"],
                        normal=d["n"],
                        redInterval=enclosing(value * law["ball"](gain)),
                        **test,
                    )
                )
        assert len(measured) == b["rows"].get("clear", 0)
        feedback = {}
        for source, parts in cycles.items():
            channels = []
            for k in range(3):
                low, high, first = [sum(row[i][k] for row in parts) for i in range(3)]
                assert 0 < low and high < 1
                channels.append(
                    {
                        "gain": [enclosing(low)[0], enclosing(high)[1]],
                        "firstReturn": enclosing(first),
                        "allReturns": [
                            enclosing(first / (1 - low))[0],
                            enclosing(first / (1 - high))[1],
                        ],
                    }
                )
            feedback[source] = channels
        studies.append(
            {
                "study": s["study"],
                "sceneHash": s["sceneHash"],
                "lamp": s["lamp"],
                "completeProducts": continuous,
                "clearWindowFeedback": feedback,
                "verifiedClearAreas": len(measured),
                "previouslyUnevaluated": len(b["slowAreaEvaluations"]),
                "areas": measured,
            }
        )
    return {
        "scope": "The fixed lamp's one reflected contribution on finite straight-boundary apertures. Complete products have a continuum clearance certificate. The red intervals do not include unknown returns.",
        "coincident": coincident,
        "studies": studies,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, allow_nan=False))
