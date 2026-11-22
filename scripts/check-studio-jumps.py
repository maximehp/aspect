"""Certified jumps in the analytic research field at contact-free interior points."""

import gzip
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def root(x):
    scale = 1 << 120
    lo = math.isqrt((x.numerator * scale * scale) // x.denominator)
    return Q(lo, scale), Q(lo + 1, scale)


def prove(w, shapes):
    qvec = lambda a: list(map(Q, a))
    face = shapes[w["i"]]
    e = qvec(w["edge"])
    k = int(abs(e[1]) > abs(e[0]))
    uv = qvec(w["uv"])
    uv[k] = -(e[2] + e[1 - k] * uv[1 - k]) / e[k]
    chart = [qvec(v) for v in w["chart"]]
    p = qvec(face["center"])
    for m, a in enumerate(chart):
        [i] = [j for j, v in enumerate(a) if v]
        p[i] += uv[m] / a[i]
    # Positive distance to all other surface supports and to this sheet's rim.
    margin = []
    for m, n in enumerate(["axisU", "axisV"]):
        [i] = [j for j, x in enumerate(face[n]) if x]
        margin.append(abs(Q(face[n][i])) - abs(p[i] - Q(face["center"][i])))
    for i, s in enumerate(shapes):
        if i == w["i"]:
            continue
        extent = [
            sum(abs(Q(a[k])) * Q(h) for a, h in zip(s["axes"], s["halfSize"]))
            if "axes" in s
            else abs(Q(s["axisU"][k])) + abs(Q(s["axisV"][k]))
            for k in range(3)
        ]
        margin.append(max(abs(p[k] - Q(s["center"][k])) - extent[k] for k in range(3)))
    assert min(margin) > 0

    def included(edges, sign):
        for a, b, c in map(qvec, edges):
            value = a * uv[0] + b * uv[1] + c
            if value < 0 or (not value and sign * (a * e[0] + b * e[1]) < 0):
                return False
        return True

    assert not any(included(c, 1) or included(c, -1) for c in w["cuts"])
    low = Q(0)
    high = Q(0)
    changed = 0
    for g in w["groups"]:
        sign = int(included(g["edges"], 1)) - int(included(g["edges"], -1))
        if not sign:
            continue
        h = max(Q(0), dot(qvec(g["n"]), p) - Q(g["offset"]))
        for row in g["terms"]:
            t = qvec(row)
            r2 = sum((x - y) ** 2 for x, y in zip(p, t[:3]))
            if t[7]:
                a, b = root(r2)
                c, d = root(4 * t[3] + r2)
                bounds = [(2 * t[7] / (b + d)) ** 4, (2 * t[7] / (a + c)) ** 4]
            else:
                bounds = [1 / (t[3] + r2) ** 2] * 2
            pair = [sign * h * t[4] * u for u in bounds]
            low += min(pair)
            high += max(pair)
            changed += 1
    jump = max(low, -high, 0)
    # Round down to report lower bounds on the actual real-arithmetic expression.
    floor = lambda q: math.floor(q * 10**10) / 10**10
    return dict(
        surface=w["face"],
        side=w["side"],
        point=list(map(float, p)),
        chart=list(map(str, uv)),
        changedTerms=changed,
        clearanceLower=floor(min(margin)),
        redJumpLower=floor(jump),
        reflectedSupErrorLower=floor(jump / 2),
    )


def run(file):
    d = json.load(gzip.open(file))
    r = json.loads(
        subprocess.check_output(
            [
                "node",
                "scripts/check-studio-jumps.mjs",
                json.dumps(d["edits"]),
                str(file),
            ]
        )
    )
    cases = [prove(w, r["shapes"]) for w in r["selected"]]
    assert cases and max(w["redJumpLower"] for w in cases) > 1e-5
    return dict(edits=d["edits"], witnesses=cases)


if __name__ == "__main__":
    files = sys.argv[1:] or [
        Path("benchmarks") / (n + "-cavity-response.json.gz")
        for n in ["studio", "rotated", "ceiling", "blind", "crowded"]
    ]
    print(json.dumps([run(f) for f in files], indent=2, allow_nan=False))
