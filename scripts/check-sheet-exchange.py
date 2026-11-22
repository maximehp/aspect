"""Audit discovered continuous feedback, source values, cost and independent physical quadrature.

Run from the repository root. --graphs can reuse a graph emitted by studio-horizon-products.mjs --all.
Each study uses a separate process so reported peak memory excludes the numerical reference.
"""

import argparse
import json
import math
import os
import resource
import runpy
import subprocess
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

from flint import ctx

ROOT = Path(__file__).resolve().parents[1]
model = runpy.run_path(ROOT / "research/lighting/exterior-resolvent.py")


def enclosing(z):
    return (
        [
            math.nextafter(float(z.lower()), -math.inf),
            math.nextafter(float(z.upper()), math.inf),
        ]
        if not z.is_zero()
        else [0.0, 0.0]
    )


def measure(graph, n):
    m = model
    start = time.perf_counter()
    choices = m["geometry"]["candidates"](graph)
    if not choices:
        return dict(study=graph["name"], degree=n, status="no certified block")
    t, leaves, frame = choices[0]
    world = lambda p: [sum(p[i] * frame[i][k] for i in range(3)) for k in range(3)]
    key = t["receiver"], t["side"]
    initial = n
    n, gap = m["order_for_block"](choices[0], n)
    with ctx.workprec(128 + 32 * n):
        g = m["ExteriorExchange"](graph, n, choices[0])
        solver = m["PreparedExterior"](g)
        compiled = time.perf_counter() - start

        # Exercise an arbitrary interior point at every port; all light incident
        # from elsewhere remains an unknown function on the corresponding face.
        def interior(rect, weight):
            return world([(l * (1 - weight) + h * weight) for l, h in rect])

        probes = [interior(t["rect"], Q(2, 5))] + [
            interior(s["rect"], Q(3, 7)) for s in leaves
        ]
        ports = [None] + list(range(len(leaves)))
        labels = [list(key)] + [[z["receiver"], z["side"]] for z in leaves]
        source = lambda: [
            [enclosing(solver.scattered(p, k, face=i)) for k in range(3)]
            for p, i in zip(probes, ports)
        ]
        before = time.perf_counter()
        supplied = source()
        query = (time.perf_counter() - before) / len(ports)
        usage = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        correction = [
            [enclosing(solver.green(p, q, 0, i, j)) for q, j in zip(probes, ports)]
            for p, i in zip(probes, ports)
        ]
        power = [
            [enclosing(solver.reflected_power(i, k)) for k in range(3)]
            for i in ports[1:]
        ]
        report = dict(
            study=graph["name"],
            degree=n,
            requestedDegree=initial,
            unitHubDriveGreenGap=float(gap),
            ports=labels,
            points=[[float(z) for z in p] for p in probes],
            rank=g.size,
            equivalentUnsharedRank=sum(len(s["features"]) for s in g.faces),
            distinctSupports=len(g.bases),
            fixedSourceWallCoefficients=sum(len(s["exps"]) for s in g.bases),
            denseCoefficientsPerInverse=g.size * g.size,
            arithmeticBits=ctx.prec,
            scale=float(g.scale),
            distanceRelativeRemainder=float(g.err),
            capture=float(g.capture),
            compileSeconds=compiled,
            meanFixedSourceRGBQuerySeconds=query,
            compilePeakMiB=usage / (2**20 if sys.platform == "darwin" else 1024),
            suppliedScattering=supplied,
            incidentGreenRed=correction,
            wholeFaceScatteredPower=power,
        )
        losses = json.loads((ROOT / "benchmarks/studio-loss.json").read_text())[
            "studies"
        ]
        loss = next((l for l in losses if l["study"] == graph["name"]), None)
        if loss:
            deficit = [Q(0)] * 3
            for f in loss["fullFaceDeficits"]:
                j = next(
                    (
                        i
                        for i, z in enumerate(leaves)
                        if z["receiver"] == f["target"]
                        and (0 if z["side"] == 1 else 1) == f["side"]
                    ),
                    None,
                )
                if j is not None:
                    for k in range(3):
                        deficit[k] += max(
                            0, Q(power[j][k][0]) - Q(f["candidateCorrectionMass"][k])
                        )
            report["candidateAreaErrorLowerBillionths"] = [
                math.floor(v * 10**9) for v in deficit
            ]
        # Independent physical metric and sampled cosine measure; never loaded by the compiler.
        reference = runpy.run_path(ROOT / "scripts/exterior-reference.py")[
            "PhysicalExterior"
        ]
        checks = []
        for order in [10, 18] if "sceneHash" in graph else [8, 14]:
            oracle = reference(g, order)
            src = []
            for k in range(3):
                state = oracle.solve(k)
                src.append([oracle.at(p, k, state, i) for p, i in zip(probes, ports)])
            green = []
            for q, j in zip(probes, ports):
                state = oracle.solve(0, (j, q))
                green.append(
                    [oracle.at(p, 0, state, i, (j, q)) for p, i in zip(probes, ports)]
                )
            checks.append(
                dict(
                    order=order,
                    source=list(map(list, zip(*src))),
                    green=list(map(list, zip(*green))),
                )
            )
        for name, intervals in [("source", supplied), ("green", correction)]:
            for r, lo, hi in zip(intervals, checks[0][name], checks[-1][name]):
                for (a, b), v, w in zip(r, lo, hi):
                    drift = abs(w - v)
                    if max(a - w, w - b, 0) > 2 * drift + 2e-12:
                        raise AssertionError((graph["name"], name, a, b, v, w))
        report["independentAreaSolves"] = checks
        return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--graphs", type=Path)
    parser.add_argument("--case")
    parser.add_argument("--degree", type=int, default=6)
    parser.add_argument("--child", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.child:
        print(json.dumps(measure(json.load(sys.stdin), args.degree), allow_nan=False))
        sys.exit()
    graphs = (
        json.loads(args.graphs.read_text())
        if args.graphs
        else json.loads(
            subprocess.check_output(["node", "scripts/exchange-fixtures.mjs"], cwd=ROOT)
        )
    )
    if args.case:
        graphs = [g for g in graphs if g["name"] in args.case.split(",")]
    results = []
    for graph in graphs:
        prog = [sys.executable, __file__, "--child", "--degree", str(args.degree)]
        out = subprocess.check_output(
            prog,
            input=json.dumps(graph),
            text=True,
            cwd=ROOT,
            env={
                **os.environ,
                "OPENBLAS_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1",
                "OMP_NUM_THREADS": "1",
            },
        )
        results.append(json.loads(out))
        print(
            graph["name"],
            results[-1].get("rank", results[-1].get("status")),
            file=sys.stderr,
            flush=True,
        )
    text = json.dumps(results, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")
