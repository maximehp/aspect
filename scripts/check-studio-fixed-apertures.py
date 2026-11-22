"""Evaluate compiled forcing laws across whole receiving faces, including the paper."""

import json
import math
import runpy
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

root = Path(__file__).resolve().parents[1]
m = runpy.run_path(root / "research/lighting/fixed-aperture-field.py")


def record(x):
    return (
        [0.0, 0.0]
        if x.is_zero()
        else [
            max(0.0, math.nextafter(float(x.lower()), -math.inf)),
            math.nextafter(float(x.upper()), math.inf),
        ]
    )


def probe_uv(trace):
    uv = [(Q(1, 2), Q(1, 2)), (Q(1, 5), Q(4, 5)), (Q(7, 8), Q(1, 4))]
    # Cover the receiving boundary as well as interior positions. At the paper
    # each source lies strictly away from the receiving point's supporting planes.
    if trace["receiver"] == "print-paper":
        uv.extend([(Q(0), Q(0)), (Q(1), Q(1))])
    return uv


def measure(job):
    trace, scene, clear, spatial = job
    f = m["FixedApertureSupply"](trace, scene, clear, spatial)
    vs = f.target
    uv = probe_uv(trace)
    results = []
    for s, t in uv:
        p = [x + s * (y - x) + t * (z - x) for x, y, z in zip(vs[0], vs[1], vs[-1])]
        rgb = f.evaluate(p, Q(1, 10**9))
        results.append(
            dict(
                uv=list(map(float, (s, t))),
                p=list(map(float, p)),
                firstReturnRGB=list(map(record, rgb)),
            )
        )
    return dict(
        receiver=trace["receiver"],
        normal=trace["normal"],
        inputs=[
            dict(source=s, side=k, vertices=[[str(x) for x in y] for y in poly])
            for s, k, poly in f.inputs
        ],
        fixedCharts=len(f.terms) + len(f.emitted),
        fixedConicArcs=sum(sum(not e[3] for e in term[4]) for term in f.terms),
        points=results,
    )


def add_support(values, graph):
    for study, geometry in zip(values, graph):
        assert study["sceneHash"] == geometry["sceneHash"]
        for trace in study["complete"]:
            proof = next(
                t
                for t in geometry["traces"]
                if (t["receiver"], t["normal"]) == (trace["receiver"], trace["normal"])
            )
            vs = m["points"](proof["vertices"])
            n = list(map(Q, trace["normal"]))
            inputs = {
                r["source"]: m["points"](r["vertices"])
                for r in proof["rows"]
                if r["status"] == "fixed physical aperture"
            }
            trace["reachesExterior"] = proof["reachesExterior"]
            with ctx.workprec(192):
                for row, (u, v) in zip(trace["points"], probe_uv(trace), strict=True):
                    assert row["uv"] == [float(u), float(v)]
                    row["uvRational"] = [str(u), str(v)]
                    p = [
                        a + u * (b - a) + v * (c - a)
                        for a, b, c in zip(vs[0], vs[1], vs[-1])
                    ]
                    fractions = {
                        name: m["cosine_fraction"](poly, p, n)
                        for name, poly in inputs.items()
                    }
                    if not trace["reachesExterior"]:
                        assert sum(fractions.values(), arb(0)).contains(arb(1)), (
                            trace["receiver"],
                            row,
                        )
                    row["cosineFractions"] = {
                        name: record(x) for name, x in fractions.items()
                    }
                if trace["receiver"] == "print-paper" and n[2] < 0:
                    # The mass of an aligned parallel rectangle decreases away
                    # from its midpoint in either tangential coordinate.
                    wall = inputs["north-wall"]
                    minimum = min(m["cosine_fraction"](wall, p, n).lower() for p in vs)
                    trace["maximumOtherCouplingFraction"] = record(arb(1) - minimum)[1]


def main():
    graph, curved, clear, supply = [
        json.loads(Path(path).read_text()) for path in sys.argv[1:5]
    ]
    selected = set(sys.argv[5:])
    output = []
    jobs = []
    for h, scene, plain, emission in zip(graph, curved, clear, supply, strict=True):
        if selected and h["name"] not in selected:
            continue
        assert len({d["sceneHash"] for d in (h, scene, plain, emission)}) == 1
        complete = [
            t
            for t in h["traces"]
            if all(
                r["status"] in ("zero", "fixed physical aperture") for r in t["rows"]
            )
        ]
        values = [
            dict(
                receiver=t["receiver"],
                normal=t["normal"],
                points=[dict(uv=list(map(float, uv))) for uv in probe_uv(t)],
            )
            for t in complete
        ]
        output.append(
            dict(
                study=h["name"],
                sceneHash=h["sceneHash"],
                orientedSheetsTested=len(h["traces"]),
                complete=values,
                unresolved=[
                    dict(
                        receiver=t["receiver"],
                        normal=t["normal"],
                        sources=[
                            r["source"]
                            for r in t["rows"]
                            if r["status"] not in ("zero", "fixed physical aperture")
                        ],
                    )
                    for t in h["traces"]
                    if t not in complete
                ],
            )
        )
        jobs.extend((t, scene, plain, emission) for t in complete)
    add_support(output, [h for h in graph if not selected or h["name"] in selected])
    from concurrent.futures import as_completed

    with ProcessPoolExecutor(max_workers=5) as workers:
        targets = [t for s in output for t in s["complete"]]
        futures = {
            workers.submit(measure, job): target
            for job, target in zip(jobs, targets, strict=True)
        }
        for future in as_completed(futures):
            target = futures[future]
            result = future.result()
            for point, measured in zip(
                target["points"], result.pop("points"), strict=True
            ):
                assert point["uv"] == measured["uv"]
                point.update(measured)
            target.update(result)
            print(result["receiver"], result["normal"], file=sys.stderr, flush=True)
    print(
        json.dumps(
            dict(
                scope="Whole receiving-sheet first-return expressions and exact supports of arbitrary incoming light. Unknown repeated room returns remain in equilibrium.",
                studies=output,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
