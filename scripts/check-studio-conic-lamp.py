"""Check the fixed lamp through native conic apertures across the room."""

import json
import runpy
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

from flint import ctx

root = Path(__file__).resolve().parents[1]
m = runpy.run_path(root / "research/lighting/conic-lamp.py")
ref = runpy.run_path(root / "scripts/check-studio-curved-weight.py")
D = m["domain"]


def triangle(job):
    tri, cuts, axis, lamp, p, n = job
    P = [[Q(int(x), int(v[3])) for x in v[:3]] for v in tri]
    if not ref["area"]["descriptor"](P, lamp, p, n, axis):
        return 0.0, 0.0, 0.0, 0, 0, 0
    bands, _ = D["aperture"]([D["make_leg"](solid, eye, tri) for solid, eye in cuts])
    for bits in [192, 384, 768, 1536]:
        try:
            with ctx.workprec(bits):
                edges = list(m["edges"](P, axis, bands))
                value, count = m["evaluate"](edges, P, lamp, p, n, axis, Q(1, 10**11))
            break
        except ArithmeticError:
            if bits == 1536:
                raise
    with ctx.workprec(bits):
        # Use Arb's outward endpoints, including decimal conversion.
        import math

        lo, hi = (
            (0.0, 0.0)
            if value.is_zero()
            else (
                max(0.0, math.nextafter(float(value.lower()), -math.inf)),
                math.nextafter(float(value.upper()), math.inf),
            )
        )
    oracle = ref["integral_reference"](
        P, axis, list(map(float, lamp)), list(map(float, p)), list(map(float, n)), bands
    )
    assert lo - 2e-15 <= oracle <= hi + 2e-15, (lo, oracle, hi)
    return lo, hi, oracle, len(edges), sum(not e[3] for e in edges), count


def main():
    data = json.loads(Path(sys.argv[1]).read_text())
    refs = json.loads(Path(sys.argv[2]).read_text())
    output = []
    with ProcessPoolExecutor(max_workers=5) as workers:
        for study, reference in zip(data, refs):
            assert study["sceneHash"] == reference["sceneHash"]
            results = []
            for dst, rd in zip(study["receivers"], reference["receivers"]):
                assert (dst["id"], dst["p"], dst["n"]) == (rd["id"], rd["p"], rd["n"])
                for row, rr in zip(dst["rows"], rd["rows"]):
                    assert row["source"] == rr["source"]
                    if not row.get("curvedCells"):
                        continue
                    if (
                        len(sys.argv) > 3
                        and (study["name"] + "/" + dst["id"]) not in sys.argv[3:]
                    ):
                        continue
                    jobs = []
                    for cell in [
                        {"poly": poly, "cuts": []} for poly in row["cells"]
                    ] + row["curvedCells"]:
                        v = cell["poly"]
                        cuts = [
                            (study["solids"][c["owner"]], c["eye"])
                            for c in cell["cuts"]
                        ]
                        for j in range(1, len(v) - 1):
                            jobs.append(
                                (
                                    [v[0], v[j], v[j + 1]],
                                    cuts,
                                    row["normalAxis"],
                                    *[
                                        list(map(Q, x))
                                        for x in [study["lamp"], dst["p"], dst["n"]]
                                    ],
                                )
                            )
                    values = list(workers.map(triangle, jobs))
                    lo, hi = [sum(Q(v[i]) for v in values) for i in [0, 1]]
                    weights = [
                        Q(x) * Q(y) * Q(z)
                        for x, y, z in zip(
                            study["intensity"], row["albedo"], dst["color"]
                        )
                    ]
                    unit = sum(v[2] for v in values)
                    sheet = row.get("reference") or rr.get("reference")
                    if sheet and sheet["hits"] >= 128:
                        assert abs(unit - sheet["mean"]) <= 7 * sheet["se"] + 2e-13
                    results.append(
                        dict(
                            receiver=dst["id"],
                            position=dst["p"],
                            normal=dst["n"],
                            source=row["source"],
                            firstReturnRGB=[
                                [
                                    ref["outward"](w * lo, False),
                                    ref["outward"](w * hi, True),
                                ]
                                for w in weights
                            ],
                            independentAreaRGB=[unit * float(w) for w in weights],
                            independentSheet=sheet,
                            algebraicCharts=len(jobs),
                            orientedEdges=sum(v[3] for v in values),
                            conicEdges=sum(v[4] for v in values),
                            maximumMixingNodes=max(v[5] for v in values),
                        )
                    )
                    print(
                        study["name"],
                        dst["id"],
                        row["source"],
                        results[-1]["firstReturnRGB"][0],
                        file=sys.stderr,
                        flush=True,
                    )
            output.append(
                dict(
                    name=study["name"],
                    sceneHash=study["sceneHash"],
                    measurements=results,
                )
            )
    print(
        json.dumps(
            dict(
                scope="Fixed-lamp first return on planar source apertures with native curved blockers at the listed room positions. Full equilibrium remains unresolved.",
                studies=output,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
