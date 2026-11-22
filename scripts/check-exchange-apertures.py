"""Apply the solved star contribution to every room owner through its actual visible hub aperture."""

import argparse
import json
import math
import multiprocessing
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as Q

for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
from flint import ctx

root = Path(__file__).resolve().parents[1]
lib = runpy.run_path(root / "research/lighting/exterior-aperture.py")
m = lib["model"]


def interval(z):
    return (
        [
            math.nextafter(float(z.lower()), -math.inf),
            math.nextafter(float(z.upper()), math.inf),
        ]
        if not z.is_zero()
        else [0.0, 0.0]
    )


def evaluate(rec):
    start = time.perf_counter()
    row = coupling.receiver(scene, rec)
    light = lib["outer_source"](solver, row, 0) * m["ball"](Q(rec["color"][0]))
    return {
        k: rec[k] for k in ("owner", "side", "p", "floorOffset") if k in rec
    } | dict(
        scatteredRed=interval(light),
        boundaryArcs=row[2],
        seconds=time.perf_counter() - start,
    )


def reference(graph, group, probes, node, exponent):
    import numpy as np
    from scipy.stats import qmc

    physical = runpy.run_path(root / "scripts/exterior-reference.py")[
        "PhysicalExterior"
    ](group, 18)
    state = physical.solve(0)
    lo, hi = np.array(group.rect[1:], dtype=float).T
    batches = []
    for seed in range(8):
        uv = lo + (hi - lo) * qmc.Sobol(
            2, scramble=True, seed=52391 + seed
        ).random_base2(exponent)
        world = np.column_stack(
            [np.full(len(uv), float(group.rect[0][0])), uv]
        ) @ np.array(group.frame, float)
        local = (uv - np.array(group.c[1:], float)) / float(group.scale)
        red = np.concatenate(
            [
                float(group.rho[0])
                * physical.kernel(block, physical.Y, physical.indices)
                @ (physical.wy * state)
                for block in np.array_split(local, max(1, len(uv) // 128))
            ]
        )
        batches.append(np.column_stack([world, red]))
    with tempfile.NamedTemporaryFile() as f:
        np.vstack(batches).tofile(f)
        f.flush()
        rows = json.loads(subprocess.check_output(node + [f.name], cwd=root))
    for r, v in zip(probes, rows, strict=True):
        if r["p"] != v["p"] or r["owner"] != v["owner"]:
            raise AssertionError("Reference ordering changed")
        avg = float(np.mean(v["blocks"]))
        se = float(np.std(v["blocks"], ddof=1) / math.sqrt(len(v["blocks"])))
        a, b = r["scatteredRed"]
        r.update(
            independent=avg,
            scrambleSE=se,
            overlapWithin5SE=max(a - avg, avg - b) <= 5 * se + 5e-10,
        )
    return probes


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--graphs", type=Path, required=True)
    p.add_argument("--study", default="studio")
    p.add_argument("--degree", type=int, default=6)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--floor-only", action="store_true")
    p.add_argument("--samples-power", type=int, default=12)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    graph = next(
        s for s in json.loads(args.graphs.read_text()) if s["name"] == args.study
    )
    ctx.prec = 160 + 32 * args.degree
    group = m["ExteriorExchange"](graph, args.degree)
    solver = m["PreparedExterior"](group, channels=(0,))
    coupling = lib["ExteriorRoomCoupling"](group)
    node = [
        "node",
        "scripts/studio-exterior-apertures.mjs",
        args.study,
        group.wall[0],
        str(group.wall[1]),
    ]
    scene = json.loads(subprocess.check_output(node, cwd=root))
    if scene["sceneHash"] != graph["sceneHash"]:
        raise ValueError("Mismatched geometry")
    jobs = scene["receivers"]
    if args.floor_only:
        jobs = [r for r in jobs if "floorOffset" in r]
    # Each process only reads the same prepared mathematical object. The
    # independent numerical solver is initialized after moment workers exit.
    with multiprocessing.get_context("fork").Pool(args.workers) as pool:
        result = list(pool.imap(evaluate, jobs, chunksize=1))
    if args.floor_only:
        # The independent reference includes all owners; preserve its indices.
        allrows = [
            {k: r[k] for k in ("owner", "p")} | dict(scatteredRed=[0.0, 0.0])
            for r in scene["receivers"]
            if "floorOffset" not in r
        ] + result
    else:
        allrows = result
    reference(graph, group, allrows, node, args.samples_power)
    args.output.write_text(
        json.dumps(
            dict(
                study=args.study,
                sceneHash=scene["sceneHash"],
                degree=args.degree,
                referenceSamples=8 * (1 << args.samples_power),
                measure="red reflected at receiver from hub radiance scattered inside the solved block; external incident light remains unknown",
                receivers=result,
            ),
            indent=2,
        )
        + "\n"
    )
    failures = [r for r in result if not r["overlapWithin5SE"]]
    print(
        len(result),
        "positions;",
        len(failures),
        "reference discrepancies",
        file=sys.stderr,
    )
    if failures:
        sys.exit(1)
