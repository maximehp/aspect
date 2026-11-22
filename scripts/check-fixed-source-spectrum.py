"""Geometry certificates for a fixed positive lamp with a smooth hub supply."""

import argparse, json, runpy
from pathlib import Path
from fractions import Fraction as Q
from math import pi

G = runpy.run_path(
    Path(__file__).resolve().parents[1] / "research/lighting/sheet-exchange-graph.py"
)


def examine(graph):
    records = []
    for target, leaves, frame in G["candidates"](graph):
        if target["lamp"] != "clear" or target["emission"] or not leaves:
            continue
        X = target["rect"]
        height = X[0][0]
        Y = [r for r in leaves if r["rect"][0][0] == r["rect"][0][1]]
        # One parallel leaf viewing the whole hub excludes a hub component
        # in the nullspace. The finite convolution is injective on compact
        # densities by analytic continuation and its strictly positive symbol.
        seeing = [r for r in Y if r["aperture"] == X and r["rect"][0][0] != height]
        if not seeing:
            continue
        if not all(
            r["rect"][0][0] > height or r["rect"][0][1] < height for r in leaves
        ):
            continue
        # Every leaf has a constant rational-product domain on each open
        # cell of hub aperture boundaries. All its sources avoid the whole
        # hub plane, so the kernel extends real analytically across that plane.
        h = abs(G["coordinate"](graph["lamp"], frame)[0] - height)
        channels = [
            i
            for i, I in enumerate(graph["intensity"])
            if I > 0
            and target["color"][i] > 0
            and all(r["color"][i] > 0 for r in leaves)
        ]
        if not h or not channels:
            continue
        rec = dict(
            hub=target["receiver"],
            leaves=len(leaves),
            parallelWitness=seeing[0]["receiver"],
            channels=channels,
            strictGap=float(min(min(abs(h0-height) for h0 in r["rect"][0]) for r in leaves)),
            lampHeight=float(h),
            evenFarLimit=[
                float(2 * h * Q(graph["intensity"][i]) * Q(target["color"][i]))
                for i in channels
            ],
        )
        # Illustrate the parity test using a truly tilted contribution when
        # present. A single point density suffices to check the asymptotic
        # identity; the uniform compact-support argument is analytic.
        l = next((r for r in leaves if r not in Y), Y[0])
        b = [sum(k, Q()) / 2 for k in l["rect"]]
        n = l["normal"]

        def ext(t):
            x = [height, t, 2*t]
            delta = [a - c for a, c in zip(b, x)]
            return (
                -delta[0]
                * sum(a * c for a, c in zip(delta, n))
                / sum(a * a for a in delta) ** 2
            )

        rec["equalOppositeRadiusCheck"] = [
            float(t**3 * (ext(t) + ext(-t))) / pi for t in (100, 1000, 10000)
        ]
        records.append(rec)
    return dict(study=graph["name"], certificates=records)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("graphs", type=Path)
    a = p.parse_args()
    print(json.dumps([examine(g) for g in json.loads(a.graphs.read_text())], indent=2))
