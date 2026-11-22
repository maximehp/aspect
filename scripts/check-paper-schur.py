"""Verify every continuous block added to the room by eliminating the paper."""

import json
import math
import runpy
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from flint import ctx

root = Path(__file__).resolve().parents[1]
schur = runpy.run_path(root / "research/lighting/finite-sheet-feedback.py")


def study(g):
    t = next(
        x for x in g["traces"] if x["receiver"] == "print-paper" and x["normal"][2] < 0
    )
    k = schur["FiniteSheetFeedback"](t)
    rows = []
    limits = [
        (min(float(a[i]) for a, b in k.edges), max(float(a[i]) for a, b in k.edges))
        for i in range(2)
    ]

    def locate(port, a, b):
        bounds, n = k.ports[port]
        coords = iter([a, b])
        return [x if x == y else x + next(coords) * (y - x) for x, y in bounds]

    def direct(x, y, na, nb):
        X, Y = np.array(x, float), np.array(y, float)
        level = float(k.level)

        def fun(v, u):
            q = np.array([u, v, level])
            a, b = q - X, q - Y
            return (
                abs(a[2] * b[2])
                * max(0, a @ na)
                * max(0, b @ nb)
                / (math.pi**2 * (a @ a) ** 2 * (b @ b) ** 2)
            )

        # Separate around true projected kernel centres to verify sharp peaks.
        from scipy.integrate import quad

        sx = [s for s in {X[0], Y[0]} if limits[0][0] < s < limits[0][1]]
        sy = [s for s in {X[1], Y[1]} if limits[1][0] < s < limits[1][1]]
        return quad(
            lambda u: quad(
                fun, *limits[1], args=(u,), points=sy, epsabs=1e-13, epsrel=2e-9
            )[0],
            *limits[0],
            points=sx,
            epsabs=1e-12,
            epsrel=2e-9,
        )[0]

    ports = list(k.ports)
    for i, a in enumerate(ports):
        for j, b in enumerate(ports):
            x = locate(a, Q(2, 5), Q(4, 7))
            y = x if a == b else locate(b, Q(1, 3), Q(5, 8))
            out, n = k(a, x, b, y)
            backwards, _ = k(b, y, a, x)
            assert out.overlaps(backwards)
            v = direct(x, y, k.ports[a][1], k.ports[b][1])
            with ctx.workprec(160):
                assert (
                    out.lower() - 1e-11 * abs(v) - 1e-15
                    <= v
                    <= out.upper() + 1e-11 * abs(v) + 1e-15
                ), (a, b, out, v)
            rows.append(
                dict(
                    source=b,
                    receiver=a,
                    p=list(map(float, x)),
                    q=list(map(float, y)),
                    unitKernel=[
                        math.nextafter(float(out.lower()), -math.inf),
                        math.nextafter(float(out.upper()), math.inf),
                    ],
                    areaReference=v,
                    scalarNodes=n,
                )
            )
    floor = next(key for key in ports if key[0] == "floor")
    wall = next(key for key in ports if key[0] == "north-wall")
    x = locate(wall, Q(1, 2), Q(1, 2))
    edge = locate(floor, Q(1, 2), Q(1, 2))
    edge[2] = k.level
    assert k(wall, x, floor, edge)[0].is_zero()
    inside = edge.copy()
    inside[2] -= Q(1, 1 << 72)
    away = edge.copy()
    away[2] += Q(1, 1 << 72)
    positive, _ = k(wall, x, floor, inside, Q(1, 10**35))
    assert positive > 0 and k(wall, x, floor, away)[0].is_zero()
    assert k(wall, x, ("exterior-wall", 1), [0, 0, 0])[0].is_zero()
    return dict(
        horizonTest=dict(
            step="2^-72",
            atEdge=0,
            beyond=0,
            insideLower=math.nextafter(float(positive.lower()), -math.inf),
        ),
        name=g["name"],
        sceneHash=g["sceneHash"],
        products=rows,
        zeroPairsIncludeExterior=not any(k[0] == "exterior-wall" for k in ports),
    )


def main():
    graph = json.loads(Path(sys.argv[1]).read_text())
    with ProcessPoolExecutor(max_workers=4) as pool:
        values = list(pool.map(study, graph))
    print(
        json.dumps(
            dict(
                scope="Exact finite-paper Schur update on all remaining room traces. Unit kernels multiply destination and paper reflectances. The remaining room inverse is unresolved.",
                studies=values,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
