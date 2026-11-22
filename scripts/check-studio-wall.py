"""Independent area checks of the wall return and all exterior aperture readouts."""

import gzip
import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.special import roots_legendre


def grid(f, x, y):
    a, b = np.asarray(f["x"]), np.asarray(f["y"])
    return (chebvander(x, a.shape[1] - 1) @ a.T) @ (
        chebvander(y, b.shape[1] - 1) @ b.T
    ).T


def check(file):
    record = json.loads(gzip.decompress(file.read_bytes()))
    apertures = record["exterior"]
    g = record["geometry"]
    p, w = g["paper"], g["wall"]
    h = record["interface"]["gap"]
    vertices = np.array(record["interface"]["vertices"])
    P = np.array(p["center"][:2])
    W = np.array(w["center"][:2])
    half = np.array([p["axisU"][0], p["axisV"][1]])
    wh = np.array([w["axisU"][0], w["axisV"][1]])
    points = [P, P + half * [1, 0], P + half, W + wh * [-0.9, 0.7]]
    fixed, *returned = record["responses"]
    M = np.array(
        [
            np.linalg.solve(
                np.eye(len(vertices))
                - np.array([r["momentLow"][k] for r in returned]).T,
                fixed["momentLow"][k],
            )
            for k in range(3)
        ]
    )
    amps = np.column_stack([np.ones(3), M])
    rho = np.array(w["color"])

    def wall_values(u, v):
        x, y = np.meshgrid(W[0] + u * wh[0], W[1] + v * wh[1], indexing="ij")
        d2 = np.array([(x - pt[0]) ** 2 + (y - pt[1]) ** 2 + h * h for pt in vertices])
        far = d2.max(axis=0)
        tangent = (
            np.einsum("cj,jxy->cxy", M, (3 - 2 * d2 / far) * h * h / (np.pi * far**2))
            * rho[:, None, None]
        )
        return np.maximum(
            tangent,
            [
                grid(a["polynomial"], u, v) - a["allowance"]
                for a in record["wallReturn"]
            ],
        )

    measured = []
    apertures_measured = []
    projected = np.array(
        [
            M
            @ np.array(record["interface"]["tests"][a["i"]])
            * (rho if a["face"] == w["id"] else 1.0)
            for a in apertures
        ]
    )
    for order in [192, 384]:
        x, weights = roots_legendre(order)
        X, Y = np.meshgrid(*(c + x * r for c, r in zip(P, half)), indexing="ij")
        weights = np.outer(weights, weights)
        U = np.array(
            [
                sum(
                    alpha
                    * np.maximum(
                        0.0,
                        a["scale"][k] * grid(a["source"][k], x, x)
                        + grid(a["returned"][k], x, x)
                        - a["allowance"][k],
                    )
                    for alpha, a in zip(amps[k], record["responses"])
                )
                for k in range(3)
            ]
        )
        measured.append(
            np.array(
                [
                    np.einsum(
                        "cij,ij->c",
                        U,
                        weights
                        * half.prod()
                        * h
                        * h
                        / (np.pi * (h * h + (X - q[0]) ** 2 + (Y - q[1]) ** 2) ** 2),
                    )
                    * rho
                    for q in points
                ]
            )
        )
        wall = wall_values(x, x)
        uu, vv = np.meshgrid(x, x, indexing="ij")
        actual = []
        for a in apertures:
            is_wall = a["face"] == w["id"]
            face = w if is_wall else p
            centre = np.array(face["center"])
            pos = (
                centre + uu[:, :, None] * face["axisU"] + vv[:, :, None] * face["axisV"]
            )
            poly = np.array(a["poly"])
            on = np.ones(uu.shape, dtype=bool)
            for l, r in zip(poly, np.roll(poly, -1, axis=0)):
                on &= (r[0] - l[0]) * (vv - l[1]) - (r[1] - l[1]) * (uu - l[0]) >= 0
            d2 = np.sum((pos - a["anchor"]) ** 2, axis=2)
            if a["ratioHeight"]:
                weight = (
                    2 * a["ratioHeight"] / (np.sqrt(4 * a["scale"] + d2) + np.sqrt(d2))
                ) ** 4
            else:
                height = np.maximum(
                    0, (pos - a["law"]["origin"]) @ np.array(a["law"]["n"])
                )
                weight = (
                    a["factor"]
                    * a["scale"]
                    * height
                    / (np.sqrt(np.pi) * (a["scale"] + d2) ** 2)
                )
            actual.append(
                np.einsum(
                    "cij,ij->c",
                    wall if is_wall else U,
                    weights * weight * on * (wh if is_wall else half).prod(),
                )
            )
        apertures_measured.append(np.array(actual))
    difference = np.abs(apertures_measured[1] - apertures_measured[0])
    assert np.all(projected <= apertures_measured[1] + 3 * difference + 3e-12)
    results = []
    for j, q in enumerate(points):
        uv = (q - W) / wh
        value = wall_values(uv[:1], uv[1:]).ravel()
        uncertainty = np.abs(measured[1][j] - measured[0][j])
        allowance = 2 * np.array(
            [a["allowance"] for a in record["wallReturn"]]
        ) + 2 * rho * np.sum(
            amps.T * np.array([a["allowance"] for a in record["responses"]]), axis=0
        )
        assert np.all(value <= measured[1][j] + 2 * uncertainty + 2e-12)
        assert np.all(measured[1][j] - value <= allowance + 2 * uncertainty + 2e-12)
        results.append(
            dict(
                wallPoint=q.tolist(),
                compiled=value.tolist(),
                areaIntegral=measured[1][j].tolist(),
                refinementChange=uncertainty.tolist(),
                allowance=allowance.tolist(),
            )
        )
    return dict(
        edits=record["edits"],
        orders=[192, 384],
        points=results,
        apertures=[
            dict(
                source=a["face"],
                target=a["target"],
                tested=projected[j].tolist(),
                areaIntegral=apertures_measured[1][j].tolist(),
                refinementChange=difference[j].tolist(),
            )
            for j, a in enumerate(apertures)
        ],
    )


if __name__ == "__main__":
    files = sys.argv[1:] or [
        Path("benchmarks") / (n + "-cavity-response.json.gz")
        for n in ["studio", "rotated", "ceiling", "blind", "crowded"]
    ]
    print(json.dumps([check(Path(f)) for f in files], indent=2, allow_nan=False))
