"""Check the studio's mixed lamp and diffuse kernels against independent area integrals."""

import json
import subprocess

import mpmath as mp
import numpy as np
from scipy.special import roots_legendre


def rule(order):
    nodes, weights = roots_legendre(order)
    return (nodes + 1) / 2, np.outer(weights, weights) / 4


def area(case, lamp, nodes):
    poly = np.array(case["poly"])
    p = poly.mean(axis=0)
    n = np.array(case["n"])
    a = abs(n @ (lamp - p))
    t, weights = nodes
    total = 0.0
    for left, right in zip(poly, np.roll(poly, -1, axis=0)):
        cross = np.linalg.norm(np.cross(left - p, right - p))
        if not cross:
            continue
        pos = p + t[:, None, None] * ((left - p) + t[:, None] * (right - left))
        height = (pos - case["law"]["origin"]) @ case["law"]["n"]
        la = np.sum((pos - lamp) ** 2, axis=2)
        lb = np.sum((pos - case["pole"]) ** 2, axis=2) + case["scale"]
        total += np.sum(weights * t[:, None] * cross * a * height / (la**1.5 * lb**2))
    return total


def bulk(a, h, s):
    # Full plane after combining the two quadratics. Pfaff's substitution
    # puts the two Appell arguments inside their common disk of convergence.
    a, h, s = map(mp.mpf, (a, h, s))
    B = 1 - (a * a + s * s) / (h * h)
    x = (B + mp.sqrt(B * B + 4 * s * s / (h * h))) / 2
    y = B - x
    A = mp.mpf(3) / 2
    return float(
        2
        * a
        / (5 * h**3)
        * (1 - y) ** (-A)
        * mp.appellf1(A, A + 1, -A, A + 2, (x - y) / (1 - y), y / (y - 1))
    )


def check(edits):
    raw = json.loads(
        subprocess.check_output(
            [
                "node",
                "scripts/studio-cavity-interface.mjs",
                json.dumps(edits),
                "--lamp-tests",
            ]
        )
    )
    lamp = np.array(raw["lamp"])
    low, high = rule(64), rule(128)
    max_excess = 0.0
    equalities = []
    windows = {}
    for c in raw["cases"]:
        coarse = area(c, lamp, low)
        fine = area(c, lamp, high)
        error = abs(fine - coarse)
        assert c["lower"] <= fine + 4 * error + 1e-11, (
            edits,
            c["source"],
            c["target"],
            c["lower"],
            fine,
            error,
        )
        if c.get("equality"):
            assert abs(c["lower"] - fine) <= 4 * error + 1e-12
            equalities.append(dict(compiled=c["lower"], finite=fine, refinement=error))
        max_excess = max(max_excess, c["lower"] - fine)
        if (
            c["source"] == "exterior-wall"
            and c["target"].startswith("window-")
            and c["parallel"]
        ):
            pole, point, n = (
                np.array(c["pole"]),
                np.array(c["poly"][0]),
                np.array(c["n"]),
            )
            a = abs(n @ (lamp - point))
            h = abs(n @ (pole - point))
            disp = pole - lamp
            s = np.linalg.norm(disp - n * (disp @ n))
            row = windows.setdefault(
                c["target"],
                dict(compiled=0.0, finite=0.0, refinement=0.0, bulk=bulk(a, h, s)),
            )
            row["compiled"] += c["lower"] * h * h / np.pi
            row["finite"] += fine * h * h / np.pi
            row["refinement"] += error * h * h / np.pi
    assert all(r["finite"] <= r["bulk"] + 3 * r["refinement"] for r in windows.values())
    return dict(
        edits=edits,
        cases=len(raw["cases"]),
        orders=[64, 128],
        maxObservedExcess=max_excess,
        coincidentQuadratics=equalities,
        exteriorToWindow=windows,
    )


if __name__ == "__main__":
    mp.mp.dps = 28
    assert abs(bulk(2.0, 2.0, 0.0) - 0.1) < 1e-15
    print(
        json.dumps(
            [
                check(edits)
                for edits in [
                    {"slats": 1},
                    {"slats": 1, "angle": -46 * np.pi / 180},
                    {"slats": 9},
                    {
                        "slats": 9,
                        "secondBlind": True,
                        "secondAngle": -0.87,
                        "floor": "blue",
                        "layout": "alternate",
                    },
                ]
            ],
            indent=2,
            allow_nan=False,
        )
    )
