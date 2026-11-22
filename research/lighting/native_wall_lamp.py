"""Certification and independent balances for the native-wall, lamp-only quadratic control."""

import json
import subprocess
from fractions import Fraction as Fr
from math import pi
from pathlib import Path

from .native_wall_quadratic import Pair, rectangle_field
from .studio_lamp_certificate import rectangles, scene


def certify(data, pair):
    # This footprint is material support; the physical lamp still illuminates all of its visible wall.
    Q = ((Fr(-3, 2), Fr(-13, 20)), (Fr(19, 20), Fr(9, 5)))
    assert set(rectangles(data, Q).values()) == {"clear", "receiving endpoint"}
    W, P, h = pair.W, pair.P, pair.gap

    def minimum_transfer(source, receiver):
        area = (source[0][1] - source[0][0]) * (source[1][1] - source[1][0])
        far = sum(
            max((s - v) ** 2 for s in a for v in b) for a, b in zip(source, receiver)
        )
        return area * h * h / (Fr(22, 7) * (h * h + far) ** 2)

    v_min = minimum_transfer(P, W)
    s_min = minimum_transfer(Q, P)
    qmin = min(a * b for a, b in zip(pair.paper_rgb, pair.wall_rgb))
    eps = qmin * v_min * s_min / 4
    H = data["lamp"][2] - next(
        s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
    )
    far = sum(max((x - v) ** 2 for x in a) for a, v in zip(Q, data["lamp"]))
    emin2 = (
        min(rw * I for rw, I in zip(pair.wall_rgb, data["rgb"])) ** 2
        * H**2
        / (H**2 + far) ** 3
    )
    b = s_min * emin2 / (4 * (1 + eps) ** 2)
    assert b < s_min / 4
    # On Q, b*B^2 <= s_min/4 from the positive direct lamp bound. Outside Q,
    # b*B^2 <= eps/(q*v) <= s_min/4, by the native quadratic, even in total shadow.
    return Q, eps, b


def verify():
    data = scene()
    pair = Pair.compile(data)
    Q, eps, b = certify(data, pair)
    probes = [(-1, 1.2), (-0.597, 2), (0.25, 1.94), (2, 3.5), (-2.5, 0.3)]
    cert = {
        "region": [[str(a), str(z)] for a, z in Q],
        "epsilon": str(eps),
        "b": str(b),
    }
    out = json.loads(
        subprocess.check_output(
            ["node", str(Path(__file__).with_suffix(".mjs"))],
            input=json.dumps({"certificate": cert, "probes": probes}),
            text=True,
        )
    )
    sQ = rectangle_field(Q, pair.gap)
    mid = (0.25, 1.94)
    S = float(eps) * pair.source(mid) + sQ(*mid)
    assert (
        out["results"][0]["visible"]
        and not out["results"][1]["visible"]
        and not out["results"][2]["visible"]
    )
    Bmid = out["results"][2]["profile"]["B"]
    for w, entry in zip(probes, out["results"]):
        v = pair.paper_to_wall(*w)
        inside = all(a <= z <= c for z, (a, c) in zip(w, Q))
        for i, (g, B, e, pp, rp, rw, brdf) in enumerate(
            zip(
                entry["wall"],
                entry["profile"]["B"],
                entry["direct"],
                entry["paper"],
                pair.paper_rgb,
                pair.wall_rgb,
                entry["brdf"],
            )
        ):
            assert abs(B * g - (float(eps) + inside)) < 2e-15
            assert abs(g - (e + float(rw) * v * pp)) < 2e-14
            assert (
                abs(
                    brdf * g
                    - float(rp * b) * Bmid[i] * (float(eps) + inside) / (pi * S)
                )
                < 1e-16
            )
            assert 0 < brdf <= float(rp) / pi and g > 0
        print(
            "studio wall", w, "lit", entry["visible"], "RGB", entry["wall"], flush=True
        )
    print(
        "positive background / paper coefficient",
        float(eps),
        float(b),
        "exact visibility preparation ms",
        out["elapsed"],
        flush=True,
    )


if __name__ == "__main__":
    verify()
