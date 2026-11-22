"""A calibrated lamp-only paper with stronger return into the actual deep shadow."""

import json
import subprocess
from fractions import Fraction as Fr
from itertools import product
from math import pi
from pathlib import Path

from .native_wall_quadratic import Pair, rectangle_field
from .prepared_bilinear_crossing import CornerField
from .studio_lamp_certificate import rectangles, scene
from .whole_wall_uniform import overlap, spans


def verify():
    data = scene()
    pair = Pair.compile(data)
    h, P, W = pair.gap, pair.P, pair.W
    Q = ((Fr(-3, 2), Fr(-289, 500)), (Fr(19, 20), Fr(9, 5)))
    assert set(rectangles(data, Q).values()) == {"clear", "receiving endpoint"}
    near = ((Fr(-76, 125), Fr(-119, 200)), (Fr(28, 25), Fr(33, 20)))
    assert all(a < l < u < b for (a, b), (l, u) in zip(P, near))
    edge = min(min(l - a, b - u) for (a, b), (l, u) in zip(Q, near))
    assert edge > 0
    local_min = edge**2 / (edge**2 + h**2)
    area = (Q[0][1] - Q[0][0]) * (Q[1][1] - Q[1][0])
    far = sum(max((a - b) ** 2 for a in pe for b in qe) for pe, qe in zip(P, Q))
    whole_min = area * h * h / (Fr(22, 7) * (h * h + far) ** 2)
    H = data["lamp"][2] - next(
        s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
    )
    far = sum(max((x - v) ** 2 for x in a) for a, v in zip(Q, data["lamp"]))
    emin2 = (
        min(rw * I for rw, I in zip(pair.wall_rgb, data["rgb"])) ** 2
        * H**2
        / (H**2 + far) ** 3
    )
    eta = min(a * b for a, b in zip(pair.paper_rgb, pair.wall_rgb)) / 12
    c = min(Fr(1, 4), emin2 / 8)
    donors = ((P, c * whole_min / 2), (near, c * local_min / 2))
    assert (1 + eta * Fr(48, 5) * c) ** 2 < 2
    # b(p) <= c V_Q(1)(p) for both material zones. Off Q, d <= (48/5) eta V_P(b).
    maximum = max(abs(a - b) for pe, we in zip(P, W) for a, b in product(pe, we))
    rs = [h]
    while rs[-1] < maximum:
        rs.append(2 * rs[-1])
    pieces = []
    for region, weight in donors:
        for j, r in enumerate(rs):
            for a, b in product(*(spans(p, w, r) for p, w in zip(region, W))):
                pieces.append(((a[0], b[0]), (a[1], b[1]), weight / 16**j))
    corners = CornerField.compile(pieces, h)

    def encode(rect):
        return [[str(z) for z in a] for a in rect]

    cert = {
        "region": encode(Q),
        "epsilon": "0",
        "eta": str(eta),
        "radii": list(map(str, rs)),
        "donors": [
            {"region": encode(rect), "weight": str(weight)} for rect, weight in donors
        ],
        "corners": corners.corners,
    }
    probes = [(-1, 1.2), (-0.597, 2), (0.25, 1.94), (-0.54, 1.4), (-0.6, 1.4), (2, 3.5)]
    out = json.loads(
        subprocess.check_output(
            ["node", str(Path(__file__).with_name("native_wall_lamp.mjs"))],
            input=json.dumps({"certificate": cert, "probes": probes}),
            text=True,
        )
    )
    mid = (0.25, 1.94)
    s = rectangle_field(Q, h)(*mid) + float(eta) * corners(*mid) / (pi * float(h) ** 2)
    Bmid = out["results"][2]["profile"]["B"]
    for w, rec in zip(probes, out["results"]):
        t = sum(float(weight) * rectangle_field(rect, h)(*w) for rect, weight in donors)
        u = sum(
            float(weight * overlap(w[0], rect[0], r) * overlap(w[1], rect[1], r))
            / 16**j
            for rect, weight in donors
            for j, r in enumerate(rs)
        ) / (pi * float(h) ** 2)
        d = float(eta) * u + int(all(a <= z <= b for z, (a, b) in zip(w, Q)))
        for i, (L, B, direct, new) in enumerate(
            zip(rec["wall"], rec["profile"]["B"], rec["direct"], rec["brdf"])
        ):
            assert abs(L * B - d) < 2e-14
            assert (
                abs(L - direct - float(pair.paper_rgb[i] * pair.wall_rgb[i]) * t * B)
                < 5e-15
            )
            assert (
                abs(
                    new * L
                    - float(pair.paper_rgb[i] * donors[0][1]) * Bmid[i] * d / (pi * s)
                )
                < 2e-15
            )
        print(
            "lamp visibility / red native wall / direct / returned",
            w,
            rec["visible"],
            *[
                format(v, ".13g")
                for v in (
                    rec["wall"][0],
                    rec["direct"][0],
                    rec["wall"][0] - rec["direct"][0],
                )
            ],
            flush=True,
        )
    assert not out["results"][3]["visible"]
    print(
        "weights near / far",
        float(sum(d[1] for d in donors)),
        float(donors[0][1]),
        "material corners",
        len(corners.corners),
        flush=True,
    )


if __name__ == "__main__":
    verify()
