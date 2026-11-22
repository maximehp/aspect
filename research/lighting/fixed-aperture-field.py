"""Compile the complete supplied return on a certified whole receiving sheet.

The geometrical branches are fixed before receiver coordinates are supplied.
The returned law is the first reflected forcing in the shifted room equations.
"""

import runpy
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

here = Path(__file__).resolve().parent
lamp = runpy.run_path(here / "conic-lamp.py")
RectanglePolynomial = runpy.run_path(here / "rectangle-polynomial.py")[
    "RectanglePolynomial"
]
domain = lamp["domain"]


def points(poly):
    return [[Q(int(x), int(v[3])) for x in v[:3]] for v in poly]


class FixedApertureSupply:
    def __init__(self, trace, scene, clear, spatial):
        self.normal = list(map(Q, trace["normal"]))
        target = points(trace["vertices"])
        self.target = target
        vector = lamp["straight"]
        self.inward = []
        for a, b in zip(target, target[1:] + target[:1]):
            inward = vector["cross"](self.normal, vector["sub"](b, a))
            if any(vector["dot"](inward, vector["sub"](q, a)) < 0 for q in target):
                inward = [-x for x in inward]
            if any(vector["dot"](inward, vector["sub"](q, a)) < 0 for q in target):
                raise ValueError("Expected a convex receiving chart")
            self.inward.append((inward, a))
        self.lamp = list(map(Q, scene["lamp"]))
        self.terms = []
        self.emitted = []
        self.inputs = []

        def receiver(data):
            return next(
                r
                for r in data["receivers"]
                if (r["id"], r["n"]) == (trace["receiver"], trace["normal"])
            )

        forced = any(scene["intensity"])
        dst = receiver(scene)
        for proof, row, straight, emitting in zip(
            trace["rows"],
            dst["rows"],
            receiver(clear)["rows"],
            receiver(spatial)["rows"],
            strict=True,
        ):
            assert (
                proof["source"]
                == row["source"]
                == straight["source"]
                == emitting["source"]
            )
            if proof["status"] == "zero":
                continue
            if proof["status"] != "fixed physical aperture":
                raise ValueError("Variable or unresolved mutual aperture")
            self.inputs.append(
                (proof["source"], proof["side"], points(proof["vertices"]))
            )
            if emitting.get("emission"):
                self.emitted.append(
                    (
                        RectanglePolynomial(
                            points(proof["vertices"]),
                            emitting["center"],
                            emitting["emission"],
                        ),
                        list(map(Q, dst["color"])),
                    )
                )
            if not forced or row["status"] == "zero":
                continue
            polys = straight["cells"] if row["status"] == "clear" else row["cells"]
            cells = [{"poly": v, "cuts": []} for v in polys] + row.get(
                "curvedCells", []
            )
            gains = [
                Q(a) * Q(b) * Q(c)
                for a, b, c in zip(scene["intensity"], row["albedo"], dst["color"])
            ]
            axis = row["normalAxis"]
            for cell in cells:
                vs = cell["poly"]
                for i in range(1, len(vs) - 1):
                    tri = [vs[0], vs[i], vs[i + 1]]
                    P = points(tri)
                    items = [k for k in range(3) if k != axis]
                    j, k = items
                    if (P[1][j] - P[0][j]) * (P[2][k] - P[0][k]) == (
                        P[1][k] - P[0][k]
                    ) * (P[2][j] - P[0][j]):
                        continue
                    bands, _ = domain["aperture"](
                        [
                            domain["make_leg"](
                                scene["solids"][c["owner"]], c["eye"], tri
                            )
                            for c in cell["cuts"]
                        ]
                    )
                    if not any(z for _, _, z in bands):
                        continue
                    # The proof removed every variable mutual visibility gate.
                    # The exact polynomials and isolating root identities are retained.
                    with ctx.workprec(320):
                        edges = list(lamp["edges"](P, axis, bands))
                    self.terms.append((row, P, axis, bands, edges, gains))

    def evaluate(self, p, tolerance=Q(1, 10**11)):
        p = list(map(Q, p))
        vector = lamp["straight"]
        if vector["dot"](self.normal, vector["sub"](p, self.target[0])) or any(
            vector["dot"](edge, vector["sub"](p, a)) < 0 for edge, a in self.inward
        ):
            raise ValueError("Receiver outside the certified product")
        rgb = [arb(0) for _ in range(3)]
        with ctx.workprec(256):
            for row, P, axis, bands, edges, gains in self.terms:
                for bits in (256, 512, 1024, 2048):
                    try:
                        with ctx.workprec(bits):
                            coeff = (
                                edges
                                if bits == 256
                                else list(lamp["edges"](P, axis, bands))
                            )
                            value, _ = lamp["evaluate"](
                                coeff, P, self.lamp, p, self.normal, axis, tolerance
                            )
                        break
                    except ArithmeticError as error:
                        if bits == 2048:
                            raise ArithmeticError((row["source"], p, P)) from error
                for k, w in enumerate(gains):
                    rgb[k] += value * lamp["ball"](w)
            for law, gains in self.emitted:
                for k, value in enumerate(law(p, self.normal, tolerance)):
                    rgb[k] += value * lamp["ball"](gains[k])
        return rgb


def cosine_fraction(poly, p, n):
    """Cosine mass of a clear physical aperture at any point on the target."""
    dot = lamp["straight"]["dot"]
    cross = lamp["straight"]["cross"]
    with ctx.workprec(192):
        normal = list(map(lamp["ball"], n))
        dirs = [[lamp["ball"](x - y) for x, y in zip(q, p)] for q in poly]
        total = arb(0)
        for a, b in zip(dirs, dirs[1:] + dirs[:1]):
            c = cross(a, b)
            norm = dot(c, c).sqrt()
            if norm.is_zero():
                continue
            total += dot(normal, c) * arb.atan2(norm, dot(a, b)) / norm
        return abs(total) / (2 * arb.pi())
