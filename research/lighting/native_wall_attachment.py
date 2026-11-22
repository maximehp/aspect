"""Postselect an ordinary blade in the gap outside every old paper-wall chord."""

from fractions import Fraction as Fr

import sympy as sp

from .native_wall_quadratic import Pair, rectangle_field
from .region_optics import rectangle_exchange
from .studio_lamp_certificate import scene
from .surface_geometry import Rectangle


def verify():
    g = Pair.compile(scene())
    delta = Fr(1, 500)
    height = g.gap - delta
    D = ((Fr(5, 4), Fr(7, 5)), (Fr(3, 2), Fr(17, 10)))
    clip = ((Fr(127, 100), Fr(13, 10)), (Fr(31, 20), Fr(33, 20)))
    old_edge = (1 - delta / g.gap) * g.P[0][1] + delta / g.gap * g.W[0][1]
    assert D[0][0] > old_edge and D[0][1] < g.W[0][1]
    assert all(a <= c < d <= b for (a, b), (c, d) in zip(D, clip))

    # Its upward face sees only the paper. The native wall sees an absorbing backside.
    def rec(bounds, z, orientation):
        return Rectangle(
            (0, 0, sp.Rational(z)),
            (1, 0, 0),
            (0, 1, 0),
            *(tuple(map(sp.Rational, r)) for r in bounds),
            orientation=orientation,
        )

    donor = rec(g.P, g.gap, -1)
    receiver = rec(clip, height, 1)
    readout = rectangle_exchange(donor, receiver)
    bare = rectangle_field(g.P, delta)
    probe = tuple((a + b) / 2 for a, b in D)
    at = bare(*map(float, probe))
    open_paper = rectangle_field(D, delta)
    where = (Fr(11, 10), Fr(8, 5))
    # The entire new incoming field from the first published brightness is >= this
    # constant times the ordinary footprint of the whole blade. No point probe enters it.
    maximum = sum(max((a - b) ** 2 for a in p for b in d) for p, d in zip(g.P, D))
    P_area = (g.P[0][1] - g.P[0][0]) * (g.P[1][1] - g.P[1][0])
    min_v = P_area * delta**2 / (sp.pi * (delta**2 + maximum) ** 2)
    for k in (Fr(7, 10), Fr(7, 20)):
        brightness = float(k * g.paper_rgb[0] * g.b)
        Dclip = sp.Rational(k * g.paper_rgb[0] * g.b) * readout
        Jmin = brightness * float(min_v) * open_paper(*map(float, where))
        # The added first wave re-enters P in external directions, with angular B_i=1.
        local = (
            Jmin * float(g.paper_rgb[0] * g.b) * g.angular(where)[0] / g.source(where)
        )
        assert at > 0 and local > 0 and Dclip.evalf() > 0
        print(
            "gain",
            float(k),
            "first whole-blade field at its centre",
            brightness * at,
            "exact first clip",
            Dclip.evalf(16),
            "positive old paper return lower bound",
            local,
            flush=True,
        )


if __name__ == "__main__":
    verify()
