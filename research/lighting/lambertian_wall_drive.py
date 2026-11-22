"""A positive wall-only drive on the real cavity with a near-native scalar paper albedo."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise
from statistics import median
from time import perf_counter_ns

import sympy as sp

from .native_wall_quadratic import Pair
from .prepared_bilinear_crossing import CornerField
from .rectangle_lamp_program import rectangle
from .region_optics import polygon_moment
from .studio_lamp_certificate import scene
from .surface_geometry import x, y


@dataclass(frozen=True)
class PairDrive:
    geometry: Pair
    origin: tuple
    primary: object
    lower: object
    wall_incident: CornerField
    paper_incident: CornerField

    @classmethod
    def compile(cls, data):
        g = Pair.compile(data)
        o = tuple((a + b) / 2 for a, b in g.P)
        m = min(z for (a, b), (c, d) in zip(g.P, g.W) for z in (a - c, d - b))
        c = m * m / (m * m + g.gap**2)

        def f(w):
            return 1 + (w[0] - o[0]) * (w[1] - o[1]) / 40

        fW = [f(w) for w in rectangle(g.W)]
        fP = [f(w) for w in rectangle(g.P)]
        assert (
            min(fW) - max(a * b for a, b in zip(g.paper_rgb, g.wall_rgb)) * c * max(fP)
            > 0
        )
        lower = c / (c + (1 - c) * max(fW) / min(fP))

        def crossing(box):
            return CornerField.compile(
                ((box, ((1, 0), (1, 0)), 1), (box, ((-o[0], 1), (-o[1], 1)), F(1, 40))),
                g.gap,
            )

        return cls(g, o, c, lower, crossing(g.W), crossing(g.P))

    def shape(self, p):
        return 1 + (p[0] - float(self.origin[0])) * (p[1] - float(self.origin[1])) / 40

    def albedo(self, p, channel=0):
        return (
            float(self.geometry.paper_rgb[channel] * self.primary)
            * self.shape(p)
            / self.wall_incident(*p)
        )

    def source(self, z, paper, channel=0):
        """Independent source components. The first has support only on the wall."""
        g = self.geometry
        if paper:
            return 0, 1 - self.albedo(z, channel) * g.wall_to_paper(*z)
        q = g.paper_rgb[channel] * g.wall_rgb[channel]
        return (
            self.shape(z) - float(q * self.primary) * self.paper_incident(*z),
            1 - float(g.wall_rgb[channel]) * g.paper_to_wall(*z),
        )

    def field(self, z, paper, I, J, channel=0):
        amplitude = (
            float(self.geometry.paper_rgb[channel] * self.primary) if paper else 1
        )
        return I * amplitude * self.shape(z) + J

    def project(self, polygon, paper, I, J, channel, depth, factor):
        shape = 1 + (x - self.origin[0]) * (y - self.origin[1]) / 40
        amp = self.geometry.paper_rgb[channel] * self.primary if paper else 1
        return polygon_moment(factor * (I * amp * shape + J), polygon, depth, 3)


def verify():
    import tracemalloc

    import numpy as np
    from scipy.integrate import dblquad

    data = scene()

    def measured(f, n):
        times = []
        for _ in range(n):
            start = perf_counter_ns()
            v = f()
            times.append(perf_counter_ns() - start)
        tracemalloc.start()
        f()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        return v, median(times) / 1000, peak

    sys, dt, peak = measured(lambda: PairDrive.compile(data), 11)
    g = sys.geometry
    print(
        "compile us/B; c; guaranteed minimum relative BRDF",
        dt,
        peak,
        float(sys.primary),
        float(sys.lower),
        flush=True,
    )

    def direct(p, box, field):
        # Independent area evaluation, split once at the receiver to resolve the finite gap.
        h = float(g.gap)
        (a, b), (c, d) = tuple(tuple(map(float, row)) for row in box)
        px, py = p
        X = sorted({a, b, max(a, min(px, b))})
        Y = sorted({c, d, max(c, min(py, d))})
        return sum(
            dblquad(
                lambda v, u: (
                    field((u, v))
                    * h
                    * h
                    / (np.pi * (h * h + (px - u) ** 2 + (py - v) ** 2) ** 2)
                ),
                lo,
                hi,
                bot,
                top,
                epsabs=2e-11,
                epsrel=4e-10,
            )[0]
            for lo, hi in pairwise(X)
            for bot, top in pairwise(Y)
        )

    wo = (0.19, 2.12)
    pa = (-0.51, 2.61)
    corner = tuple(float(row[0]) for row in g.P)
    # All three channels share the same scalar reflectance ratio.
    for idx in range(3):
        for I, J in ((1, 0), (0.375, 0.75)):
            we = sys.source(wo, False, idx)
            pe = sys.source(pa, True, idx)
            incident_p = direct(
                pa, g.W, lambda w, I=I, J=J, idx=idx: sys.field(w, False, I, J, idx)
            )
            incident_w = direct(
                wo, g.P, lambda p, I=I, J=J, idx=idx: sys.field(p, True, I, J, idx)
            )
            assert (
                abs(
                    I * pe[0]
                    + J * pe[1]
                    + sys.albedo(pa, idx) * incident_p
                    - sys.field(pa, True, I, J, idx)
                )
                < 2e-11
            )
            assert (
                abs(
                    I * we[0]
                    + J * we[1]
                    + float(g.wall_rgb[idx]) * incident_w
                    - sys.field(wo, False, I, J, idx)
                )
                < 2e-11
            )
        assert (
            float(sys.lower) <= sys.albedo(corner, idx) / float(g.paper_rgb[idx]) <= 1
        )
    print(
        "wall returned fraction, near interior / finite edge / exterior",
        *[
            1 - sys.source(z, False)[0] / sys.field(z, False, 1, 0)
            for z in (wo, corner, (-3.0, 0.2))
        ],
    )
    _, dt, peak = measured(
        lambda: (sys.field(wo, False, 1, 0.3), sys.field(pa, True, 1, 0.3)), 501
    )
    print("two complete field reads us / traced bytes", dt, peak)
    R = sp.Rational
    polygon = (
        (R(-52, 100), R(255, 100)),
        (R(-46, 100), R(254, 100)),
        (R(-45, 100), R(262, 100)),
        (R(-50, 100), R(265, 100)),
    )
    # Physical optical axis (3/5,0,4/5), unit focal length. Eye 2cm inside
    # the gap; the clip lies on the paper and no other cavity face intervenes.
    eye = (R(-53, 100), R(260, 100))
    height = R(1, 50)
    depth = 3 * (x - eye[0]) / 5 + 4 * height / 5
    start = perf_counter_ns()
    c0 = sys.project(polygon, True, 1, 0, 0, depth, height)
    c1 = sys.project(polygon, True, 0, 1, 0, depth, height)
    elapsed = (perf_counter_ns() - start) / 1e6
    mix = sys.project(polygon, True, R(3, 8), R(3, 4), 0, depth, height)
    assert sp.simplify(mix - 3 * c0 / 8 - 3 * c1 / 4) == 0
    print(
        "two perspective profiles and mixed clipped integral",
        *[float(z) for z in (c0, c1, mix)],
        "projection setup ms",
        elapsed,
    )
    # Check positivity and actual two-coordinate variation by an exact rectangular cross difference.
    spots = rectangle(g.P)
    mixed = (
        sys.field(tuple(map(float, spots[2])), True, 1, 0)
        + sys.field(tuple(map(float, spots[0])), True, 1, 0)
        - sum(sys.field(tuple(map(float, spots[i])), True, 1, 0) for i in (1, 3))
    )
    assert (
        abs(
            mixed
            - float(
                g.paper_rgb[0]
                * sys.primary
                * (g.P[0][1] - g.P[0][0])
                * (g.P[1][1] - g.P[1][0])
                / 40
            )
        )
        < 1e-14
    )


if __name__ == "__main__":
    verify()
