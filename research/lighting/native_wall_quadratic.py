"""Restore the whole ordinary artwork wall, keeping one passive angular paper coating."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import sqrt
from statistics import median
from time import perf_counter_ns

from .prepared_bilinear_crossing import CornerField
from .studio_lamp_certificate import ranges, scene


def rectangle_field(bounds, gap):
    return CornerField.compile(((bounds, ((1, 0), (1, 0)), 1),), gap)


@dataclass(frozen=True)
class Pair:
    P: tuple
    W: tuple
    gap: object
    wall_to_paper: object
    paper_to_wall: object
    paper_rgb: tuple
    wall_rgb: tuple
    b: object

    @classmethod
    def compile(cls, data):
        sheets = {s["id"]: s for s in data["sheets"]}
        p, w = sheets["print-paper"], sheets["north-wall"]
        P, W = ranges(p)[:2], ranges(w)[:2]
        h = p["center"][2] - w["center"][2]
        return cls(
            P,
            W,
            h,
            rectangle_field(W, h),
            rectangle_field(P, h),
            tuple(p["color"]),
            tuple(w["color"]),
            Fr(99, 100),
        )

    def source(self, p):
        return self.wall_to_paper(*map(float, p))

    def uniform(self, w):
        v = self.paper_to_wall(*map(float, w))
        return tuple(
            (1 + sqrt(1 + 4 * float(rp * rw * self.b) * v)) / 2
            for rp, rw in zip(self.paper_rgb, self.wall_rgb)
        )

    def angular(self, w):
        if not all(lo <= a <= hi for a, (lo, hi) in zip(w, self.W)):
            return (1, 1, 1)
        return tuple(1 / g for g in self.uniform(w))

    def fields(self, w, intercept, intensity):
        return tuple(intensity * v for v in self.uniform(w)), tuple(
            intensity * float(r * self.b) * a
            for r, a in zip(self.paper_rgb, self.angular(intercept))
        )

    def fraction(self, p, one, two):
        s = self.source(p)
        return tuple(
            float(self.b) * a * b / s
            for a, b in zip(self.angular(one), self.angular(two))
        )

    def uniform_bounds(self):
        margin = min(min(a - c, d - b) for (a, b), (c, d) in zip(self.P, self.W))
        smin = margin**2 / (margin**2 + self.gap**2)
        upper = Fr(31, 20)
        assert upper * (upper - 1) > max(self.paper_rgb) * max(self.wall_rgb) * self.b
        assert self.b < smin
        return self.b / upper**2, self.b / smin


def verify():
    import tracemalloc
    from math import pi

    from scipy.integrate import dblquad

    data = scene()
    start = perf_counter_ns()
    g = Pair.compile(data)
    construction = (perf_counter_ns() - start) / 1000
    tracemalloc.start()
    Pair.compile(data)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "full native wall, paper BRDF fraction",
        *[float(q) for q in g.uniform_bounds()],
        "geometry us / peak bytes",
        construction,
        peak,
        flush=True,
    )
    mid = tuple((a + b) / 2 for a, b in g.P)
    for point in (mid, (Fr(-3, 5), Fr(1)), (Fr(3), Fr(3))):
        wall, paper = g.fields(point, point, 1)
        print("W / P toward W, RGB", tuple(map(float, point)), wall, paper, flush=True)
        # Check the complete *physical* paper source -> wall area balance independently.
        # The lobe for fixed wall receiver is constant across the integrating paper.
        h = float(g.gap)
        wx, wy = map(float, point)

        def density(y, x, wx=wx, wy=wy, h=h):
            return h * h / (pi * (h * h + (x - wx) ** 2 + (y - wy) ** 2) ** 2)

        v = dblquad(density, *map(float, g.P[0]), *map(float, g.P[1]), epsabs=1e-12)[0]
        for ww, pp, rw in zip(wall, paper, g.wall_rgb):
            assert abs(1 + float(rw) * pp * v - ww) < 2e-12
    # The reverse integrand is identically constant after applying the actual angular weight.
    for p in (mid, (Fr(-3, 5), Fr(1))):
        for w in (mid, (Fr(3), Fr(3))):
            frac = g.fraction(p, w, mid)
            for i, brdf in enumerate(frac):
                assert (
                    abs(
                        brdf * g.uniform(w)[i]
                        - float(g.b) * g.angular(mid)[i] / g.source(p)
                    )
                    < 2e-15
                )
    # For a view pointing away from the finite wall, the exact projected paper field is constant.
    clip = ((Fr(-3, 5), Fr(-29, 50)), (Fr(1), Fr(6, 5)))
    area = (clip[0][1] - clip[0][0]) * (clip[1][1] - clip[1][0])
    outside = (Fr(4), Fr(3, 2))
    _, paper = g.fields(mid, outside, 1)
    assert g.angular(outside) == (1, 1, 1)
    print(
        "external-direction paper chart integral",
        *[float(area) * v for v in paper],
        flush=True,
    )
    timings = []
    for _ in range(401):
        start = perf_counter_ns()
        g.fields(mid, mid, 1)
        timings.append(perf_counter_ns() - start)
    print("whole-field pair RGB median us", median(timings) / 1000, flush=True)
    return g


if __name__ == "__main__":
    verify()
