"""Unit normalized exitance on every wall point of the native finite Lambertian pair."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import atan, fsum, hypot, log, pi

from .native_wall_quadratic import Pair
from .prepared_bilinear_crossing import CornerField
from .studio_lamp_certificate import scene


def mass(bounds, wall, h):
    """The established double-rectangle primitive, with varying clipped bounds."""

    def differences(k):
        return [
            (x - y, (-1) ** (i + j))
            for (i, x), (j, y) in product(enumerate(bounds[k]), enumerate(wall[k]))
        ]

    def corner(x, y):
        a, b = hypot(h, x), hypot(h, y)
        return (
            y * a * atan(y / a)
            + x * b * atan(x / b)
            - h * h * log(h * h + x * x + y * y) / 2
        )

    return fsum(
        s * t * corner(x, y)
        for (x, s), (y, t) in product(differences(0), differences(1))
    ) / (2 * pi)


@dataclass(frozen=True)
class WallLight:
    g: Pair
    origin: tuple
    bounds: tuple
    wall: tuple
    h: float
    beta: float
    slope: float
    transfer: CornerField

    @classmethod
    def compile(cls, geometry, beta, tilt):
        g = geometry
        lengths = [b - a for a, b in g.P]
        o = tuple((a + b) / 2 for a, b in g.P)
        slope = 4 * tilt / (lengths[0] * lengths[1])
        assert 0 <= abs(tilt) <= beta <= F(1, 20)
        margin = min(min(a - c, d - b) for (a, b), (c, d) in zip(g.P, g.W))
        assert g.gap <= margin
        missing = g.gap**2 / (margin**2 + g.gap**2)
        for rp, rw in zip(g.paper_rgb, g.wall_rgb):
            q = rp * rw
            assert q * (1 + beta + abs(tilt)) < 1
            assert 1 / (4 * q) + beta + abs(tilt) + missing < 1
        t = CornerField.compile(
            ((g.P, ((1, 0), (1, 0)), 1 + beta), (g.P, ((-o[0], 1), (-o[1], 1)), slope)),
            g.gap,
        )
        return cls(
            g,
            tuple(map(float, o)),
            tuple(tuple(map(float, l)) for l in g.P),
            tuple(tuple(map(float, l)) for l in g.W),
            float(g.gap),
            float(beta),
            float(slope),
            t,
        )

    def shape(self, p):
        return (
            1
            + self.beta
            + self.slope * (p[0] - self.origin[0]) * (p[1] - self.origin[1])
        )

    def correction_flux(self, w):
        box = tuple(
            (max(a, c - self.h), min(b, c + self.h))
            for (a, b), c in zip(self.bounds, w)
        )
        if any(a >= b for a, b in box):
            return 0.0
        area = (box[0][1] - box[0][0]) * (box[1][1] - box[1][0])
        mid = tuple((a + b) / 2 for a, b in box)
        return (area * self.shape(mid) - mass(box, self.wall, self.h)) / (4 * self.h**2)

    def wall_reflection(self, w, channel):
        return float(
            self.g.wall_rgb[channel] * self.g.paper_rgb[channel]
        ) * self.transfer(*w)

    def into_paper(self, w, p):
        if any(abs(v - c) > self.h for v, c in zip(w, p)):
            return 1.0
        u = sum((v - c) ** 2 for v, c in zip(w, p))
        return 1 + pi / 4 * (1 + u / self.h**2) ** 2 * (
            self.shape(p) - self.g.wall_to_paper(*p)
        )

    def exterior_supply(self, w, channel):
        v = self.g.paper_to_wall(*w)
        reflected = self.wall_reflection(w, channel)
        return (1 - (1 - reflected) * v - self.correction_flux(w)) / (1 - v)

    def clip_wall(self, box, shift):
        """Oblique orthographic image of a wall rectangle, projected rays continue to paper."""
        shifted = tuple((a + z, b + z) for (a, b), z in zip(box, shift))
        if not all(l <= a < b <= r for (a, b), (l, r) in zip(shifted, self.bounds)):
            raise ValueError("Clip crosses the paper outline in the direction chart")
        area = (box[0][1] - box[0][0]) * (box[1][1] - box[1][0])
        u = sum(z * z for z in shift)
        value = area
        if max(map(abs, shift)) <= self.h:
            mid = tuple((a + b) / 2 for a, b in shifted)
            value += (
                pi
                / 4
                * (1 + u / self.h**2) ** 2
                * (area * self.shape(mid) - mass(shifted, self.wall, self.h))
            )
        return value * self.h / hypot(self.h, hypot(*shift))

    def ray(self, w, paper_intercept, channel, emission=False):
        # A ray missing the paper includes one crossing its infinite support
        # plane outside the true rectangle. The boundary uses the hit trace.
        if paper_intercept is not None and all(
            a <= x <= b for x, (a, b) in zip(paper_intercept, self.bounds)
        ):
            total = self.into_paper(w, paper_intercept)
            return total - self.wall_reflection(w, channel) if emission else total
        source = self.exterior_supply(w, channel)
        return source if emission else source + self.wall_reflection(w, channel)

    def paper(self, p, channel):
        return float(self.g.paper_rgb[channel]) * self.shape(p)


def verify():
    import tracemalloc
    from itertools import pairwise
    from statistics import median
    from time import perf_counter_ns

    from scipy.integrate import dblquad

    def timeit(f, n):
        times = []
        for _ in range(n):
            t = perf_counter_ns()
            v = f()
            times.append(perf_counter_ns() - t)
        tracemalloc.start()
        f()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        return v, median(times) / 1000, peak

    data = scene()
    g, dt, peak = timeit(lambda: Pair.compile(data), 11)
    print("original geometry us/B", dt, peak)
    lights, dt, peak = timeit(
        lambda: (
            WallLight.compile(g, F(0), F(0)),
            WallLight.compile(g, F(1, 20), F(-1, 20)),
        ),
        11,
    )
    print("two fixed angular emitters us/B", dt, peak)
    old, new = lights
    h = old.h

    def integrate(box, fixed, fn, localized=False):
        axes = []
        for limits, z in zip(box, fixed):
            a, b = map(float, limits)
            cuts = (z - h, z, z + h) if localized else (z,)
            axes.append(sorted({a, b, *(v for v in cuts if a < v < b)}))

        def integrand(y, x):
            return (
                fn((x, y))
                * h
                * h
                / (pi * (h * h + (fixed[0] - x) ** 2 + (fixed[1] - y) ** 2) ** 2)
            )

        return sum(
            dblquad(integrand, xl, xr, yl, yr, epsabs=2e-11, epsrel=2e-10)[0]
            for xl, xr in pairwise(axes[0])
            for yl, yr in pairwise(axes[1])
        )

    probes = (
        (old.origin, old.origin),
        ((-0.60, 0.97), (-0.614, 0.959)),
        ((-0.51, 2.63), (-1.3, 1.2)),
    )
    for source in lights:
        for p, w in probes:
            # Check all RGB independently by factoring the native scalar albedos.
            incident = integrate(
                g.W, p, lambda u, p=p, source=source: source.into_paper(u, p), True
            )
            scatter = integrate(g.P, w, source.shape)
            seen = integrate(
                g.P, w, lambda u, w=w, source=source: source.into_paper(w, u), True
            )
            v = integrate(g.P, w, lambda u: 1)
            for channel, (rw, rp) in enumerate(zip(g.wall_rgb, g.paper_rgb)):
                assert abs(float(rp) * incident - source.paper(p, channel)) < 8e-10
                refl = float(rw * rp) * scatter
                assert abs(refl - source.wall_reflection(w, channel)) < 8e-10
                exterior = source.exterior_supply(w, channel)
                assert abs(seen - refl * v + exterior * (1 - v) - 1) < 8e-10
            print(
                "beta / p,w / P / W to paper / emitted to paper and outside",
                source.beta,
                p,
                w,
                source.paper(p, 0),
                source.ray(w, p, 0),
                source.ray(w, p, 0, True),
                source.exterior_supply(w, 0),
                flush=True,
            )

    p, w = probes[1]
    for emit in (False, True):
        for direction in (p, None):
            # A fresh single fixture for a convex mixture has the same prescribed
            # unit exitance. Both original source lobes are frozen during this edit.
            mix = WallLight.compile(g, F(3, 100), F(-3, 100))
            assert (
                abs(
                    0.4 * old.ray(w, direction, 0, emit)
                    + 0.6 * new.ray(w, direction, 0, emit)
                    - mix.ray(w, direction, 0, emit)
                )
                < 2e-12
            )
    for direction in (p, None):
        _, dt, peak = timeit(
            lambda direction=direction: (new.ray(w, direction, 0), new.paper(p, 0)), 501
        )
        print("complete field pair us/B", direction, dt, peak)

    box = ((-0.48, -0.32), (2.42, 2.59))
    shift = (h / 2, -h / 3)
    factor = h / hypot(h, hypot(*shift))
    for light in lights:
        projected = light.clip_wall(box, shift)
        ref = dblquad(
            lambda y, x, light=light: (
                factor * light.ray((x, y), (x + shift[0], y + shift[1]), 0)
            ),
            *box[0],
            *box[1],
        )[0]
        assert abs(ref - projected) < 1e-13
        print("oblique orthographic wall clip", projected)

    # A nonnegative change to either sign of a unit isotropic baseline is legal
    # at every ray. Its *signed* outgoing field difference is known exactly.
    area = (g.P[0][1] - g.P[0][0]) * (g.P[1][1] - g.P[1][0])
    vcap = float(area) / (float(area) + pi * h * h)
    q = float(max(a * b for a, b in zip(g.wall_rgb, g.paper_rgb)))
    envelope = max(0.1 * (9 * pi / 4 + q), 0.1 * (1 + q) / (1 - vcap))
    alpha = 0.005
    assert alpha * envelope < 1
    print(
        "isotropic baseline signed edit / global emitted intensity floor",
        alpha,
        1 - alpha * envelope,
    )
    print(
        "hidden red increase at centre / projected wall increment",
        alpha * (new.paper(old.origin, 0) - old.paper(old.origin, 0)),
        alpha * (new.clip_wall(box, shift) - old.clip_wall(box, shift)),
    )


if __name__ == "__main__":
    verify()
