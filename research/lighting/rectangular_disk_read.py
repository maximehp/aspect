"""A native disk quadrupole crossing the entire artwork rectangle to its axis."""

from dataclasses import dataclass
from fractions import Fraction as F

import mpmath as mp

from .disk_return_moments import val
from .native_wall_quadratic import Pair
from .studio_lamp_certificate import scene


@dataclass(frozen=True)
class SecondCorner:
    R: object
    h: object
    origin_residue: object
    residues: tuple

    @classmethod
    def compile(cls, radius, gap):
        R, h = val(radius), val(gap)
        root = mp.hypot(R, 2 * h)
        poles = (-R / h, -(R + root) / (2 * h), 2 * h / (R + root))
        a = R**2 - h**2
        c = 1 / (mp.pi * R * h)
        origin = c * h * R / mp.fprod(q * q for q in poles)
        residues = []
        for i, p in enumerate(poles):
            others = poles[:i] + poles[i + 1 :]
            weight = c / mp.fprod((p - q) ** 2 for q in others)
            U = a + h * R * (p - 1 / p)
            deriva = -weight * h * R * (1 + 1 / p**2)
            slope = -sum(2 / (p - q) for q in others)
            residues.append((p, weight, U, deriva, slope))
        return cls(R, h, origin, tuple(residues))

    def primitive(self, u):
        R, h = self.R, self.h
        b = 2 * h * R
        v = u - (R**2 - h**2)
        delta = mp.hypot(v, b)
        s = b / (delta - v) if v < 0 else (v + delta) / b
        result = self.origin_residue * mp.log(s)
        for pole, weight, U, deriva, slope in self.residues:
            double = weight * (u - U)
            result += (deriva + slope * double) * mp.log(abs(s - pole))
            result -= double / (s - pole)
        return result

    def rectangle(self, bounds, axis):
        (xl, xr), (yl, yr) = (
            tuple(val(s) - val(o) for s in limits) for limits, o in zip(bounds, axis)
        )
        return (
            self.primitive(xr**2 + yr**2)
            - self.primitive(xr**2 + yl**2)
            - self.primitive(xl**2 + yr**2)
            + self.primitive(xl**2 + yl**2)
        ) / 4


def verify():
    import tracemalloc
    from itertools import pairwise
    from math import hypot, pi
    from statistics import median
    from time import perf_counter_ns

    from scipy.integrate import dblquad

    from .native_disk_pair import disk

    g = Pair.compile(scene())
    R, h = F(3, 5), float(g.gap)
    mp.mp.dps = 45
    start = perf_counter_ns()
    query = SecondCorner.compile(R, g.gap)
    print("compile us", (perf_counter_ns() - start) / 1000)
    o = tuple((a + b) / 2 for a, b in g.P)
    positions = [o, (o[0] - F(1, 2), o[1] + F(4, 5)), tuple(l[0] for l in g.P)]
    for axis in positions:
        assert all(a <= v - R < v + R <= b for v, (a, b) in zip(axis, g.W))
        expected = query.rectangle(g.P, axis)
        X, Y = (tuple(map(float, (a - v, b - v))) for v, (a, b) in zip(axis, g.P))

        # Independently transfer two positive wall lights and take the difference.
        # Both use the proved whole-disk action, then the actual finite paper area.
        def row(y, x, tilt):
            u, radius = x * x + y * y, float(R)
            d = hypot(u + h * h - radius**2, 2 * h * radius)
            b = 2 * radius**2 / (radius**2 + h * h + u + d)
            first = disk(hypot(x, y), radius, h) * (1 + tilt * b**2 * x * y / radius**2)
            return h * h * first / (pi * (h * h + u) ** 2)

        def intervals(limits):
            a, b = limits
            return pairwise([a, 0, b] if a < 0 < b else [a, b])

        def reference(tilt, X=X, Y=Y):
            return sum(
                dblquad(row, xl, xr, yl, yr, args=(tilt,), epsabs=2e-12, epsrel=2e-12)[
                    0
                ]
                for xl, xr in intervals(X)
                for yl, yr in intervals(Y)
            )

        plus, minus = reference(1), reference(-1)
        assert abs(float(expected) - (plus - minus) / 2) < 3e-13
        print(
            "axis / native second-flight texture / two positive references",
            tuple(map(float, axis)),
            mp.nstr(expected, 17),
            plus,
            minus,
        )

    times = []
    for _ in range(61):
        start = perf_counter_ns()
        query.rectangle(g.P, positions[-1])
        times.append(perf_counter_ns() - start)
    tracemalloc.start()
    query.rectangle(g.P, positions[-1])
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("four corners median us / peak Python bytes", median(times) / 1000, peak)


if __name__ == "__main__":
    verify()
