"""A fixed point-lamp pattern change in a connected, predominantly bare 4 cm cavity."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import pairwise, product
from math import pi, prod

from .native_wall_quadratic import Pair
from .studio_lamp_certificate import rectangles, scene


def mu(s):
    return 1 + s / 8 + s * s / 192


def dmu(s):
    return 1 / 8 + s / 96


@dataclass(frozen=True)
class Fixture:
    g: Pair
    width: object
    active: tuple
    remote: tuple
    edge: object
    blade: object
    blade_y: tuple
    k: float
    bridge: float
    gain: tuple
    intensity: float
    source: tuple
    height: float
    retained: float
    amplitude: float = 0.02
    support: tuple = (0.10, 0.45)

    @classmethod
    def compile(cls, data):
        g = Pair.compile(data)
        side = Fr(1, 50)
        (ax, ay) = (Fr(-607, 1000), Fr(37, 20))
        A = ((ax, ax + side), (ay, ay + side))
        dy = Fr(3, 25)
        E = (A[0], (ay + dy, ay + dy + side))
        for box in (A, E):
            assert all(l < a < b < r for (a, b), (l, r) in zip(box, g.P))
            assert all(l < a < b < r for (a, b), (l, r) in zip(box, g.W))
        assert {k: v for k, v in rectangles(data, A).items() if v != "clear"} == {
            "north-wall": "receiving endpoint"
        }
        edge = ax + side / 2
        width = Fr(11, 1000)
        by = (ay - Fr(1, 1000), ay + side + Fr(1, 1000))
        assert edge - width < A[0][0] and edge + width > A[0][1]
        assert (
            by[1] < (ay + E[1][0]) / 2
        )  # Every mixed aperture chord misses the blade in y.
        light = data["lamp"]
        height = light[2] - next(
            s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
        )
        active_right = ax + side * Fr(45, 100)
        assert (
            active_right + (light[0] - active_right) * g.gap / (2 * height)
            < edge - width
        )
        den = max(
            (light[0] - v) ** 2 + (light[1] - z) ** 2 + height**2
            for v, z in product(*A)
        )
        max_drive = (
            (1 + Fr(1, 8))
            * Fr(1, 50)
            * (2 + Fr(3, 16) * Fr(35, 100) * (Fr(1, 8) + Fr(1, 96)) + Fr(1, 64))
        )
        # The original red lamp and its edited angular intensity are both positive.
        assert (g.wall_rgb[0] * data["rgb"][0] * height) ** 2 > max_drive**2 * den**3
        h = g.gap
        carrier = Fr(9, 8) ** 2
        c = h**2 / (4 * carrier * (h * h + 2 * side**2) ** 2)
        bridge = h**2 / (4 * carrier * (h * h + side**2 + (side + dy) ** 2) ** 2)
        m = min(a - l for (a, b), (l, r) in zip(g.P, g.W))
        m = min(m, *(r - b for (a, b), (l, r) in zip(g.P, g.W)))
        lower = prod(b - a for a, b in g.P) * m**2 / (m**2 + h * h)
        retention = 1 - (2 * side**2 + width * (by[1] - by[0])) / lower
        return cls(
            g,
            side,
            A,
            E,
            edge,
            width,
            by,
            float(c),
            float(bridge),
            tuple(float(u * c * side**2) for u in (g.wall_rgb[0], g.paper_rgb[0])),
            float(data["rgb"][0]),
            tuple(map(float, light[:2])),
            float(height),
            float(retention),
        )

    def inside(self, point, box):
        return all(float(a) <= p <= float(b) for p, (a, b) in zip(point, box))

    def uv(self, point):
        return tuple(
            (p - float(a)) / float(self.width) for p, (a, _) in zip(point, self.active)
        )

    def point(self, s, t, box=None):
        if box is None:
            box = self.active
        return tuple(float(a) + v * float(self.width) for v, (a, b) in zip((s, t), box))

    def transmission(self, w, p):
        # At z=h/3 straight directions determine both finite-plane intercepts.
        A, B = self.inside(w, self.active), self.inside(p, self.active)
        if not (A or B):
            return 1.0
        if A and B:
            ka = self.k
            u, v = self.uv(w)
            s, t = self.uv(p)
            weight = (1 + u * v / 8) * (1 + s * t / 8)
        elif (A and self.inside(p, self.remote)) or (B and self.inside(w, self.remote)):
            ka = self.bridge
            u, v = self.uv(w if A else p)
            weight = 1 + u * v / 8
        else:
            return 0.0
        return ka * weight / self.bare(w, p)

    def bare(self, w, p):
        h = float(self.g.gap)
        d = h * h + sum((x - y) ** 2 for x, y in zip(w, p))
        return h * h / (pi * d * d)

    def clear(self, w, p, prefix):
        x, y = tuple((a + b) / 2 for a, b in zip(w, p))
        lo, hi = (
            (self.edge, self.edge + self.blade)
            if prefix
            else (self.edge - self.blade, self.edge)
        )
        return not (
            float(lo) <= x <= float(hi)
            and float(self.blade_y[0]) <= y <= float(self.blade_y[1])
        )

    def profiles(self, s):
        l, r = self.support
        if not l < s < r:
            return (0.0, 0.0, 0.0)
        d = r - l
        t = (s - l) / d
        v = t * (1 - t)
        pp = d * 3 * v * v * (1 - 2 * t)
        p2 = 6 * v * (1 - 2 * t) ** 2 - 6 * v * v
        b = 1 - s
        B = mu(b)
        return d * d * v**3, -pp / B, (-p2 / B - pp * dmu(b) / B**2) / mu(s)

    def drive(self, p):
        if not self.inside(p, self.active):
            return 0.0
        a, t = self.uv(p)
        phi, _, A = self.profiles(a)
        return (
            self.amplitude * (1 + a * t / 8) * (A - self.gain[0] * self.gain[1] * phi)
        )

    def lamp_intensity(self, p):
        d = self.height**2 + sum((x - y) ** 2 for x, y in zip(self.source, p))
        return self.intensity + self.drive(p) * d**1.5 / (
            self.height * float(self.g.wall_rgb[0])
        )

    def change(self, p, paper, prefix):
        if not self.inside(p, self.active):
            return 0.0
        a, t = self.uv(p)
        _, H, A = self.profiles(1 - a if paper else a)
        value = (1 if prefix else -1) * self.gain[1] * H if paper else A
        return self.amplitude * (1 + a * t / 8) * value


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import sympy as sp
    from scipy.integrate import dblquad

    from .surface_geometry import x

    data = scene()
    start = perf_counter_ns()
    a = Fixture.compile(data)
    print(
        "geometry/certification ms / bare exchange retained / active round-trip coefficient",
        (perf_counter_ns() - start) / 1e6,
        a.retained,
        prod(a.gain),
    )
    paper_region = ((0.60, 0.72), (0.12, 0.83))
    # Region chosen after freezing the coating, blade and lamp.
    l, r = map(sp.Rational, ("0.10", "0.45"))
    t = (1 - x - l) / (r - l)
    H = -(r - l) * 3 * (t * (1 - t)) ** 2 * (1 - 2 * t) / (1 + x / 8 + x * x / 192)
    bot, top = map(sp.Rational, (".12", ".83"))
    weight = (top - bot) + x * (top**2 - bot**2) / 16
    anti = sp.integrate(sp.cancel(H * weight), x, risch=True)
    assert not anti.has(sp.Integral) and sp.cancel(anti.diff(x) - H * weight) == 0
    lo, hi = map(sp.Rational, (".60", ".72"))
    clip = (
        float((anti.subs(x, hi) - anti.subs(x, lo)).evalf(35))
        * a.amplitude
        * a.gain[1]
        * float(a.width**2)
    )
    for positive in (True, False):
        for paper in (False, True):
            for target in [
                a.point(0.23, 0.81),
                a.point(0.69, 0.81),
                a.point(0.4, 0.3, a.remote),
                (-0.1, 1.75),
            ]:

                def integrand(t, s, paper=paper, target=target, positive=positive):
                    p = a.point(s, t)
                    w, q = (p, target) if paper else (target, p)
                    tau = a.transmission(w, q)
                    assert 0 <= tau <= 1
                    return (
                        a.bare(w, q)
                        * tau
                        * a.clear(w, q, positive)
                        * a.change(p, not paper, positive)
                        * float(a.width**2)
                    )

                knots = sorted(
                    {
                        0,
                        1,
                        *a.support,
                        *(1 - s for s in a.support),
                        max(0.0, min(1.0, 1 - a.uv(target)[0])),
                    }
                )
                incident = sum(
                    dblquad(integrand, v, w, 0, 1, epsabs=1e-17)[0]
                    for v, w in pairwise(knots)
                )
                rho = float((a.g.paper_rgb if paper else a.g.wall_rgb)[0])
                direct = 0 if paper else a.drive(target)
                calculated = direct + rho * incident
                assert abs(calculated - a.change(target, paper, positive)) < 5e-15
        p = a.point(0.69, 0.81)
        v = dblquad(
            lambda t, s, positive=positive: a.change(a.point(s, t), True, positive),
            *paper_region[0],
            *paper_region[1],
            epsabs=1e-13,
        )[0] * float(a.width**2)
        assert abs(v - (clip if positive else -clip)) < 1e-20
        print(
            "prefix / fixed lamp at edited direction / wall change / paper change / paper clip",
            positive,
            a.lamp_intensity(a.point(0.23, 0.81)),
            a.change(a.point(0.23, 0.81), False, positive),
            a.change(p, True, positive),
            v,
        )
    timings = []
    p = a.point(0.69, 0.81)
    for _ in range(101):
        start = perf_counter_ns()
        a.change(p, True, True)
        timings.append((perf_counter_ns() - start) / 1000)
    tracemalloc.start()
    a.change(p, True, True)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("hidden paper query / us / bytes", median(timings), peak)


if __name__ == "__main__":
    verify()
