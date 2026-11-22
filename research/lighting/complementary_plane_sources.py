"""Two complementary straight-blade equilibria of the original three planar materials."""

from collections import Counter
from dataclasses import dataclass
from itertools import pairwise

import sympy as sp

from .rigid_shutter_sweep import compile_sweep
from .surface_geometry import u, v
from .three_plane_feedback import Q, geometry, scene, shutter, x, y

L, R = sp.S.One, Q(5, 4)
HALF = Q(1, 2)
H = sp.Matrix([[0, HALF, 1], [HALF, 0, 1], [1, 1, 0]])


def clamp(z):
    return min(R, max(L, z))


def polynomial_primitive(f):
    return sp.Poly(f, x).integrate().as_expr()


def primitive_rational(f, p):
    """One-pole rational primitive; the pole lies strictly below all charts."""
    num, den = sp.cancel(f).as_numer_denom()
    D = sp.Poly(den, x, domain=sp.QQ).shift(p)
    assert len(D.terms()) == 1
    [(d, scale)] = D.terms()
    result = 0
    for (power,), c in sp.Poly(num, x, domain=sp.QQ).shift(p).terms():
        n = power - d[0] + 1
        result += c / scale * (sp.log(x - p) if n == 0 else (x - p) ** n / n)
    return result


@dataclass(frozen=True)
class Cum:
    knots: tuple
    branches: tuple

    def read(self, z):
        for upper, fn in zip(self.knots[1:], self.branches):
            if z <= upper:
                return fn.subs(x, z)
        raise ValueError("Outside the physical intercept interval")

    @classmethod
    def integrate(cls, edges, pieces, pole):
        branches = []
        base = sp.S.Zero
        for (l, r), piece in zip(pairwise(edges), pieces):
            P = primitive_rational(piece, pole)
            fn = P - P.subs(x, l) + base
            branches.append(fn)
            base = fn.subs(x, r)
        return cls(tuple(edges), tuple(branches))


@dataclass(frozen=True)
class OneCrossing:
    k: object
    p: object
    incoming: tuple
    knots: tuple
    cumulative: Cum

    def cap(self, z):
        return clamp(self.k * z / (z - self.p))

    def value(self, z):
        for right, b in zip(self.knots[1:], self.incoming):
            if z <= right:
                return b.subs(x, z)
        raise ValueError("Outside the physical intercept interval")

    @classmethod
    def compile(cls, k, p, source, mu):
        primitive = polynomial_primitive(mu * source)
        primitive -= primitive.subs(x, L)
        edges = tuple(sorted({L, R, clamp(p * R / (R - k)), clamp(p * L / (L - k))}))
        branches = []
        for a, b in pairwise(edges):
            mid = (a + b) / 2
            c = k * mid / (mid - p)
            cap = L if c <= L else R if c >= R else k * x / (x - p)
            branches.append(sp.cancel(primitive.subs(x, cap)))
        accumulated = Cum.integrate(edges, [mu * b for b in branches], p)
        return cls(k, p, tuple(branches), edges, accumulated)


@dataclass(frozen=True)
class Base:
    mu: object
    S: object
    gains: tuple
    averaged: object
    width: object

    @classmethod
    def compile(cls):
        faces, coats = scene()
        links = geometry(faces, coats, [], Counter())
        density = links[0, 1].density
        amp = density.subs({x: 0, y: 0, u: 0, v: 0})
        w = sp.factor(density.subs({u: 0, v: 0}) / amp)
        assert all(
            sp.cancel(link.density - amp * w * w.xreplace({x: u, y: v})) == 0
            for link in links.values()
        )
        mu = sp.integrate(w * w, (y, L, R)).expand()
        S = sp.integrate(mu, (x, L, R))
        gains = tuple(f.reflectance * amp for f in faces)
        prop = (sp.eye(3) - S * sp.diag(*gains) * H).inv()
        cell = compile_sweep(faces, shutter(False), shutter(True))
        assert cell[0, 2] is cell[1, 2] is None
        assert (cell[0, 1].low, cell[0, 1].high) == (HALF, Q(3, 4))
        return cls(mu, S, gains, prop, sp.Rational(cell[0, 1].width))


@dataclass(frozen=True)
class Lamps:
    base: Base
    mean: tuple
    mass: tuple
    cross: tuple
    constants: tuple
    delta_mass: tuple

    @classmethod
    def compile(cls, base, edge, ha, hb):
        if (
            not HALF < edge < Q(3, 4)
            or not edge - base.width <= HALF <= Q(3, 4) <= edge + base.width
        ):
            raise ValueError(
                "The two finite translations must complement the physical bundle"
            )
        m = [sp.integrate(base.mu * z, (x, L, R)) for z in (ha, hb)]
        gc = base.gains[2]
        hc = gc * sum(m)
        m.append(base.S * hc)
        cross = (
            OneCrossing.compile(HALF, edge, hb, base.mu),
            OneCrossing.compile(edge, HALF, ha, base.mu),
        )
        lhs = sp.Matrix(
            [
                base.gains[i] * (law.cumulative.read(R) - base.S * m[1 - i] / 2)
                for i, law in enumerate(cross)
            ]
            + [0]
        )
        ym = base.averaged * lhs
        constants = sp.diag(*base.gains) * H * ym
        for i in (0, 1):
            constants[i] -= base.gains[i] * m[1 - i] / 2
        return cls(base, (ha, hb, hc), tuple(m), cross, tuple(constants), tuple(ym))

    def delta(self, i, z):
        return self.constants[i] + (
            self.base.gains[i] * self.cross[i].value(z) if i < 2 else 0
        )

    def field(self, i, z, depth, visible_prefix):
        return (1 + z * depth / 8) * (
            self.mean[i].subs(x, z) + (1 if visible_prefix else -1) * self.delta(i, z)
        )

    def source(self, i, z, depth):
        if i == 2:
            return sp.S.Zero
        j = 1 - i
        cap = self.cross[i].cap(z)
        primitive = polynomial_primitive(self.base.mu)
        first_mass = primitive.subs(x, cap) - primitive.subs(x, L)
        returned = (
            self.base.gains[j] * self.cross[j].cumulative.read(cap)
            + self.constants[j] * first_mass
        )
        h = self.mean[i].subs(x, z) - self.base.gains[i] * (
            (H * sp.Matrix(self.mass))[i] + returned - self.delta_mass[j] / 2
        )
        return (1 + z * depth / 8) * h

    def clip_c(self, box, visible_prefix):
        (a, b), (c, d) = box
        carrier = (b - a) * (d - c) + (b * b - a * a) * (d * d - c * c) / 32
        return carrier * (
            self.mean[2] + (1 if visible_prefix else -1) * self.delta(2, x)
        )


def verify():
    import tracemalloc
    from time import perf_counter_ns

    from scipy.integrate import quad

    start = perf_counter_ns()
    base = Base.compile()
    print(
        "physical base geometry and averaged equilibrium ms",
        (perf_counter_ns() - start) / 1e6,
    )
    # For these polynomial means a simple positive bound is uniform in both poses.
    q = 2 * base.S * max(base.gains)
    assert q < sp.Rational(1, 1000) and 1 - 2 * q - 2 * q * q / (1 - q) > Q(99, 100)
    for edge in (Q(5, 8), Q(27, 40)):
        for ha, hb in (
            (sp.S.One, sp.S.One),
            (1 + (x - 1) + (x - 1) ** 2, 1 + (x - 1) / 2),
        ):
            start = perf_counter_ns()
            l = Lamps.compile(base, edge, ha, hb)
            print(
                "edge / mean laws / two-field prep ms",
                edge,
                (ha, hb),
                (perf_counter_ns() - start) / 1e6,
            )
            # Independently integrate both actual clear bundles and unchanged C chords.
            # Cached lambdified *exact* branches keep verification cheap.
            mu = sp.lambdify(x, base.mu, "math")
            funcs = []
            for i in (0, 1):
                funcs.append(
                    [
                        sp.lambdify(
                            x, (l.mean[i], l.constants[i] + base.gains[i] * b), "math"
                        )
                        for b in l.cross[i].incoming
                    ]
                )

            def h(i, z, sign, l=l, funcs=funcs):
                if i == 2:
                    return float(l.mean[2] + sign * l.constants[2])
                j = next(
                    k
                    for k, upper in enumerate(l.cross[i].knots[1:])
                    if z <= float(upper)
                )
                mean, difference = funcs[i][j](z)
                return mean + sign * difference

            for sign in (1, -1):

                def area(i, a, b, h=h, sign=sign, l=l, mu=mu):
                    if a == b:
                        return 0.0
                    splits = l.cross[i].knots[1:-1] if i < 2 else ()
                    return quad(
                        lambda coordinate: mu(coordinate) * h(i, coordinate, sign),
                        a,
                        b,
                        points=[float(v) for v in splits if a < v < b],
                    )[0]

                full = [area(i, 1, 1.25) for i in (0, 1, 2)]
                for i in (0, 1, 2):
                    for z in (Q(101, 100), Q(117, 100), Q(123, 100)):
                        depth = Q(11, 10)
                        E = float(l.source(i, z, depth))
                        if i == 2:
                            coupling = full[0] + full[1]
                            assert not E
                        else:
                            assert E > 0.99
                            cap = float(l.cross[i].cap(z))
                            j = 1 - i
                            coupling = full[2] + (
                                area(j, 1, cap) if sign == 1 else area(j, cap, 1.25)
                            )
                        physical = (
                            E + float(base.gains[i] * (1 + z * depth / 8)) * coupling
                        )
                        assert (
                            abs(physical - float(l.field(i, z, depth, sign == 1)))
                            < 4e-14
                        )
                box = ((Q(17, 16), Q(6, 5)), (Q(33, 32), Q(19, 16)))
                print(
                    "prefix / three free fields / third-face area",
                    sign,
                    [
                        float(l.field(i, Q(117, 100), Q(11, 10), sign == 1))
                        for i in (0, 1, 2)
                    ],
                    float(l.clip_c(box, sign == 1)),
                )
            assert l.clip_c(box, True) != l.clip_c(box, False)
    tracemalloc.start()
    last = Lamps.compile(base, Q(5, 8), ha, hb)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "two-lamp preparation peak traced bytes",
        peak,
        "knot counts",
        [len(c.knots) for c in last.cross],
    )


if __name__ == "__main__":
    verify()
