"""An exact wall-only light edit on both partial poses of the original planar triangle."""

from dataclasses import dataclass
from time import perf_counter_ns

import sympy as sp

from .complementary_plane_sources import HALF, Base, L, R
from .three_plane_feedback import Q, x


@dataclass(frozen=True)
class Edit:
    edge: object
    ends: tuple
    phi: object
    primitive: object
    layer: object
    emitter: object
    gains: tuple
    coefficient: object

    @classmethod
    def compile(cls, base, edge, ends):
        a, b = ends
        cut = HALF * x / (x - edge)
        assert L < a < b < R and L < cut.subs(x, b) < cut.subs(x, a) < R
        width = b - a
        u = (x - a) / width
        phi = width**2 * (u * (1 - u)) ** 3
        density = base.mu.subs(x, cut) * sp.diff(cut, x)
        H = sp.factor(sp.diff(phi, x) / density)
        layer = sp.factor(sp.diff(H, x) / base.mu)
        emitter = layer - base.gains[0] * base.gains[1] * phi
        # Bounds on the fixed physical lamp even where the edit is negative.
        m = base.mu.subs(x, L)
        slope = base.mu.diff(x).subs(x, R)
        gp = HALF * edge / (b - edge) ** 2
        log_slope = slope / m * HALF * edge / (a - edge) ** 2 + 2 / (a - edge)
        bound = (2 + 3 * width * log_slope / 16) / (gp * m**2) + base.gains[
            0
        ] * base.gains[1] * width**2 / 64
        strength = Q(1, 100)
        assert strength * (1 + R * R / 8) * bound < Q(1, 2)
        assert all(sp.cancel(k.subs(x, z)) == 0 for z in ends for k in (H, phi, layer))
        assert sp.cancel(base.mu * layer - sp.diff(H, x)) == 0
        assert sp.cancel(density * H - sp.diff(phi, x)) == 0
        return cls(edge, ends, phi, H, layer, emitter, base.gains, strength)

    def eval(self, law, z):
        return law.subs(x, z) if self.ends[0] < z < self.ends[1] else sp.S.Zero

    def light(self, a, t):
        return (
            1
            + (a - 1) * (t - 1)
            + self.coefficient * (1 + a * t / 8) * self.eval(self.emitter, a)
        )

    def change(self, i, z, t, visible_prefix):
        scale = self.coefficient * (1 + z * t / 8)
        if i == 0:
            return scale * self.eval(self.layer, z)
        if i == 1:
            a = self.edge * z / (z - HALF)
            return (
                (1 if visible_prefix else -1)
                * scale
                * self.gains[1]
                * self.eval(self.primitive, a)
            )
        return sp.S.Zero


def verify():
    import tracemalloc
    from statistics import median

    from scipy.integrate import quad

    base = Base.compile()
    a, b = Q(11, 10), Q(6, 5)
    start = perf_counter_ns()
    e = Edit.compile(base, Q(5, 8), (a, b))
    print(
        "certified single-light edit preparation ms", (perf_counter_ns() - start) / 1e6
    )
    A = sp.lambdify(x, e.layer, "math")
    B = sp.lambdify(x, e.primitive, "math")
    mu = sp.lambdify(x, base.mu, "math")
    left, right = map(float, e.ends)
    edge = float(e.edge)
    mask = lambda z: 0.5 * z / (z - edge)
    inverse = lambda z: edge * z / (z - 0.5)

    def fa(z):
        return A(z) if left < z < right else 0.0

    def fb(z):
        aa = inverse(z)
        return B(aa) if left < aa < right else 0.0

    def integrate(fn, l, r, breaks):
        return quad(
            lambda z: mu(z) * fn(z),
            l,
            r,
            points=[x for x in breaks if l < x < r],
            epsabs=4e-14,
        )[0]

    assert abs(integrate(fa, 1, 1.25, [left, right])) < 2e-11
    assert abs(integrate(fb, 1, 1.25, [mask(right), mask(left)])) < 2e-13
    for positive in (True, False):
        for z in (Q(9, 8), Q(23, 20), Q(59, 50)):
            t = Q(11, 10)
            cap = min(1.25, max(1.0, mask(float(z))))
            l, r = (1.0, cap) if positive else (cap, 1.25)
            normalized = integrate(fb, l, r, [mask(right), mask(left)]) * (
                1 if positive else -1
            )
            assert abs(normalized - float(e.eval(e.phi, z))) < 1e-14
            zB = HALF * z / (z - e.edge)
            aa = float(z)
            l, r = (1.0, aa) if positive else (aa, 1.25)
            value = integrate(fa, l, r, [left, right])
            assert (
                abs(value - float(e.eval(e.primitive, z)) * (1 if positive else -1))
                < 2e-12
            )
            assert float(e.light(z, t)) > 0
            print(
                "pose / A,B points / actual lamp / A,B,C changes",
                positive,
                float(z),
                float(zB),
                float(e.light(z, t)),
                [float(e.change(i, (z, zB, z)[i], t, positive)) for i in range(3)],
            )
    # This signed contrast is detectable on a real clipped patch of B.
    # Its transverse integration leaves a rational function of b; a finite
    # ordinary rational antiderivative suffices throughout an interior clip.
    lo, hi = Q(23, 20), Q(59, 50)
    b0, b1 = HALF * hi / (hi - e.edge), HALF * lo / (lo - e.edge)
    bot, top = Q(21, 20), Q(23, 20)
    bb = sp.cancel(e.primitive.subs(x, e.edge * x / (x - HALF)))
    pol = sp.cancel(
        e.coefficient * e.gains[1] * ((top - bot) + x * (top**2 - bot**2) / 16) * bb
    )
    anti = sp.integrate(pol, x, risch=True)
    assert not anti.has(sp.Integral) and sp.cancel(anti.diff(x) - pol) == 0
    region = (anti.subs(x, b1) - anti.subs(x, b0)).evalf(24)
    ref = quad(sp.lambdify(x, pol, "math"), float(b0), float(b1))[0]
    assert 0 < abs(region) and abs(float(region) - ref) < 2e-17
    print("partial B area (opposite signs)", region, ref)
    funcs = [
        sp.lambdify(x, s, "math", cse=True) for s in (e.emitter, e.layer, e.primitive)
    ]
    times = []
    for _ in range(101):
        start = perf_counter_ns()
        [f(1.17) for f in funcs]
        times.append((perf_counter_ns() - start) / 1000)
    tracemalloc.start()
    [f(1.17) for f in funcs]
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("three scalar reads us / peak traced bytes", median(times), peak)


if __name__ == "__main__":
    verify()
