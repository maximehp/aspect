"""Absolute lamp and all-order reflected readouts in the connected native blade trial."""

from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

from .disk_return_moments import val
from .native_complementary_light import Fixture
from .studio_lamp_certificate import scene
from .surface_geometry import x


def coeffs(poly):
    return [val(Fr(c)) for c in sp.Poly(poly, x).all_coeffs()]


def radial_moments(p, xi, s, C, t0, t1):
    k = (xi + s * p) / C
    r = mp.sqrt(1 + k * k)
    plus, minus = k + r, k - r

    def logarithm(t):
        return mp.log((t1 - t) / (t0 - t))

    first = (logarithm(plus) - logarithm(minus)) / (C * r)

    def dz(t):
        return 1 / (t0 - t) - 1 / (t1 - t)

    derivative = s * ((1 + k / r) * dz(plus) - (1 - k / r) * dz(minus)) / (
        C * C * r
    ) - first * s * k / (C * r * r)
    return first, derivative


def reduce_moment(law, geometry, support, poles):
    xi, d0, s, H = geometry
    D = H**2 + (xi + s * x) ** 2
    total = mp.mpf(0)
    for z, sign in ((d0, -1), (d0 + s, 1)):
        weight = z * (1 - x * d0 / (8 * s)) / D - x / (8 * s)
        P, Q = sp.cancel(law * weight).as_numer_denom()
        polynomial, remainder = sp.div(sp.Poly(P, x), sp.Poly(Q, x))
        X, Y, sf, Hf = map(val, (xi, z, s, H))
        C = mp.hypot(Hf, Y)

        def tau(a, C=C, X=X, sf=sf):
            u = X + sf * val(a)
            return (u + mp.hypot(C, u)) / C

        t0, t1 = map(tau, support)
        # Polynomial moments need no root extraction: a is Laurent-linear in tau.
        term = mp.mpf(0)
        for (m,), c in polynomial.terms():
            from math import comb

            for i in range(m + 1):
                k = (
                    val(Fr(c))
                    * comb(m, i)
                    * (-X) ** (m - i)
                    * (C / 2) ** i
                    / sf ** (m + 1)
                )
                for j in range(i + 1):
                    exp = i - 2 * j
                    prim = (t1**exp - t0**exp) / exp if exp else mp.log(t1 / t0)
                    term += k * comb(i, j) * (-1) ** j * prim
        upper = [*poles, (mp.mpc(-X, Hf) / sf, 1)]
        roots = [(z, n) for root, n in upper for z in (root, root.conjugate())]
        assert sum(n for _, n in roots) == sp.degree(Q, x)
        rem = coeffs(remainder.as_expr() / sp.LC(sp.Poly(Q, x)))
        for p, n in upper:
            others = [(q, d) for q, d in roots if q != p]
            B = mp.fprod((p - q) ** d for q, d in others)
            Pp, dP = mp.polyval(rem, p, derivative=True)
            leading = Pp / B
            f, g = radial_moments(p, X, sf, C, t0, t1)
            value = leading * f
            if n == 2:
                simple = dP / B - leading * sum(d / (p - q) for q, d in others)
                value = leading * g + simple * f
            term += 2 * value.real
        total += sign * term
    return val(s) * val(H) * total


def absolute(f, data):
    (ax, _), (ay, _) = f.active
    xi = ax - data["lamp"][0]
    d0 = ay - data["lamp"][1]
    h = data["lamp"][2] - next(
        s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
    )
    geometry = (xi, d0, f.width, h)
    l, r = map(Fr, ("0.10", "0.45"))
    t = (x - l) / (r - l)
    psi = (r - l) ** 2 * (t * (1 - t)) ** 3
    mu = 1 + x / 8 + x * x / 192
    A = sp.cancel((-psi.diff(x) / mu.subs(x, 1 - x)).diff(x) / mu)
    upper = [(mp.mpc(-12, mp.sqrt(48)), 1), (mp.mpc(13, mp.sqrt(48)), 2)]
    factor = mp.mpf(".02") * val(data["rgb"][0])
    value = factor * reduce_moment(A, geometry, (l, r), upper)
    # The optical factors below use the exact authored rational gap and materials.
    gap = f.g.gap
    k = gap**2 / (4 * Fr(9, 8) ** 2 * (gap**2 + 2 * f.width**2) ** 2)
    gain = f.g.wall_rgb[0] * f.g.paper_rgb[0] * (k * f.width**2) ** 2
    indirect = factor * val(gain) * reduce_moment(psi, geometry, (l, r), [])
    return value, indirect


def verify():
    import tracemalloc
    from time import perf_counter_ns

    from scipy.integrate import dblquad

    data = scene()
    f = Fixture.compile(data)
    with mp.workdps(56):
        start = perf_counter_ns()
        value, indirect = absolute(f, data)
        elapsed = (perf_counter_ns() - start) / 1e6
        assert 0 < indirect
        # Independent finite-area checks of the physical lamp and detector.
        ref = []
        for only_return in (False, True):

            def density(t, a, only_return=only_return):
                p = f.point(a, t)
                D = f.height**2 + sum((v - l) ** 2 for v, l in zip(p, f.source))
                psi, _, A = f.profiles(a)
                profile = f.gain[0] * f.gain[1] * psi if only_return else A
                return (
                    float(f.width**2)
                    * f.amplitude
                    * profile
                    * (1 + a * t / 8)
                    * f.intensity
                    * f.height
                    / D**1.5
                )

            ref.append(dblquad(density, *f.support, 0, 1, epsabs=1e-19)[0])
        assert all(
            abs(float(v) - r) < abs(float(v)) * 1e-7
            for v, r in zip((value, indirect), ref)
        )
        tracemalloc.start()
        absolute(f, data)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(
            "absolute signed lamp read / strictly positive all-order indirect / direct part",
            *[mp.nstr(v, 20) for v in (value, indirect, value - indirect)],
        )
        print(
            "independent native area / scalar endpoint preparation and evaluation ms / traced bytes",
            ref,
            elapsed,
            peak,
        )


if __name__ == "__main__":
    verify()
