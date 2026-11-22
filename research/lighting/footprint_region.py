"""Exact whole-region integral of a bilinear tent crossing a clear finite gap."""

from itertools import product, pairwise

import sympy as sp

from .gap_moments import GapMoments
from .patterned_artwork import center, h, radii
from .shuttered_artwork import W

t = sp.Symbol("t", real=True)


def tent_correlation(o, a, interval):
    """Polynomials of displacement for a complete tent against a uniform interval."""
    lo, hi = interval
    knots = (o - a, o, o + a)
    cuts = sorted({s - r for s, r in product(knots, interval)})

    def cumulative(z, probe):
        if probe <= o - a:
            return 0
        if probe < o:
            return (z - o + a) ** 2 / (2 * a)
        if probe < o + a:
            return a - (o + a - z) ** 2 / (2 * a)
        return a

    pieces = []
    for l, r in pairwise(cuts):
        mid = (l + r) / 2
        p = cumulative(t + hi, mid + hi) - cumulative(t + lo, mid + lo)
        pieces.append((l, r, sp.Poly(p, t)))
    return pieces


def tent_region(bounds, gap=h, tent_center=center, tent_radii=radii):
    tables = [tent_correlation(o, a, interval) for o, a, interval in zip(tent_center, tent_radii, bounds)]

    # Merge signed polynomial coefficients at each endpoint before calling any
    # transcendental primitive. This also cancels artificial interior edges.
    def differences(table):
        weights = {}
        for lo, hi, p in table:
            for (i,), coef in p.terms():
                for z, sign in ((lo, -1), (hi, 1)):
                    weights[i, z] = weights.get((i, z), 0) + sign * coef
        return [(i, z, w) for (i, z), w in weights.items() if w != 0]

    xm, ym = map(differences, tables)
    moments = GapMoments(gap)
    return sum(a * b * moments.kernel(i, j, u, v) for i, u, a in xm for j, v, b in ym)


if __name__ == "__main__":
    from time import perf_counter

    for bounds in (
        W,
        (
            (-sp.Rational(61, 100), -sp.Rational(53, 100)),
            (sp.Rational(204, 100), sp.Rational(212, 100)),
        ),
    ):
        a = perf_counter()
        expr = tent_region(bounds)
        b = perf_counter()
        print(
            "Tent crossing, receiver region",
            bounds,
            "ops",
            sp.count_ops(expr),
            "build ms",
            round(1000 * (b - a), 2),
            flush=True,
        )
        print(
            "region integral",
            expr.evalf(22),
            "read ms",
            round(1000 * (perf_counter() - b), 2),
            flush=True,
        )
