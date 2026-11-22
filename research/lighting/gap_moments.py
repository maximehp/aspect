"""Exact signed rectangular moments of the bare positive-gap kernel."""

from functools import cache

import sympy as sp


class Ti2(sp.Function):
    """Real inverse tangent integral, represented by the ordinary dilogarithm."""

    is_real = True

    def fdiff(self, argindex=1):
        (z,) = self.args
        return sp.atan(z) / z

    def _eval_evalf(self, prec):
        import mpmath as mp

        (z,) = self.args
        with mp.workprec(prec + 16):
            value = mp.im(mp.polylog(2, mp.j * z._to_mpmath(prec + 16)))
            return sp.Float._new(value._mpf_, prec)


class GapMoments:
    def __init__(self, gap):
        self.h = gap
        self.edge = cache(self._edge)
        self.single = cache(self._single)
        self.kernel = cache(self._kernel)

    def _edge(self, n, u, a):
        # Integral from zero to u of t^n/(a^2+t^2).
        if n == 0:
            return sp.atan(u / a) / a
        if n == 1:
            return sp.log(1 + (u / a) ** 2) / 2
        return u ** (n - 1) / (n - 1) - a * a * self.edge(n - 2, u, a)

    def weighted_edges(self, i, j, u, v):
        h = self.h
        return u ** (i + 1) * self.edge(j, v, sp.sqrt(h * h + u * u)) + v ** (j + 1) * self.edge(
            i, u, sp.sqrt(h * h + v * v)
        )

    def difference_edge(self, i, j, u, v):
        out = u ** (i - 1) * self.edge(j, v, sp.sqrt(self.h**2 + u * u))
        if i == 1:
            out -= self.edge(j, v, self.h)
        return out

    def _single(self, i, j, u, v):
        if u == 0 or v == 0:
            return sp.S.Zero
        h = self.h
        if i + j == 0:
            # With u=h*sinh(theta), q=exp(-theta). The two real arctangents
            # have a positive addition-law denominator, hence a single branch.
            ratio = v / h
            root = sp.sqrt(1 + ratio**2)
            q = h / (sp.sqrt(h * h + u * u) + u)
            return sum(Ti2(z) - Ti2(z * q) for z in (ratio + root, ratio - root))
        if i == 0:
            return self.single(j, i, v, u)
        lower = (i - 1) * self.single(i - 2, j, u, v) if i >= 2 else 0
        return (
            self.weighted_edges(i, j, u, v) + h * h * (self.difference_edge(i, j, u, v) - lower)
        ) / (i + j)

    def _kernel(self, i, j, u, v):
        # Signed rectangle corner primitive of x^i y^j h^2/(pi D^2).
        if u == 0 or v == 0:
            return sp.S.Zero
        if i + j == 0:
            return self.weighted_edges(i, j, u, v) / (2 * sp.pi)
        if i == 0:
            return self.kernel(j, i, v, u)
        lower = (i - 1) * self.single(i - 2, j, u, v) if i >= 2 else 0
        return self.h**2 * (lower - self.difference_edge(i, j, u, v)) / (2 * sp.pi)
