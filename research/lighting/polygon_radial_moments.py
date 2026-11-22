"""Straight-boundary moments for rational area weights and conic moments of one gap kernel."""

from functools import cache
from math import atan, comb, fsum, hypot, log

import mpmath as mp

from .disk_return_moments import val
from .planar_gap_exchange import difference, log_angle


def polygon_moments(edges, origin, h):
    """Return a finite recurrence for integral X^i Y^j/(h²+X²+Y²)^n, i+j<n."""
    rows = []
    for p, q in edges:
        step = complex(*difference(q, p))
        e = step / abs(step)
        local = complex(*difference(p, origin)) * e.conjugate()
        rows.append((e, -local.imag, local.real, local.real + abs(step)))

    @cache
    def line(index, n, k):
        _, d, l, r = rows[index]
        A = h * h + d * d
        if k >= 2:
            return line(index, n - 1, k - 2) - A * line(index, n, k - 2)
        if n == 0:
            return (r ** (k + 1) - l ** (k + 1)) / (k + 1)
        if k == 1:
            if n == 1:
                return log((r * r + A) / (l * l + A)) / 2
            return ((r * r + A) ** (1 - n) - (l * l + A) ** (1 - n)) / (2 * (1 - n))
        if n == 1:
            a = hypot(h, d)
            return (atan(r / a) - atan(l / a)) / a
        return (
            r / (r * r + A) ** (n - 1)
            - l / (l * l + A) ** (n - 1)
            + (2 * n - 3) * line(index, n - 1, 0)
        ) / (2 * (n - 1) * A)

    @cache
    def flux(i, j, n, axis):
        terms = []
        for k, (e, d, _, _) in enumerate(rows):
            nx, ny = e.imag, -e.real
            factor = (d, nx, ny)[axis]
            # X+iY = (t-i d)e on this edge.
            terms.append(
                factor
                * fsum(
                    comb(i, a)
                    * comb(j, b)
                    * (nx * d) ** (i - a)
                    * (ny * d) ** (j - b)
                    * e.real**a
                    * e.imag**b
                    * line(k, n, a + b)
                    for a in range(i + 1)
                    for b in range(j + 1)
                )
            )
        return fsum(terms)

    @cache
    def moment(i, j, n):
        if n < 1 or i + j >= n:
            raise ValueError(
                "This rational moment chart requires degree below denominator power"
            )
        if n == 1:
            return fsum(
                d * (log_angle(r, abs(d), h) - log_angle(l, abs(d), h)) / 2
                for _, d, l, r in rows
                if d
            )
        if i or j:
            a, b, axis = (i - 1, j, 1) if i else (0, j - 1, 2)
            power = a if i else b
            lower = (
                (power * moment(a - 1 if i else 0, b if i else b - 1, n - 1))
                if power
                else 0.0
            )
            return (lower - flux(a, b, n - 1, axis)) / (2 * (n - 1))
        lower = (2 * n - 4) * moment(0, 0, n - 1) if n > 2 else 0.0
        return (flux(0, 0, n - 1, 0) + lower) / (2 * (n - 1) * h * h)

    return moment


def conic_gap_moments(edges, origin, gap):
    """Return the three plain, X and Y area moments of 1/D² about a physical pole."""
    o = mp.mpc(*map(val, origin))
    h = val(gap)
    base = 0
    vector = 0
    for num, den in edges:
        n = max(len(den), len(num))
        W = [den[k] if k < len(den) else 0 for k in range(n)]
        N = [(num[k] if k < len(num) else 0) - o * W[k] for k in range(n)]
        poly = [
            sum(
                (N[j] * N[k - j].conjugate()).real + h * h * W[j] * W[k - j]
                for j in range(max(0, k - n + 1), min(n - 1, k) + 1)
            )
            for k in range(2 * n - 1)
        ]
        inward = [0] * (2 * n - 2)
        step = [0] * (2 * n - 2)
        for k, a in enumerate(N):
            for j in range(1, n):
                inward[k + j - 1] += j * (a.conjugate() * N[j]).imag
                step[k + j - 1] += j * (N[j] * W[k] - W[j] * a)
        roots = mp.polyroots(poly[::-1], extraprec=100, maxsteps=300)
        if any(not z.imag for z in roots) or len(set(roots)) != len(roots):
            raise ValueError(
                "This gap moment expects distinct off-contour simple roots"
            )
        for z in roots:
            _, der = mp.polyval(poly[::-1], z, derivative=True)
            coeff = mp.log((1 - z) / (-z)) / der
            base += coeff * mp.polyval(inward[::-1], z)
            vector += coeff * mp.polyval(step[::-1], z)
    return base.real / (2 * h * h), -vector.imag / 2, vector.real / 2
