"""Elementary polynomial lamp-distance moments over an oriented convex polygon."""

from functools import cache
from math import comb

import mpmath as mp
import sympy as sp

from .disk_return_moments import val
from .surface_geometry import x, y


def lamp_polygon(poly, weight, light, height, power=1):
    """Evaluate the boundary recurrence for a polynomial times D^(power/2)."""
    if power not in (-3, -1, 1):
        raise ValueError("Unsupported lamp-distance power")
    H = val(height)
    sx, sy = sp.symbols("X Y", real=True)
    terms = sp.Poly(
        weight.xreplace({x: sx + light[0], y: sy + light[1]}), sx, sy
    ).terms()
    edges = []
    for first, last in zip(poly, poly[1:] + poly[:1]):
        px, py = (a - b for a, b in zip(first, light))
        dx, dy = (b - a for a, b in zip(first, last))
        length = mp.hypot(val(dx), val(dy))
        if not length:
            continue
        ex, ey = val(dx) / length, val(dy) / length
        # Compute these dot products before conversion, including radial edges at d=0.
        d = val(px * dy - py * dx) / length
        t = val(px * dx + py * dy) / length
        edges.append((ex, ey, d, t, t + length))

    @cache
    def line(e, power, k):
        _, _, d, t, u = edges[e]
        B2 = H**2 + d**2
        if power == 1:
            return B2 * line(e, -1, k) + line(e, -1, k + 2)
        root0, root1 = mp.sqrt(B2 + t * t), mp.sqrt(B2 + u * u)
        if k == 0:
            return mp.asinh(u / mp.sqrt(B2)) - mp.asinh(t / mp.sqrt(B2))
        if k == 1:
            return root1 - root0
        return (
            u ** (k - 1) * root1
            - t ** (k - 1) * root0
            - (k - 1) * B2 * line(e, -1, k - 2)
        ) / k

    @cache
    def flux(power, i, j, which):
        result = 0
        for e, (ex, ey, d, t, u) in enumerate(edges):
            factor = (d, ey, -ex)[which]
            if not factor:
                continue
            for a in range(i + 1):
                for b in range(j + 1):
                    result += (
                        factor
                        * comb(i, a)
                        * comb(j, b)
                        * (d * ey) ** (i - a)
                        * ex**a
                        * (-d * ex) ** (j - b)
                        * ey**b
                        * line(e, power, a + b)
                    )
        return result

    @cache
    def area(power, i, j):
        if power in (-1, 1):
            return (flux(power, i, j, 0) + power * H**2 * area(power - 2, i, j)) / (
                i + j + 2 + power
            )
        if i:
            return ((i - 1) * area(-1, i - 2, j) if i > 1 else 0) - flux(
                -1, i - 1, j, 1
            )
        if j:
            return ((j - 1) * area(-1, i, j - 2) if j > 1 else 0) - flux(
                -1, i, j - 1, 2
            )
        # Green flux for H/D^(3/2) on each straight side. A radial side contributes zero.
        total = 0
        for ex, ey, d, t, u in edges:
            if d:

                def endpoint(v, d=d):
                    return mp.atan(v / abs(d)) - mp.atan(
                        H * v / (abs(d) * mp.sqrt(H * H + d * d + v * v))
                    )

                total += mp.sign(d) * (endpoint(u) - endpoint(t))
        return total / H

    return sum(val(co) * area(power, i, j) for (i, j), co in terms)
