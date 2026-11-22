"""Polynomial times lamp distance over any finite chart-aligned rectangle."""

from functools import cache

import sympy as sp

from .paired_native_windows import H, light, solid_angle
from .surface_geometry import x, y


def distance_moment(rect, weight):
    xb, yb = tuple(tuple(w - l for w in ends) for l, ends in zip(light, rect))
    D0, D1 = sp.symbols("X Y", real=True)
    polynomial = sp.Poly(sp.sympify(weight).subs({x: D0 + light[0], y: D1 + light[1]}), D0, D1)

    @cache
    def edge(power, degree, e, t):
        B2 = H**2 + e**2
        if power == 1:
            return B2 * edge(-1, degree, e, t) + edge(-1, degree + 2, e, t)
        root = sp.sqrt(B2 + t * t)
        if degree == 0:
            return sp.asinh(t / sp.sqrt(B2))
        if degree == 1:
            return root
        return (t ** (degree - 1) * root - (degree - 1) * B2 * edge(-1, degree - 2, e, t)) / degree

    @cache
    def flux(power, i, j, axis, boundary_type):
        fixed, interval = (xb, yb) if axis == 0 else (yb, xb)
        a, b = (i, j) if axis == 0 else (j, i)
        return sum(
            normal
            * e ** (a + boundary_type)
            * (edge(power, b, e, interval[1]) - edge(power, b, e, interval[0]))
            for normal, e in zip((-1, 1), fixed)
        )

    @cache
    def moment(power, i, j):
        if power in (1, -1):
            boundary = sum(flux(power, i, j, axis, 1) for axis in (0, 1))
            return (boundary + power * H**2 * moment(power - 2, i, j)) / (i + j + 2 + power)
        if i == j == 0:
            return solid_angle(rect) / H
        if i:
            lower = (i - 1) * moment(-1, i - 2, j) if i >= 2 else 0
            return lower - flux(-1, i - 1, j, 0, 0)
        lower = (j - 1) * moment(-1, i, j - 2) if j >= 2 else 0
        return lower - flux(-1, i, j - 1, 1, 0)

    return sum(co * moment(1, i, j) for (i, j), co in polynomial.terms())
