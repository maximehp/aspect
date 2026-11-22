"""Exact pose cells and whole-plane polynomial action for a translating opaque sheet."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from statistics import median
from time import perf_counter_ns

import sympy as sp

from .three_plane_feedback import Q, scene, shutter, vertices, x, y


@dataclass(frozen=True)
class SweepCell:
    low: Fraction
    high: Fraction
    width: Fraction

    def state(self, d):
        if d + self.width <= self.low or d >= self.high:
            return "clear in area"
        if d <= self.low and d + self.width >= self.high:
            return "blocked"
        return "partial"


def compile_sweep(faces, open_sheet, closed):
    pa, pb = vertices(open_sheet), vertices(closed)
    shift = pb[0] - pa[0]
    assert all(b - a == shift for a, b in zip(pa, pb))
    assert shift.cross(open_sheet.axis_x) == sp.zeros(3, 1)
    width = open_sheet.x_bounds[1] - open_sheet.x_bounds[0]
    pairs = {}
    for i, j in combinations(range(len(faces)), 2):
        aa, bb = vertices(faces[i].geometry), vertices(faces[j].geometry)

        def heights(points):
            return [open_sheet.normal.dot(p - open_sheet.origin) for p in points]

        h, k = heights(aa), heights(bb)
        if min(h + k) > 0 or max(h + k) < 0:
            pairs[i, j] = None
            continue
        assert max(h) < 0 < min(k) or max(k) < 0 < min(h)
        projected = [
            open_sheet.coordinates((q * a - p * b) / (q - p))
            for (a, p), (b, q) in product(zip(aa, h), zip(bb, k))
        ]
        horizontal, vertical = zip(*projected)
        yl, yh = open_sheet.y_bounds
        if max(vertical) < yl or min(vertical) > yh:
            pairs[i, j] = None
            continue
        assert yl <= min(vertical) and max(vertical) <= yh
        pairs[i, j] = SweepCell(*map(Fraction, (min(horizontal), max(horizontal), width)))
    return pairs


def primitive(source_field, transverse, along):
    lo, hi = 1, Q(5, 4)
    weighted = sp.Poly((1 + x * y / 8) * source_field, transverse).integrate().as_expr()
    slope = sp.Poly(weighted.subs(transverse, hi) - weighted.subs(transverse, lo), along)
    anti = slope.integrate().as_expr()
    return anti - anti.subs(along, lo)


def masked_crossings(d, fa, fb):
    lo, hi = sp.S.One, Q(5, 4)
    ell = Q(1, 2)
    width = shutter(False).x_bounds[1] - shutter(False).x_bounds[0]
    HA, HB = primitive(fa, y, x), primitive(fb, x, y)

    def bcut(threshold):
        return sp.Piecewise(
            (lo, threshold <= x * (1 - ell / lo)),
            (hi, threshold >= x * (1 - ell / hi)),
            (ell * x / (x - threshold), True),
        )

    def acut(threshold):
        # On B the global horizontal abscissa is the second chart coordinate.
        return sp.Min(hi, sp.Max(lo, threshold / (1 - ell / y)))

    def incident(anti, s, cut):
        return (
            (1 + x * y / 8)
            / 256
            * (anti.subs(s, hi) - anti.subs(s, cut(d + width)) + anti.subs(s, cut(d)))
        )

    return incident(HB, y, bcut), incident(HA, x, acut)


def check():
    faces, _ = scene()
    cells = compile_sweep(faces, shutter(False), shutter(True))
    assert cells[0, 2] is None and cells[1, 2] is None
    edge = cells[0, 1]
    assert edge == SweepCell(Fraction(1, 2), Fraction(3, 4), Fraction(1, 2))
    for d, expected in [
        (3, "clear in area"),
        (Q(3, 4), "clear in area"),
        (Q(5, 8), "partial"),
        (Q(1, 2), "blocked"),
        (Q(1, 3), "blocked"),
        (Q(1, 4), "blocked"),
        (Q(1, 8), "partial"),
        (0, "clear in area"),
    ]:
        assert edge.state(Fraction(d)) == expected
    fa = faces[0].emission
    fb = 1 + x + 2 * y + x * y
    H = primitive(fb, x, y)
    d = Q(5, 8)
    incoming, _ = masked_crossings(d, fa, fb)
    # Continuum check for the nontrivial rational branch: at a=6/5 the
    # upper B abscissa is set by the shutter. Differentiate in d to recover
    # exactly the moving source endpoint and its geometric speed.
    a = Q(6, 5)
    front = Q(1, 2) * a / (a - d)
    assert 1 < front < Q(5, 4)
    assert sp.cancel(incoming.subs(x, a) - (1 + a * y / 8) * H.subs(y, front) / 256) == 0
    r = sp.Symbol("edge", real=True)
    front = Q(1, 2) * a / (a - r)
    assert sp.cancel(H.subs(y, front).diff(r) - H.diff(y).subs(y, front) * front.diff(r)) == 0
    # The two-flight marginal has a logarithm on an open pose cell.
    b = sp.Symbol("b")
    ha = primitive(fa, y, x)
    raw = ha.subs(x, d * b / (b - Q(1, 2)))
    wb2 = sp.Poly((1 + x * b / 8) ** 2, x).integrate().as_expr()
    wb2 = wb2.subs(x, Q(5, 4)) - wb2.subs(x, 1)
    residue = sp.residue(raw * wb2, b, Q(1, 2))
    assert residue > 0
    times = []
    for _ in range(301):
        pose = Fraction(5, 8)
        start = perf_counter_ns()
        edge.state(pose)
        times.append(perf_counter_ns() - start)
    return cells, residue, median(times) / 1e6


if __name__ == "__main__":
    print(check())
