"""Endpoint program for moving rectangular reads of the native lamp on a certified patch."""

from dataclasses import dataclass
from itertools import pairwise

import mpmath as mp
import sympy as sp

from .disk_return_moments import val
from .oblique_wall_read import clip_box
from .region_optics import _clip
from .surface_geometry import x, y


def rectangle(box):
    (a, b), (c, d) = box
    return ((a, c), (b, c), (b, d), (a, d))


def local_moments(poly, box, light, height):
    """Normalized 1,t,s,ts moments of H/r^3 via one elementary primitive per edge."""
    (x0, x1), (y0, y1) = box
    wx, wy = val(x1 - x0), val(y1 - y0)
    ox, oy = val(x0 - light[0]), val(y0 - light[1])
    H = val(height)
    rays = [(val(a - light[0]), val(b - light[1]), H) for a, b in poly]

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    lens = [mp.sqrt(dot(u, u)) for u in rays]
    omega = mx = my = mxy = 0
    for i in range(1, len(rays) - 1):
        # The determinant equals H times the signed projected triangle area.
        a, b, c = poly[0], poly[i], poly[i + 1]
        det = H * val((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
        l, m, n = lens[0], lens[i], lens[i + 1]
        u, v, w = rays[0], rays[i], rays[i + 1]
        omega += 2 * mp.atan2(
            det, l * m * n + n * dot(u, v) + l * dot(v, w) + m * dot(w, u)
        )
    for i, (p, q) in enumerate(zip(poly, poly[1:] + poly[:1])):
        dx, dy = (b - a for a, b in zip(p, q))
        if not (dx or dy):
            continue
        length = mp.sqrt(val(dx * dx + dy * dy))
        ex, ey = val(dx) / length, val(dy) / length
        X, Y, _ = rays[i]
        d = ey * X - ex * Y
        t = ex * X + ey * Y
        B = mp.hypot(H, d)
        J = mp.asinh((t + length) / B) - mp.asinh(t / B)
        mx -= H * ey * J
        my += H * ex * J
        mxy -= H * ey * (ey * (lens[(i + 1) % len(poly)] - lens[i]) - ex * d * J)
    scale = wx * wy
    return (
        omega / scale,
        (mx - ox * omega) / (scale * wx),
        (my - oy * omega) / (scale * wy),
        (mxy - ox * my - oy * mx + ox * oy * omega) / scale**2,
    )


@dataclass(frozen=True)
class LampRectangle:
    box: tuple
    light: tuple
    height: object
    power: object
    edges: tuple

    @classmethod
    def compile(cls, old, box, shadow=()):
        visible = _clip(rectangle(box), old.line)
        pieces = [(visible, 1)]
        if shadow:
            pieces.append((clip_box(visible, shadow), -1))
        edges = []
        for poly, sign in pieces:
            for (a, c), (b, d) in zip(poly, poly[1:] + poly[:1]):
                if a == b:
                    continue
                m = (d - c) / (b - a)
                edges.append(
                    (min(a, b), max(a, b), m, c - m * a, sign * (1 if b < a else -1))
                )
        return cls(box, old.light, old.H, old.rw * old.power, tuple(edges))

    def read(self, region):
        (l, r), (b, t) = region
        result = [0] * 4
        if l >= r or b >= t:
            return result
        for a, z, m, n, sign in self.edges:
            low, high = max(a, l), min(z, r)
            if low >= high:
                continue
            cuts = [low, high]
            if m:
                cuts.extend(v for v in ((b - n) / m, (t - n) / m) if low < v < high)
            for left, right in pairwise(sorted(cuts)):
                y0, y1 = (min(t, max(b, m * v + n)) for v in (left, right))
                if y0 == y1 == b:
                    continue
                poly = ((left, b), (right, b), (right, y1), (left, y0))
                for j, v in enumerate(
                    local_moments(poly, self.box, self.light, self.height)
                ):
                    result[j] += sign * v
        return tuple(v * self.power for v in result)


def verify():
    from .paired_wall_orbits import Orbit, area
    from .studio_lamp_certificate import scene

    old = Orbit(scene())
    U = old.U
    r = sp.Rational
    shadow = (
        (U[0][0] + r(1, 250), U[0][1] - r(1, 400)),
        (U[1][0] + r(1, 300), U[1][1] - r(1, 500)),
    )
    for chart in ((U[0], U[1]), ((old.center[0], U[0][1]), U[1])):
        program = LampRectangle.compile(old, chart, shadow)
        wt = (
            (x - chart[0][0]) / (chart[0][1] - chart[0][0]),
            (y - chart[1][0]) / (chart[1][1] - chart[1][0]),
        )
        for ra, rb in ((r(0), r(1)), (r(1, 5), r(4, 7)), (r(3, 7), r(9, 10))):
            box = tuple((lo + (hi - lo) * ra, lo + (hi - lo) * rb) for lo, hi in chart)
            checks = [
                old.spatial(box, f, "lamp", shadow) / val(area(chart))
                for f in (sp.S.One, *wt, wt[0] * wt[1])
            ]
            assert max(abs(a - b) for a, b in zip(program.read(box), checks)) < mp.mpf(
                "1e-40"
            )
        print("shadowed lamp signed edges", len(program.edges))


if __name__ == "__main__":
    with mp.workdps(55):
        verify()
