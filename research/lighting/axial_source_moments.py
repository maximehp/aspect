"""Prepared first five axial primitives of the exact polynomial or clipped physical lamp."""

from dataclasses import dataclass
from itertools import pairwise

import mpmath as mp
import sympy as sp

from .disk_return_moments import val
from .region_optics import _clip
from .surface_geometry import x, y


@dataclass(frozen=True)
class AxialMoments:
    left: object
    width: object
    segments: tuple
    total: tuple

    @classmethod
    def compile(cls, old, kind, shadow=(), indicator=None):
        (lo, hi), (bot, top) = old.U
        wid = hi - lo
        # t,s are unit chart coordinates. Each active piece has one endpoint primitive.
        pieces = []
        if indicator is not None or kind != "lamp":
            (a, b), (c, d) = indicator if indicator is not None else old.U
            a, b, c, d = (sp.Rational(v) for v in (a, b, c, d))
            sl, sr = (c - bot) / wid, (d - bot) / wid
            T = sp.Symbol("t")
            avg = sr + sr**2 / 2 - sl - sl**2 / 2
            if indicator is None and kind in ("ramp", "ramp_swap"):
                ax, ay = (8, 16) if kind == "ramp" else (16, 8)
                avg = (
                    avg * (1 + (lo + wid * T) / ax + bot / ay)
                    + wid * (sr**2 / 2 + sr**3 / 3 - sl**2 / 2 - sl**3 / 3) / ay
                )
            coeffs = tuple(val(sp.Poly(avg, T).nth(i)) for i in (0, 1))

            def primitive(xpos):
                t = (xpos - val(lo)) / val(wid)
                return tuple(
                    sum(
                        k * t ** (n + i + 1) / (n + i + 1) for i, k in enumerate(coeffs)
                    )
                    for n in range(5)
                )

            pieces.append((a, b, 1, primitive))
        else:
            poly = _clip(((lo, bot), (hi, bot), (hi, top), (lo, top)), old.line)
            footprints = [(poly, 1)]
            if shadow:
                cut = poly
                for line in (
                    x - shadow[0][0],
                    shadow[0][1] - x,
                    y - shadow[1][0],
                    shadow[1][1] - y,
                ):
                    cut = _clip(cut, line)
                if cut:
                    footprints.append((cut, -1))
            for pg, sign in footprints:
                for (a, c), (b, d) in zip(pg, pg[1:] + pg[:1]):
                    if a == b:
                        continue
                    m = (d - c) / (b - a)
                    n = c - old.light[1] - m * (a - old.light[0])
                    pieces.append(
                        (
                            min(a, b),
                            max(a, b),
                            sign * (1 if b < a else -1),
                            lamp_edge(old, m, n),
                        )
                    )
        cuts = sorted({lo, hi, *(v for a, b, _, _ in pieces for v in (a, b))})
        running = (mp.mpf(0),) * 5
        segments = []
        for a, b in pairwise(cuts):
            left, right = val(a), val(b)
            active = [(s, f) for low, high, s, f in pieces if low <= a < b <= high]

            def raw(w, active=active):
                all_terms = [(s, f(w)) for s, f in active]
                return tuple(sum(s * row[k] for s, row in all_terms) for k in range(5))

            initial = raw(left)
            base = tuple(v - t for v, t in zip(running, initial))
            segments.append((right, base, raw))
            running = tuple(v + t for v, t in zip(base, raw(right)))
        return cls(val(lo), val(wid), tuple(segments), running)

    def at(self, t):
        if t <= 0:
            return (0,) * 5
        if t >= 1:
            return self.total
        point = self.left + self.width * t
        for end, base, raw in self.segments:
            if point <= end:
                return tuple(v + a for v, a in zip(base, raw(point)))
        return self.total

    def field(self, t):
        a, b, *_ = self.at(t)
        return b - t * a + t * (self.total[0] - self.total[1])

    def field_primitive(self, t):
        a, b, c, *_ = self.at(t)
        return (t * t * (self.total[0] - self.total[1] - a) + 2 * t * b - c) / 2


def lamp_edge(old, slope, offset):
    m, n = val(slope), val(offset)
    lx, ly = map(val, old.light)
    h = val(old.H)
    width = 2 * val(old.radius)
    left = val(old.U[0][0]) - lx
    ay = 1 + (ly - val(old.U[1][0])) / width
    by = 1 / width
    mag = 1 + m * m
    center = -m * n / mag
    D = (h * h + n * n / mag) / mag
    c = (center - left) / width
    a, b = 1 / (2 * width), -D / (2 * width)
    pole = mp.j * h
    tp = (pole - left) / width
    residual = (m * pole + n) / (2 * pole)
    diff = pole - center
    root = mp.sqrt(diff * diff + D)
    high, low = diff + root, diff - root
    scale = old.rw * old.power * h / (mp.sqrt(mag) * width**2)
    laurent = [{0: mp.mpf(1)}]
    for _ in range(4):
        nxt = {}
        for i, co in laurent[-1].items():
            for k, factor in ((-1, b), (0, c), (1, a)):
                nxt[i + k] = nxt.get(i + k, 0) + co * factor
        laurent.append(nxt)

    def primitive(point):
        xx = point - lx - center
        u = xx + mp.sqrt(xx * xx + D)
        l = mp.log(u)
        polys = [
            sum(co * (u**i / i if i else l) for i, co in row.items()) for row in laurent
        ]
        J = (mp.log(u - high) - mp.log(u - low)) / root if root else -2 / (u - high)
        return tuple(
            scale
            * (
                2
                * ay
                * (
                    residual
                    * (
                        sum(polys[k - 1 - i] * tp**i for i in range(k)) / width
                        + tp**k * J
                    )
                ).real
                - by * polys[k]
            )
            for k in range(5)
        )

    return primitive
