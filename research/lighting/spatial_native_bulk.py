"""Positive, spatially varying responses on the two bare native bulk regions."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from itertools import product
from math import prod

import mpmath as mp
import numpy as np

from .bulk_rectangle_moments import BASIS, bulk_gram
from .conic_solid_angle import first_moments, solid_angle
from .disk_return_moments import val
from .native_bulk_bridge import Bridge
from .native_wall_outline import compact_edges
from .prepared_bilinear_crossing import CornerField
from .rectangle_lamp_program import local_moments, rectangle
from .studio_lamp_certificate import scene


def axes(box):
    return [
        ((1, 0), (-sum(row) / (row[1] - row[0]), 2 / (row[1] - row[0]))) for row in box
    ]


def shape(coords, co, pos):
    x, y = (float(a[1][0]) + float(a[1][1]) * p for a, p in zip(coords, pos))
    return float(co[0]) + float(co[1]) * x + float(co[2]) * y + float(co[3]) * x * y


def pieces(box, hole, co):
    ax, ay = axes(box)
    return [
        (region, (ax[i], ay[j]), sign * q)
        for (i, j), q in zip(BASIS, co)
        if q
        for region, sign in ((box, 1), (hole, -1))
    ]


def square_mass(box, region, co):
    coords = axes(box)
    rows = []
    for row, (l, r) in zip(coords, region):
        a, b = (row[1][0] + v * row[1][1] for v in (l, r))
        rows.append(
            [(r - l), (r - l) * (a + b) / 2, (r - l) * (a * a + a * b + b * b) / 3]
        )
    return sum(
        q * s * rows[0][a + c] * rows[1][b + d]
        for (a, b), q in zip(BASIS, co)
        for (c, d), s in zip(BASIS, co)
    )


@dataclass(frozen=True)
class Spatial:
    bridge: Bridge
    coeffs: tuple
    charts: tuple
    outgoing: tuple
    cross_mass: float

    @classmethod
    def compile(cls, base, G, wall, paper):
        g = base.g
        coeffs = (wall, paper)
        # The minimum/maximum of a bilinear radiance on its rectangle is at a corner.
        bounds = [
            (min(v), max(v))
            for co in coeffs
            for v in [
                [
                    co[0] + x * co[1] + y * co[2] + x * y * co[3]
                    for x, y in product((-1, 1), repeat=2)
                ]
            ]
        ]
        gains = (g.wall_rgb[0], g.paper_rgb[0])
        assert all(
            lo > gains[i] * bounds[1 - i][1] for i, (lo, hi) in enumerate(bounds)
        )
        cross = np.array(wall, float) @ G @ np.array(paper, float)
        D = tuple(
            float((square_mass(box, box, co) - square_mass(box, base.box, co)) / r)
            - cross
            for box, co, r in zip((g.W, g.P), coeffs, gains)
        )
        rw, rp = gains
        nB = Fr(1, 50) ** 2 * (1 + Fr(1, 900))
        extent = sum(
            max(abs(a - r), abs(b - l)) ** 2 for (a, b), (l, r) in zip(base.box, g.W)
        )
        min_k = g.gap**2 / (4 * (g.gap**2 + extent) ** 2)
        aw = min_k * min(rw, rp) / 3
        wall_area = prod(r - l for l, r in g.W) - Fr(1, 50) ** 2
        min_den = 1 - rp * nB * aw**2 * wall_area * bounds[0][1] ** 2 / rw
        assert min_den > 0
        # Use an upper bound for c that is independent of its binary64 execution.
        cap_c = g.gap**2 / (4 * (g.gap**2 + 2 * Fr(1, 50) ** 2) ** 2)
        cap_ap = aw * rp * nB * cap_c / min_den
        assert (
            max(aw * bounds[0][1] / rw, cap_ap * bounds[1][1] / rp) * Fr(9, 8) < min_k
        )
        aw = float(aw)
        ap = aw * float(rp * nB) * base.c / (1 - float(rp * nB) * aw**2 * D[0])
        return cls(
            replace(base, D=D, alpha=(aw, ap)),
            coeffs,
            (axes(g.W), axes(g.P)),
            tuple(
                CornerField.compile(pieces(box, base.box, co), g.gap)
                for box, co in zip((g.W, g.P), coeffs)
            ),
            cross,
        )

    def bulk_shape(self, pos, paper):
        return shape(self.charts[int(paper)], self.coeffs[int(paper)], pos)

    def deficit(self, pos, paper):
        i = int(paper)
        return self.bulk_shape(pos, paper) / self.bridge.gains[i] - self.outgoing[
            1 - i
        ](*pos)

    def field(self, pos, paper, response, direct=0):
        if self.bridge.factors(pos, paper) is not None:
            return self.bridge.field(pos, paper, response, direct)
        return response[0] * self.bulk_shape(pos, paper)

    def bulb(self, omega, first, local, data):
        b = self.bridge
        wall = self.coeffs[0]
        if wall[3]:
            raise ValueError(
                "The native curved lamp currently supplies affine bulk moments"
            )
        light = data["lamp"]
        mx, my = (float(v) for v in (first.real, first.imag))
        v0 = shape(self.charts[0], wall, tuple(map(float, light[:2])))
        total = (
            v0 * omega
            + float(wall[1] * self.charts[0][0][1][1]) * mx
            + float(wall[2] * self.charts[0][1][1][1]) * my
        )
        om, mt, ms, mst = local
        pos = [
            tuple(float(row[v]) for row, v in zip(b.box, ij))
            for ij in ((0, 0), (1, 0), (0, 1))
        ]
        a, ax, ay = (self.bulk_shape(p, False) for p in pos)
        weighted_local = a * om + (ax - a) * mt + (ay - a) * ms
        wm = om + (4 * mst - 2 * ms - 2 * mt + om) / 8
        sm = ms + mt - om
        positive = b.response(b.area, 0)
        odd = b.response(0, b.s_norm)
        I = b.gains[0] * float(data["rgb"][0])
        return np.array(
            [
                I * (positive[0] * (total - weighted_local) + om + positive[1] * wm),
                I * (1 + odd[3]) * sm,
            ]
        ), total


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx
    from scipy.integrate import dblquad

    data = scene()
    b = Bridge.compile(data)
    g = b.g
    start = perf_counter_ns()
    G = bulk_gram(g.W, g.P, b.box, g.gap)
    cold = (perf_counter_ns() - start) / 1e6
    rev = bulk_gram(g.P, g.W, b.box, g.gap)
    assert np.max(abs(G - rev.T)) < 2e-13
    times = []
    for _ in range(15):
        t = perf_counter_ns()
        bulk_gram(g.W, g.P, b.box, g.gap)
        times.append((perf_counter_ns() - t) / 1e6)
    tracemalloc.start()
    bulk_gram(g.W, g.P, b.box, g.gap)
    _, pk = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "16 geometric Grams cold / warm ms / warm traced bytes", cold, median(times), pk
    )
    lamp = data["lamp"]
    H = lamp[2] - next(
        v["center"][2] for v in data["sheets"] if v["id"] == "north-wall"
    )
    with mp.workdps(65), ctx.workprec(235):
        edges = compact_edges()
        omega = float(solid_angle(edges, lamp[:2], H))
        t = perf_counter_ns()
        moment = first_moments(edges, lamp[:2], H)
        print(
            "two entire curved-aperture first moments / ms",
            moment,
            (perf_counter_ns() - t) / 1e6,
        )

        def audit(t, n, d):
            a, da = mp.polyval(n[::-1], t, derivative=True)
            w, dw = mp.polyval(d[::-1], t, derivative=True)
            return (da * w - a * dw) / (
                w * w * mp.hypot(val(H), abs(a / w - mp.mpc(*map(val, lamp[:2]))))
            )

        ref = (
            1j
            * val(H)
            * sum(mp.quad(lambda t, n=n, d=d: audit(t, n, d), [0, 1]) for n, d in edges)
        )
        assert abs(ref - moment) < mp.mpf("1e-53")
        print("independent first-moment difference", mp.nstr(abs(ref - moment), 7))
        local = tuple(
            float(v) * b.area
            for v in local_moments(rectangle(b.box), b.box, lamp[:2], H)
        )
    wall = (1, Fr(17, 1000), Fr(-12, 1000), 0)
    for paper in ((1, 0, 0, 0), (1, Fr(-14, 1000), 0, Fr(23, 1000))):
        t = perf_counter_ns()
        s = Spatial.compile(b, G, wall, paper)
        prep = (perf_counter_ns() - t) / 1e6
        new = s.bridge

        # Independently integrate the complete 2D field arriving from W0 on P0.
        def incident(y, x, s=s):
            return s.outgoing[0](x, y) * s.bulk_shape((x, y), True)

        checked = sum(
            w
            * dblquad(
                incident,
                *map(float, reg[0]),
                *map(float, reg[1]),
                epsabs=3e-11,
                epsrel=3e-11,
            )[0]
            for reg, w in ((g.P, 1), (b.box, -1))
        )
        assert abs(checked - s.cross_mass) < 3e-11
        out = new.response(b.area, 0.6 * b.s_norm)
        for i, points in enumerate(
            (((-1.0, 1.5), (1.0, 2.6)), ((-0.4, 2.2), (0.41, 2.56)))
        ):
            for p in points:
                missing = s.deficit(p, i)
                other = out[0] * s.outgoing[1 - i](*p)
                coupling = new.alpha[i] * (out[0] / new.alpha[i]) * missing
                assert np.isclose(
                    new.gains[i] * (other + coupling),
                    s.field(p, i, out),
                    rtol=4e-16,
                    atol=0,
                )
        assert s.field((1.0, 2.6), False, out) != s.field((-1.0, 1.5), False, out)
        if paper[3]:
            assert s.field((0.41, 2.56), True, out) != s.field((-0.4, 2.2), True, out)
        reads, flux = s.bulb(omega, moment, local, data)
        print(
            "paper profile / cross mass / compilation ms / full lamp shape flux / port reads / three patch-source radiances",
            paper,
            checked,
            prep,
            flux,
            reads,
            s.field((1.0, 2.6), False, out),
            s.field((-0.4, 2.2), True, out),
            s.field((0.41, 2.56), True, out),
        )


if __name__ == "__main__":
    verify()
