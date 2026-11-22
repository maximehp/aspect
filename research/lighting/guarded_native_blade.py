"""A finite opaque intragap blade at two positions with identical global reactions."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from itertools import pairwise, product

import mpmath as mp
import numpy as np

from .conic_solid_angle import first_moments, solid_angle
from .native_paper_umbra import Umbra, area, inside
from .native_wall_outline import compact_edges
from .native_wall_quadratic import Pair
from .planar_native_umbra import PlanarShadow, arrangement
from .strengthened_native_light import compile_collector
from .studio_lamp_certificate import scene


def intersect(first, other):
    return tuple((max(a, c), min(b, d)) for (a, b), (c, d) in zip(first, other))


def moments(box, chart):
    """1,w,s,w²,s²,ws of the original paper carriers, with physical area measure."""
    if any(l >= r for l, r in box):
        return (0,) * 6

    def axis(row, interval):
        a, z = (2 * (v - row[0]) / (row[1] - row[0]) - 1 for v in interval)
        size = interval[1] - interval[0]
        return (size, size * (z + a) / 2, size * (a * a + a * z + z * z) / 3)

    X, Y = (axis(v, r) for v, r in zip(chart, box))
    m = X[0] * Y[0]
    w = m - X[1] * Y[1] / 10
    s = (X[1] * Y[0] - X[0] * Y[1]) / 2
    ww = m - X[1] * Y[1] / 5 + X[2] * Y[2] / 100
    ss = (X[2] * Y[0] - 2 * X[1] * Y[1] + X[0] * Y[2]) / 4
    ws = s - (X[2] * Y[1] - X[1] * Y[2]) / 20
    return (m, w, s, ww, ss, ws)


def square(center, half):
    return tuple((v - half, v + half) for v in center)


@dataclass(frozen=True)
class Blade:
    cavity: Umbra
    core: tuple
    metal: tuple
    outer: tuple
    band: tuple
    clearance: Fr

    @classmethod
    def compile(cls, c):
        b = c.bridge
        center = tuple(sum(row) / 2 for row in b.box)
        sep = Fr(45, 10000)
        half = Fr(1, 500)
        guard = Fr(1, 4000)
        centers = [tuple(v + s * sep for v in center) for s in (-1, 1)]
        core, metal, outer = (
            tuple(square(p, half + s * guard) for p in centers) for s in (-1, 0, 1)
        )
        assert all(l < a < z < r for sq in outer for (a, z), (l, r) in zip(sq, b.box))
        assert outer[0][0][1] < outer[1][0][0]
        band = (Fr(1, 40000), Fr(1, 20000))
        excursion = band[1] * max(
            max(abs(a - d), abs(z - l))
            for target in (b.g.P, c.port.window)
            for (a, z), (l, d) in zip(b.g.W, target)
        )
        assert excursion < guard
        # Every lamp chord to the metal meets the native paper first.
        for rect in metal:
            for t in band:
                for (a, z), l, (p, q) in zip(rect, c.light, b.g.P):
                    # Perspective from the lamp, metal depth strictly behind the paper.
                    ratio = (c.height - b.g.gap) / (c.height - b.g.gap + t * b.g.gap)
                    assert p < l + ratio * (a - l) < l + ratio * (z - l) < q

        def row(pose):
            pieces = [(b.box, 1), (outer[0], -1), (outer[1], -1), (core[1 - pose], 1)]
            return tuple(
                sum(k * moments(r, b.box)[i] for r, k in pieces) for i in range(6)
            )

        m = row(0)
        assert row(1) == m and m[2] == m[5] == 0
        aw = b.alpha[0]
        rp = b.gains[1]
        nB = float(m[3])
        ap = aw * rp * nB * b.c / (1 - rp * nB * aw**2 * b.D[0])
        assert 0 < ap < b.alpha[1]
        changed = replace(
            b, norm=(b.norm[0], nB), paper_s_norm=float(m[4]), alpha=(aw, ap)
        )
        new = replace(
            c,
            bridge=changed,
            columns=(
                np.array(changed.response(b.area, 0)),
                np.array(changed.response(0, b.s_norm)),
            ),
        )
        return cls(new, core, metal, outer, band, guard - excursion)

    def paper_visible(self, p, pose):
        return not any(inside(q, p) for q in self.outer) or inside(
            self.core[1 - pose], p
        )

    def field(self, p, paper, pose, response, mode):
        if paper and not self.paper_visible(p, pose):
            return 0.0
        return self.cavity.field(
            p, paper, response, 0 if paper else self.cavity.source(p, mode)
        )

    def clip(self, box, pose, response):
        b = self.cavity.bridge
        if any(not (a <= l < r <= z) for (a, z), (l, r) in zip(b.g.P, box)):
            raise ValueError("Clip must lie on native paper")
        region = intersect(box, b.box)
        pieces = (
            (region, 1),
            *((intersect(region, q), -1) for q in self.outer),
            (intersect(region, self.core[1 - pose]), 1),
        )
        rows = [(moments(p, b.box), sign) for p, sign in pieces]
        total = (float(area(box)) - float(moments(region, b.box)[0])) * response[0]
        return total + sum(
            float(sign * m[1]) * response[2] + float(sign * m[2]) * response[4]
            for m, sign in rows
        )

    def blocked_chord(self, w, p, pose):
        lo, hi = self.band
        for a, b, (left, right) in zip(p, w, self.metal[pose]):
            if a == b:
                if not left <= a <= right:
                    return False
            else:
                u, v = sorted(((left - a) / (b - a), (right - a) / (b - a)))
                lo, hi = max(lo, u), min(hi, v)
                if lo > hi:
                    return False
        return True

    def fresh(self, pose, supply):
        """Use the physical slab and the separate collar film on exact polynomial cells."""
        c = self.cavity
        b = c.bridge
        near = tuple(sum(row) / 2 for row in b.box)
        boxes = (*self.outer, *self.core)
        grid = [
            sorted({*axis, *(v for q in boxes for v in q[i])})
            for i, axis in enumerate(b.box)
        ]
        q = [Fr(0)] * 3
        for box in product(*(pairwise(row) for row in grid)):
            p = tuple(sum(row) / 2 for row in box)
            mask = not any(
                inside(a, p) and not inside(z, p) for a, z in zip(self.outer, self.core)
            )
            if mask and not self.blocked_chord(near, p, pose):
                assert self.paper_visible(p, pose)
                q = [a + z for a, z in zip(q, moments(box, b.box)[3:])]
        nb, ns, cross = map(float, q)
        nw = b.norm[0]
        rw, rp = b.gains
        aw, ap = b.alpha
        dw, dp = b.D
        k = b.c * b.odd
        M = np.eye(5)
        M[0, 1] = -rw * nw * b.c
        M[0, 2] = -rw * nw * ap * dp
        M[1, 0] = -rp * nb * b.c
        M[1, 2] = -rp * nb * aw * dw
        M[1, 3] = -rp * cross * k
        M[2, 0] = -ap
        M[3, 4] = -rw * b.s_norm * k
        M[4, 0] = -rp * cross * b.c
        M[4, 2] = -rp * cross * aw * dw
        M[4, 3] = -rp * ns * k
        ma, mb, bulk, sa, sb = np.linalg.solve(M, [supply[0], 0, 0, supply[1], 0])
        assert np.isclose(aw * mb, bulk, rtol=5e-15, atol=0)
        return np.array(
            [
                bulk,
                rw * (b.c * mb + ap * dp * bulk),
                rp * (b.c * ma + aw * dw * bulk),
                rw * k * sb,
                rp * k * sa,
            ]
        )


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx

    data = scene()
    geom = arrangement["native_aperture"]()
    dark = PlanarShadow.compile(Pair.compile(data), geom)
    with ctx.workprec(190), mp.workdps(47):
        base = Umbra.compile(data, dark)
        edges = compact_edges(geom)
        c, _, _ = compile_collector(base, dark, edges)
        omega = solid_angle(edges, c.light[:2], c.height)
        first = first_moments(edges, c.light[:2], c.height)
        src = c.source_moments(omega, first)
        t = perf_counter_ns()
        blade = Blade.compile(c)
        prep = (perf_counter_ns() - t) / 1e6
        b = blade.cavity.bridge
        print(
            "positive motion band metres / initial geometry + equilibrium ms / active Gram",
            float(blade.clearance),
            prep,
            b.norm,
            b.paper_s_norm,
        )
        cp = tuple((l + (r - l) / 5, r - (r - l) / 7) for l, r in blade.core[0])
        large = intersect(b.g.P,tuple((l - Fr(1, 200), r + Fr(1, 200)) for l, r in b.box))
        point = tuple(sum(row) / 2 for row in blade.core[0])
        for mode, supply in enumerate(src):
            response = b.response(*supply)
            assert (
                blade.field(point, True, 0, response, mode)
                == blade.clip(cp, 0, response)
                == 0
            )
            for pose in (0, 1):
                raw = blade.fresh(pose, supply)
                assert np.allclose(raw, response, rtol=4e-14, atol=1e-22)
                assert np.isclose(
                    blade.clip(large, pose, raw),
                    blade.clip(large, 1 - pose, response),
                    rtol=5e-15,
                )
                # Fresh entire-region integration of the bilinear measured field.
                corners = list(product(*cp))
                exact = (
                    float(area(cp))
                    * sum(blade.field(p, True, pose, response, mode) for p in corners)
                    / 4
                )
                assert np.isclose(
                    blade.clip(cp, pose, response), exact, rtol=3e-14, atol=0
                )
            print(
                "source / hidden core two poses / asymmetric clip two poses / shared full-paper clip / common bulk",
                mode,
                blade.field(point, True, 0, response, mode),
                blade.field(point, True, 1, response, mode),
                blade.clip(cp, 0, response),
                blade.clip(cp, 1, response),
                blade.clip(b.g.P, 1, response),
                response[0],
            )
        times = []
        for _ in range(301):
            t = perf_counter_ns()
            blade.field(point, True, 1, response, 1)
            times.append((perf_counter_ns() - t) / 1000)
        tracemalloc.start()
        blade.field(point, True, 1, response, 1)
        _, pk = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print("pose selection + hidden read us / bytes", median(times), pk)


if __name__ == "__main__":
    verify()
