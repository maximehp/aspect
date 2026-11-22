"""Monotone strengthening of the true-bulb coupling with the unfiltered bulk fixed."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from itertools import pairwise
from math import comb, factorial

import mpmath as mp
import numpy as np

from .conic_solid_angle import first_moments, solid_angle
from .disk_return_moments import val
from .native_paper_umbra import Umbra
from .native_wall_outline import compact_edges
from .native_wall_quadratic import Pair
from .planar_gap_exchange import boundary
from .planar_native_umbra import PlanarShadow, arrangement
from .polygon_radial_moments import conic_gap_moments, polygon_moments
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import scene


@dataclass(frozen=True)
class Profile:
    center: tuple
    light: tuple
    h: Fr
    H: Fr
    ref: Fr
    gain: Fr

    def __call__(self, pos):
        h = float(self.h)
        D = h * h + sum((float(v) - float(o)) ** 2 for v, o in zip(pos, self.center))
        source = float(self.H) ** 2 + sum(
            (float(v) - float(o)) ** 2 for v, o in zip(pos, self.light)
        )
        return float(self.gain) * (h * h / D) ** 2 * (source / float(self.ref)) ** 1.5

    def certify(self, old):
        b = old.bridge
        h, H = self.h, self.H
        width = b.box[0][1] - b.box[0][0]
        c = h * h / (4 * (h * h + 2 * width**2) ** 2 * (Fr(9, 8) ** 2 + Fr(1, 4)))

        def limits(row, o):
            a, b = (v - o for v in row)
            return (0 if a <= 0 <= b else min(abs(a), abs(b))), max(abs(a), abs(b))

        todo = [b.g.W]
        accepted = 0
        while todo:
            rect = todo.pop()
            sep = [limits(t, o) for t, o in zip(rect, self.center)]
            lamp = [limits(t, o) for t, o in zip(rect, self.light)]
            dmin, dmax = (h * h + sum(r[i] ** 2 for r in sep) for i in (0, 1))
            jmin, jmax = (H * H + sum(r[i] ** 2 for r in lamp) for i in (0, 1))
            relative = 1 + (width * sum(z[1] for z in sep) + width**2 / 2) / dmin
            lo = self.gain**2 * h**8 * jmin**3 >= old.epsilon**2 * self.ref**3 * dmax**4
            hi = (Fr(22, 7) * c * Fr(11, 10) * self.gain * h * h) ** 2 * (
                jmax / self.ref
            ) ** 3 * relative**4 < 1
            if lo and hi:
                accepted += 1
                continue
            axis = max(range(2), key=lambda i: rect[i][1] - rect[i][0])
            a, z = rect[axis]
            m = (a + z) / 2
            for row in ((a, m), (m, z)):
                todo.append(tuple(row if i == axis else r for i, r in enumerate(rect)))
        # Mixed active-wall/bulk-paper paths have independent global slack.
        rw, rp = b.g.wall_rgb[0], b.g.paper_rgb[0]

        def minimum(a, c):
            radius = sum(
                max(abs(l - y), abs(r - x)) ** 2 for (l, r), (x, y) in zip(a, c)
            )
            return h * h / (4 * (h * h + radius) ** 2)

        aw = minimum(b.g.W, b.box) * min(rw, rp) / 3
        nb = width**2 * (1 + Fr(1, 900))
        denom = (
            1
            - rp
            * nb
            * aw**2
            * ((b.g.W[0][1] - b.g.W[0][0]) * (b.g.W[1][1] - b.g.W[1][0]))
            / rw
        )
        ap = aw * rp * nb * c / denom
        jmax = H**2 + sum(limits(row, l)[1] ** 2 for row, l in zip(b.g.W, self.light))
        assert (
            denom > 0
            and (ap * self.gain / rp) ** 2 * (jmax / self.ref) ** 3
            < minimum(b.g.W, b.g.P) ** 2
        )
        return accepted

    def squared_mass(self, border):
        m = polygon_moments(border, self.center, float(self.h))
        # D_lamp = D + C + U X + V Y. The four powers therefore require
        # only numerator degree (n-1) at radial denominator power n.
        C = float(self.ref - self.h**2)
        U, V = (2 * float(a - b) for a, b in zip(self.center, self.light))
        total = 0.0
        for k in range(4):
            for i in range(k + 1):
                for j in range(k - i + 1):
                    coeff = factorial(k) / (
                        factorial(i) * factorial(j) * factorial(k - i - j)
                    )
                    total += (
                        comb(3, k)
                        * coeff
                        * C ** (k - i - j)
                        * U**i
                        * V**j
                        * m(i, j, k + 1)
                    )
        return float(self.gain**2 * self.h**8 / self.ref**3) * total


def compile_collector(old, dark, edges):
    b = old.bridge
    center = tuple(sum(row) / 2 for row in b.box)
    ref = old.height**2 + sum((v - l) ** 2 for v, l in zip(center, old.light))
    f = Profile(center, tuple(old.light[:2]), b.g.gap, old.height, ref, Fr(31, 25))
    cells = f.certify(old)
    border = boundary((*dark.lit, rectangle(b.box)[::-1]))
    norm = f.squared_mass(border)
    B = replace(b, norm=(b.area * (1 + 1 / 576) + norm, b.norm[1]))
    # The whole true area minus the fully lit near square supplies the new far lobe.
    near = tuple(
        (
            tuple(
                c
                for c in (
                    mp.mpc(*map(val, a)),
                    mp.mpc(*map(val, tuple(v - u for u, v in zip(a, z)))),
                )
            ),
            (mp.mpf(1),),
        )
        for a, z in boundary([rectangle(b.box)])
    )
    all_m = conic_gap_moments(edges, center, f.h)
    tiny = conic_gap_moments(near, center, f.h)
    m0, mx, my = (u - v for u, v in zip(all_m, tiny))
    ang = 1
    slopes = []
    for (l, r), o, power in zip(b.g.W, center, (Fr(3, 10), Fr(-1, 5))):
        ang += power * (2 * o - r - l) / (r - l)
        slopes.append(2 * power / (r - l))
    coeff = val(f.gain * f.h**4 * old.height) / val(f.ref) ** mp.mpf("1.5")
    far = tuple(
        float(v * coeff)
        for v in (m0, val(ang) * m0 + val(slopes[0]) * mx + val(slopes[1]) * my)
    )
    return (
        replace(
            old,
            bridge=B,
            columns=(
                np.array(B.response(B.area, 0)),
                np.array(B.response(0, B.s_norm)),
            ),
            far_weight=f,
            far_supplies=far,
        ),
        cells,
        norm,
    )


def constant_bulk_ceiling(c, dark):
    """Upper bound for every passive film with these two constant radiance bulks."""
    w = (Fr(33, 10), Fr(18, 5))
    b = c.bridge
    assert dark.contains(w)
    h = b.g.gap

    def cap(box):
        distance = sum(max(l - v, v - r, 0) ** 2 for (l, r), v in zip(box, w))
        size = (box[0][1] - box[0][0]) * (box[1][1] - box[1][0])
        return size * h * h / (3 * (h * h + distance) ** 2)

    rw, rp = b.g.wall_rgb[0], b.g.paper_rgb[0]
    peak = rp * rw * c.intensity / (c.height**2 * (1 - rp * rw))
    return rw * peak * cap(b.box) / (1 - rw * cap(b.g.P))


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx
    from scipy.integrate import dblquad

    data = scene()
    g = Pair.compile(data)
    geom = arrangement["native_aperture"]()
    dark = PlanarShadow.compile(g, geom)
    with ctx.workprec(190), mp.workdps(48):
        old = Umbra.compile(data, dark)
        b = old.bridge
        edges = compact_edges(geom)
        omega = solid_angle(edges, old.light[:2], old.height)
        first = first_moments(edges, old.light[:2], old.height)
        t = perf_counter_ns()
        c, cells, norm = compile_collector(old, dark, edges)
        built = (perf_counter_ns() - t) / 1e6
        f = c.far_weight

        # A fresh 1D physical contour check uses a separate radial Green primitive;
        # a 2D verification below directly integrates over the actual near square.
        def check(t, num, den):
            n, dn = mp.polyval(num[::-1], t, derivative=True)
            w, dw = mp.polyval(den[::-1], t, derivative=True)
            z = n / w - mp.mpc(*map(val, f.center))
            dz = (dn * w - n * dw) / w**2
            return (z.conjugate() * dz).imag / (
                2 * val(f.h) ** 2 * (val(f.h) ** 2 + abs(z) ** 2)
            )

        whole = mp.fsum(
            mp.quad(lambda t, n=n, d=d: check(t, n, d), [0, 1]) for n, d in edges
        )
        assert abs(whole - conic_gap_moments(edges, f.center, f.h)[0]) < mp.mpf("1e-34")

        # Independent actual area check of squared carrier on convex lit cells.
        def on_triangle(p, q, r):
            v = np.array(q) - p
            u = np.array(r) - p
            det = abs(v[0] * u[1] - v[1] * u[0])
            return dblquad(
                lambda t, s: det * (1 - s) * f(p + s * v + (1 - s) * t * u) ** 2,
                0,
                1,
                0,
                1,
                epsabs=3e-13,
                epsrel=3e-10,
            )[0]

        def polygon(pg):
            verts = [np.array(p, float) for p in pg]
            return sum(on_triangle(verts[0], a, b) for a, b in pairwise(verts[1:]))

        ref = sum(polygon(pg) for pg in dark.lit) - polygon(rectangle(b.box))
        assert np.isclose(norm, ref, rtol=2e-9, atol=1e-13)
        ceiling = constant_bulk_ceiling(old, dark)
        print("universal passive constant-bulk ceiling", float(ceiling))
        assert ceiling < Fr(2, 10**9)
        orig = old.source_moments(omega, first)
        updated = c.source_moments(omega, first)
        print(
            "certificate leaves, geometry+source ms, near/far squared norms, full true far supply",
            cells,
            built,
            b.norm[0],
            norm,
            c.far_supplies,
        )
        for mode, (a, z) in enumerate(zip(orig, updated)):
            s0 = b.response(*a)
            s1 = c.bridge.response(*z)
            p = (-0.595, 1.864)
            w = (-0.57, 1.86)
            print(
                "lamp / source moment ratio / absolute hidden near and old, wall and remote bulk / bulk ratio",
                mode,
                z[0] / a[0],
                c.field(p, True, s1, 0),
                old.field(p, True, s0, 0),
                c.field(w, False, s1, c.source(w, mode)),
                s1[0],
                s1[0] / s0[0],
            )
            assert (
                z[0] > a[0]
                and s1[0] > s0[0]
                and c.field(p, True, s1, 0) > old.field(p, True, s0, 0)
            )
        times = []
        for _ in range(301):
            t = perf_counter_ns()
            v = c.bridge.response(*updated[0])
            c.field(p, True, v, 0)
            times.append((perf_counter_ns() - t) / 1000)
        tracemalloc.start()
        v = c.bridge.response(*updated[0])
        c.field(p, True, v, 0)
        _, pk = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print("prepared source and hidden read us / bytes", median(times), pk)


if __name__ == "__main__":
    verify()
