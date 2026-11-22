"""The true bulb drives a matched cavity through the complement of the paper's own shadow."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from itertools import product
from math import prod

import mpmath as mp
import numpy as np
import sympy as sp

from .conic_solid_angle import first_moments, solid_angle
from .disk_return_moments import val
from .native_bulk_attachment import Window
from .native_bulk_bridge import Bridge
from .native_wall_outline import compact_edges
from .native_wall_quadratic import rectangle_field
from .polygon_lamp_moments import lamp_polygon
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import WallLamp, rectangles, scene
from .surface_geometry import x, y


def area(box):
    return prod(r - l for l, r in box)


def inside(box, pos):
    return all(l <= v <= r for (l, r), v in zip(box, pos))


def exchange(first, second, gap):
    """Interval execution of the exact sixteen-endpoint geometric exchange."""
    from flint import arb

    def num(v):
        return arb(v.numerator) / v.denominator

    h = num(gap)

    def diff(a, b):
        return [
            (num(u - v), (-1) ** (i + j))
            for i, u in enumerate(a)
            for j, v in enumerate(b)
        ]

    total = arb(0)
    for (u, sg), (v, tg) in product(
        diff(first[0], second[0]), diff(first[1], second[1])
    ):
        a, b = ((h * h + t * t).sqrt() for t in (u, v))
        total += (
            sg
            * tg
            * (
                v * a * (v / a).atan()
                + u * b * (u / b).atan()
                - h * h * (h * h + u * u + v * v).log() / 2
            )
        )
    return total / (2 * arb.pi())


@dataclass(frozen=True)
class Umbra:
    bridge: Bridge
    bulk_contains: object
    epsilon: Fr
    lamp: object
    light: tuple
    height: Fr
    intensity: Fr
    bulk_view: object
    port: Window
    columns: tuple
    retention: object
    far_weight: object = None
    far_supplies: tuple = ()

    @classmethod
    def compile(cls, data, region=None):
        base = Bridge.compile(data)
        g, A = base.g, base.box
        light = data["lamp"]
        H = light[2] - next(
            v["center"][2] for v in data["sheets"] if v["id"] == "north-wall"
        )
        if region is None:
            shadow = tuple(
                tuple(q + H * (v - q) / (H - g.gap) for v in axis)
                for axis, q in zip(g.P, light[:2])
            )
            assert all(l < u < v < r for (u, v), (l, r) in zip(shadow, g.W))
            assert any(b < c or d < a for (a, b), (c, d) in zip(A, shadow))
            assert rectangles(data, shadow)["print-paper"] == "blocked"
            intact = exchange(shadow, g.P, g.gap) - exchange(shadow, A, g.gap)
            extent = shadow
            wall = area(shadow)
            bulk_view = rectangle_field(shadow, g.gap)

            def contains(pos):
                return inside(shadow, pos)
        else:
            extent = g.W
            wall = region.area
            intact = region.exchange(g.P) - region.exchange(A)
            bulk_view = region.view
            contains = region.contains
        full_exchange = exchange(g.W, g.P, g.gap)
        retained = intact / (full_exchange if region is None else float(full_exchange))
        assert 10000 * retained > 9537

        def kmin(first, second):
            ext = sum(
                max(abs(a - r), abs(b - l)) ** 2
                for (a, b), (l, r) in zip(first, second)
            )
            return g.gap**2 / (4 * (g.gap**2 + ext) ** 2)

        rw, rp = g.wall_rgb[0], g.paper_rgb[0]
        width = A[0][1] - A[0][0]
        c = g.gap**2 / (4 * (g.gap**2 + 2 * width**2) ** 2 * (Fr(9, 8) ** 2 + Fr(1, 4)))
        epsilon = min(Fr(1, 2), kmin(g.W, A) / (2 * c))
        aw = kmin(extent, A) * min(rw, rp) / 3
        nB = area(A) * (1 + Fr(1, 900))
        paper = area(g.P) - area(A)
        active = area(g.W) - wall
        far = active - area(A)
        Dw, Dp = float(wall / rw) - float(intact), float(paper / rp) - float(intact)
        den = 1 - rp * nB * aw**2 * wall / rw
        apbound = aw * rp * nB * c / den
        assert den > 0 and aw / rw * Fr(9, 8) < kmin(extent, A)
        assert apbound * Fr(9, 8) / rp < kmin(A, g.P) and apbound * epsilon / rp < kmin(
            g.W, g.P
        )
        ap = float(aw * rp * nB * c) / (1 - float(rp * nB * aw**2) * Dw)
        b = replace(
            base,
            D=(Dw, Dp),
            norm=(base.norm[0] + float(epsilon**2 * far), base.norm[1]),
            alpha=(float(aw), ap),
            retain=float(retained),
        )
        return cls(
            b,
            contains,
            epsilon,
            WallLamp(data),
            light,
            H,
            data["rgb"][0],
            bulk_view,
            Window.compile(data, b),
            (np.array(b.response(b.area, 0)), np.array(b.response(0, b.s_norm))),
            retained,
        )

    def factors(self, pos, paper):
        b = self.bridge
        f = b.factors(pos, paper)
        if f is not None or paper:
            return f
        if self.bulk_contains(pos):
            return None
        return (self.far_weight(pos) if self.far_weight else float(self.epsilon), 0.0)

    def field(self, pos, paper, response, direct):
        f = self.factors(pos, paper)
        if f is None:
            return direct + response[0]
        i = int(paper)
        return direct + f[0] * response[1 + i] + f[1] * response[3 + i]

    def source(self, pos, mode):
        if not self.lamp.visible(pos):
            return 0.0
        u, v = (
            2 * (float(a) - float(l)) / float(r - l) - 1
            for a, (l, r) in zip(pos, self.bridge.g.W)
        )
        angular = 1 if mode == 0 else 1 + 0.3 * u - 0.2 * v
        square = float(self.height) ** 2 + sum(
            (float(t) - float(o)) ** 2 for t, o in zip(pos, self.light)
        )
        return (
            self.bridge.gains[0]
            * float(self.intensity * self.height)
            * angular
            / square**1.5
        )

    def source_moments(self, omega, first):
        b = self.bridge
        W, A = b.g.W, b.box
        X, Y = ((2 * s - r - l) / (r - l) for s, (l, r) in zip((x, y), W))
        p, q = ((2 * s - r - l) / (r - l) for s, (l, r) in zip((x, y), A))
        w, odd = 1 + p * q / 8, (p + q) / 2
        extra = sp.Rational(3, 10) * X - sp.Rational(1, 5) * Y
        slope = [sp.diff(extra, k) for k in (x, y)]
        at = extra.subs({x: self.light[0], y: self.light[1]})
        far = tuple(
            map(
                float,
                (
                    omega,
                    (1 + val(at)) * omega
                    + val(slope[0]) * first.real
                    + val(slope[1]) * first.imag,
                ),
            )
        )
        scale = b.gains[0] * float(self.intensity)
        H = val(self.height)

        def flux(weight):
            return float(
                H * lamp_polygon(rectangle(A), weight, self.light[:2], self.height, -3)
            )

        far_flux = self.far_supplies or tuple(
            float(self.epsilon) * (total - flux(angular))
            for total, angular in zip(far, (sp.S.One, 1 + extra))
        )
        return [
            scale * np.array([flux(w * angular) + extra_flux, flux(odd * angular)])
            for extra_flux, angular in zip(far_flux, (sp.S.One, 1 + extra))
        ]

    def mount(self, box, slope, gain, response, observed):
        b = self.bridge
        portal = self.port
        face = portal.attach(box, slope)
        if not all(
            0 < gain * (1 + slope * (v - portal.center) / portal.scale) <= 1
            for v in box[1]
        ):
            raise ValueError("Reflector outside passive range")
        # Empty exterior port couples only to the small wall square, avoiding long-range
        # passivity constraints from the newly active far wall.
        m0, m1, m2 = face.moments(box)
        Z = b.gains[0] * portal.k**2 * gain * np.array([[m0, m1 / 2], [m1 / 2, m2 / 4]])
        e, s = self.columns
        G = np.diag([b.area * (1 + e[1]), b.s_norm * (1 + s[3])])
        m = np.linalg.solve(np.eye(2) - G @ Z, observed)
        ret = Z @ m
        return face, m, ret, response + ret[0] * e + ret[1] * s


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx
    from scipy.integrate import dblquad

    data = scene()
    with ctx.workprec(180), mp.workdps(48):
        t = perf_counter_ns()
        cavity = Umbra.compile(data)
        geom = (perf_counter_ns() - t) / 1e6
        b = cavity.bridge
        edges = compact_edges()
        omega = solid_angle(edges, cavity.light[:2], cavity.height)
        first = first_moments(edges, cavity.light[:2], cavity.height)
        t = perf_counter_ns()
        supply = cavity.source_moments(omega, first)
        source_ms = (perf_counter_ns() - t) / 1e6
        portal = cavity.port
        print(
            "true shadowed bulb; retained bare geometry; geometric ms; two source columns ms; far strength, alpha",
            cavity.retention,
            geom,
            source_ms,
            float(cavity.epsilon),
            b.alpha,
        )

        def patch_flux(mode):
            A = b.box
            p, q = ((2 * s - r - l) / (r - l) for s, (l, r) in zip((x, y), b.g.W))
            ang = (sp.S.One, 1 + sp.Rational(3, 10) * p - sp.Rational(1, 5) * q)[mode]
            a, t = ((2 * s - r - l) / (r - l) for s, (l, r) in zip((x, y), A))
            return [
                b.gains[0]
                * float(
                    val(cavity.intensity * cavity.height)
                    * lamp_polygon(
                        rectangle(A), ang * f, cavity.light[:2], cavity.height, -3
                    )
                )
                for f in (sp.S.One, (a + t) / 2)
            ]

        for mode, src in enumerate(supply):
            res = b.response(*src)
            w = (-0.601, 1.854)
            pp = (-0.595, 1.864)
            bulk = (0.25, 1.94)
            far = (-2.2, 2.2)
            assert cavity.source(bulk, mode) == 0
            assert cavity.source(w, mode) > 0
            direct_moments = np.array(patch_flux(mode))
            obs = direct_moments + np.array([b.area * res[1], b.s_norm * res[3]])
            # Fresh four active (two even and two odd) moments plus common bulk amplitude.
            rw, rp = b.gains
            nw, nb = b.norm
            aw, ap = b.alpha
            dw, dp = b.D
            r = b.c * b.odd
            A = np.array(
                [
                    [1, -rw * nw * b.c, -rw * nw * ap * dp, 0, 0],
                    [-rp * nb * b.c, 1, -rp * nb * aw * dw, 0, 0],
                    [-ap, 0, 1, 0, 0],
                    [0, 0, 0, 1, -rw * b.s_norm * r],
                    [0, 0, 0, -rp * b.s_norm * r, 1],
                ]
            )
            fresh = np.linalg.solve(A, [src[0], 0, 0, src[1], 0])
            assert np.isclose(fresh[2], res[0], rtol=3e-15, atol=0)
            assert np.isclose(aw * fresh[1], res[0], rtol=3e-15, atol=0)
            # Bulk area integrals of the original unrestricted kernel at real points.
            for pos, paper in ((bulk, False), ((-0.4, 2.2), True)):
                native = (
                    b.g.paper_to_wall(*pos) - b.view(*pos)
                    if not paper
                    else cavity.bulk_view(*pos)
                )
                di = 1 / b.gains[int(paper)] - native
                extra = aw * fresh[1] if not paper else ap * fresh[0]
                assert np.isclose(
                    b.gains[int(paper)] * (native * fresh[2] + di * extra),
                    cavity.field(pos, paper, res, 0),
                    rtol=5e-15,
                    atol=0,
                )
            box = ((-0.777, -0.701), (2.059, 2.121))
            cp = ((-0.765, -0.725), (2.071, 2.109))
            for gain in (0.32, 0.67):
                face, m, ret, new = cavity.mount(box, 0.38, gain, res, obs)
                m0, m1, m2 = face.moments(box)
                Z = rw * portal.k**2 * gain * np.array([[m0, m1 / 2], [m1 / 2, m2 / 4]])
                # Independent seven simultaneous balances use the absolute native supply.
                M = np.eye(7)
                M[:5, :5] = A
                M[0, 5:] = -b.area * Z[0]
                M[3, 5:] = -b.s_norm * Z[1]
                M[5, 5:] -= b.area * Z[0]
                M[5, 1] = -b.area * rw * b.c
                M[5, 2] = -b.area * rw * ap * dp
                M[6, 4] = -b.s_norm * rw * r
                M[6, 5:] -= b.s_norm * Z[1]
                raw = np.linalg.solve(M, [src[0], 0, 0, src[1], 0, *direct_moments])
                assert np.allclose(raw[5:], m, rtol=3e-14, atol=1e-19)
                for pos, paper in ((w, False), (far, False), (pp, True), (bulk, True)):
                    old_direct = 0 if paper else cavity.source(pos, mode)
                    f = cavity.factors(pos, paper)
                    near = b.factors(pos, False)
                    direct = old_direct + (
                        ret[0] + ret[1] * near[1] if near and not paper else 0
                    )
                    if not f:
                        fresh_field = raw[2]
                    elif paper:
                        fresh_field = rp * (
                            f[0] * (b.c * raw[0] + aw * dw * raw[2]) + f[1] * r * raw[3]
                        )
                    else:
                        fresh_field = direct + rw * (
                            f[0] * (b.c * raw[1] + ap * dp * raw[2]) + f[1] * r * raw[4]
                        )
                    assert np.isclose(
                        fresh_field,
                        cavity.field(pos, paper, new, direct),
                        rtol=3e-14,
                        atol=0,
                    )
                assert np.isclose(new[0], raw[2], rtol=4e-15, atol=0)
                assert np.isclose(
                    face.clip(cp, m, gain),
                    dblquad(
                        lambda y, x, face=face, m=m, gain=gain: face.field(y, m, gain),
                        *cp[0],
                        *cp[1],
                    )[0],
                    rtol=3e-15,
                )
            times = []
            for _ in range(301):
                tick = perf_counter_ns()
                resp = b.response(*src)
                cavity.field(pp, True, resp, 0)
                times.append((perf_counter_ns() - tick) / 1000)
            tracemalloc.start()
            resp = b.response(*src)
            cavity.field(pp, True, resp, 0)
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            print(
                "source / absolute lit wall, far wall, hidden square, native bulk / new field, new absolute bulk & clip / update + hidden us & bytes",
                mode,
                cavity.field(w, False, res, cavity.source(w, mode)),
                cavity.field(far, False, res, cavity.source(far, mode)),
                cavity.field(pp, True, res, 0),
                res[0],
                face.field(2.09, m, 0.67),
                new[0],
                face.clip(cp, m, 0.67),
                median(times),
                peak,
            )


if __name__ == "__main__":
    verify()
