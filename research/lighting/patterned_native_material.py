"""A spatially authored Lambertian albedo on the full paper and a later matte attachment."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import combinations_with_replacement, pairwise

import numpy as np

from .native_paper_umbra import inside
from .planar_gap_exchange import area2, guarded_view, sides
from .rectangle_lamp_program import rectangle
from .shadowed_matte_port import DirectionalWall, cut, in_polygon
from .weighted_native_gram import (
    area_moments,
    area_polynomial,
    chart,
    one_pole,
    two_poles,
)


@dataclass(frozen=True)
class Albedo:
    coefficients: tuple

    def __post_init__(self):
        b = self.coefficients
        if len(b) != 6 or sum(map(abs, b[1:])) > min(b[0], 1 - b[0]):
            raise ValueError(
                "Expected a polynomial certified between zero and one in the material chart"
            )

    def value(self, frame, p):
        c, s = frame
        x, y = ((v - o) / w for v, o, w in zip(p, c, s))
        a, b, d, e, f, g = self.coefficients
        return float(a + b * x + d * y + e * x * y + f * x * x + g * y * y)

    def array(self):
        return np.array(self.coefficients, dtype=float)


@dataclass(frozen=True)
class Surface:
    poly: tuple
    active: tuple
    frame: tuple
    poles: tuple
    h: object
    table: np.ndarray

    @classmethod
    def compile(cls, region, poly, active):
        frame = chart(poly)
        poles = tuple(c.o for c in region.pair.coatings)
        h = region.pair.coatings[0].geom.gap
        t = np.zeros((6, 3, 3))
        for i, j in combinations_with_replacement(range(2), 2):
            t[:, i, j] = t[:, j, i] = two_poles(poles[i], poles[j], poly, h, frame)
        for i, p in enumerate(poles):
            t[:, i, 2] = t[:, 2, i] = one_pole(p, active, h, frame)
        t[:, 2, 2] = area_moments(active, frame)
        return cls(poly, active, frame, poles, h, t)

    def projection(self, box):
        poly, active = cut(self.poly, box), cut(self.active, box)
        if not poly:
            return np.zeros((6, 3)), 0.0
        rows = [one_pole(p, poly, self.h, self.frame) for p in self.poles]
        rows.append(area_moments(active, self.frame) if active else np.zeros(6))
        return np.column_stack(rows), float(area2(poly) / 2)

    def wall_read(self, w):
        return np.column_stack(
            [two_poles(p, w, self.poly, self.h, self.frame) for p in self.poles]
            + [one_pole(w, self.active, self.h, self.frame)]
        )


@dataclass(frozen=True)
class Paper:
    G: np.ndarray
    baseline: np.ndarray
    shadow: np.ndarray
    response: np.ndarray
    albedo: Albedo
    surface: Surface

    @classmethod
    def freeze(cls, native, surface, albedo):
        G = np.einsum("k,kij->ij", albedo.array(), surface.table)
        rhs = np.column_stack(
            (
                native.old.rw * native.region.actions,
                [0, 0, -native.old.rw * native.region.C],
                np.diag(native.alpha),
            )
        )
        s = np.linalg.solve(np.eye(3) - native.alpha[:, None] * G, rhs)
        return cls(G, s[:, :-4], s[:, -4], s[:, -3:], albedo, surface)


@dataclass(frozen=True)
class Installed:
    mount: object
    paper: Paper
    surface: Surface
    albedo: Albedo
    G: np.ndarray
    response: np.ndarray

    @classmethod
    def prepare(cls, mount, paper, surface, albedo):
        G = np.einsum("k,kij->ij", albedo.array(), surface.table)
        response = np.linalg.solve(
            np.eye(3) - G @ paper.response, np.column_stack((G, mount.v))
        )
        return cls(mount, paper, surface, albedo, G, response)

    def settle(self, rates, emission):
        if any(x < 0 for x in rates) or emission < 0:
            raise ValueError("Light intensities must be nonnegative")
        p = self.paper
        T0 = p.baseline @ rates
        dark = p.shadow * (self.mount.removed @ rates)
        n = self.response[:, :3] @ (T0 + dark) + self.response[:, 3] * emission
        delta = dark + p.response @ n
        T = T0 + delta
        return Fields(self, self.mount, rates, emission, T, delta, n, p.G @ T + n)


@dataclass(frozen=True)
class Fields(DirectionalWall):
    installed: Installed
    mount: object
    rates: tuple
    emission: float
    T: np.ndarray
    delta: np.ndarray
    n: np.ndarray
    mass: np.ndarray

    def mass_change(self):
        return self.installed.paper.G @ self.delta + self.n

    def point(self, p, change=False):
        i = self.installed
        f = self.mount.native
        g = f.region.g(p)
        if inside(f.old.old.box, p):
            return i.paper.albedo.value(i.paper.surface.frame, p) * (
                g @ (self.delta if change else self.T)
            )
        if in_polygon(self.mount.poly, p):
            return self.emission + i.albedo.value(i.surface.frame, p) * (g @ self.T)
        return 0.0

    def projected(self, prepared, new):
        m, area = prepared
        albedo = self.installed.albedo if new else self.installed.paper.albedo
        return (self.emission * area if new else 0.0) + albedo.array() @ m @ self.T

    def ordinary_input(self, w, change=False):
        return self.read(self.prepare_read(w), change)

    def prepare_read(self, w):
        i = self.installed
        return (
            i.paper.surface.wall_read(w),
            i.surface.wall_read(w),
            guarded_view(sides(i.surface.poly), w, i.surface.h),
        )

    def read(self, prepared, change=False):
        P, N, V = prepared
        i = self.installed
        return (
            self.emission * V
            + i.paper.albedo.array() @ P @ (self.delta if change else self.T)
            + i.albedo.array() @ N @ self.T
        )


def patterns(poly):
    m = area_polynomial(poly, chart(poly))
    span = tuple(map(Fr, (".07", "-.045", ".06", ".035", "-.025")))
    offset = sum(s * x for s, x in zip(span, m[1:])) / m[0]
    return tuple(
        Albedo((Fr(".55") - k * offset, *(k * s for s in span))) for k in (1, -1)
    )


def verify():
    import resource
    from statistics import median

    import mpmath as mp
    from flint import ctx
    from scipy.special import roots_legendre

    from .curved_shadow_sources import fixture
    from .native_angular_strength import timed
    from .radial_hidden_paper import mids

    with mp.workdps(55), ctx.workprec(270):
        (_, _, r, f, mount), scene_ms = timed(fixture)
        paper_box = f.old.old.box
        P, paper_ms = timed(Surface.compile, r, rectangle(paper_box), rectangle(r.R))
        N, new_ms = timed(Surface.compile, r, mount.poly, mount.poly)
        assert np.allclose(P.table[0], f.G, rtol=1e-12, atol=0), (
            P.table[0],
            f.G,
            P.table[0] / f.G - 1,
        )
        assert np.allclose(N.table[0], mount.G, rtol=1e-11, atol=0)

        def plain(v):
            return Albedo((Fr(v), 0, 0, 0, 0, 0))

        old_p, new_p = (
            (plain(f.old.old.albedo), *patterns(P.poly)),
            (plain(0.73), *patterns(N.poly)),
        )
        print(
            "compile source geometry and fixture, polygon weighted table ms",
            scene_ms,
            paper_ms,
            new_ms,
            flush=True,
        )
        q = mids(r.R)
        n = tuple(sum(xs) / 3 for xs in zip(*N.poly))
        pclip = tuple((v - Fr(".007"), v + Fr(".007")) for v in q)
        nclip = tuple((min(axis), max(axis) - Fr(".001")) for axis in zip(*N.poly))
        (pc, pc_time), (nc, nc_time) = (
            timed(P.projection, pclip),
            timed(N.projection, nclip),
        )
        c = r.pair.coatings[0]
        w = tuple(z - c.d * v / 2 for z, v in zip(c.o, c.v))
        assert r.pair.coatings[0].label(w) == "ordinary"
        wP, tP = timed(P.wall_read, w)
        wN, tN = timed(N.wall_read, w)
        wall = wP, wN, guarded_view(sides(N.poly), w, N.h)
        rates = (30.0, 9.0)
        e = 0.013
        grid, weights = roots_legendre(48)
        rule = np.outer(weights, weights) / 4

        def native_area(box, fun):
            knots = [
                sorted(
                    {
                        l,
                        h,
                        *[
                            v
                            for p in (
                                r.R[k],
                                *(
                                    tuple(v[k] + j * P.h for j in (-2, -1, 0, 1, 2))
                                    for v in (*P.poles, w)
                                ),
                            )
                            for v in p
                            if l < v < h
                        ],
                    }
                )
                for k, (l, h) in enumerate(box)
            ]
            total = 0.0
            for l, h in zip(knots[0], knots[0][1:]):
                for b, t in zip(knots[1], knots[1][1:]):
                    u, v = np.meshgrid(
                        float(l) + float(h - l) * (1 + grid) / 2,
                        float(b) + float(t - b) * (1 + grid) / 2,
                        indexing="ij",
                    )
                    total += float((h - l) * (t - b)) * np.sum(rule * fun(u, v))
            return total

        def triangle_area(poly, fun):
            verts = np.array(poly, float)
            u, v = np.meshgrid((1 + grid) / 2, (1 + grid) / 2, indexing="ij")
            total = 0.0
            for a, b in pairwise(verts[1:]):
                d, z = a - verts[0], b - verts[0]
                xy = verts[0] + u[:, :, None] * d + ((1 - u) * v)[:, :, None] * z
                total += np.linalg.det([d, z]) * np.sum(
                    rule * (1 - u) * fun(xy[:, :, 0], xy[:, :, 1])
                )
            return total

        def K(o, x, y):
            h = float(P.h)
            return (
                h
                * h
                / (
                    np.pi
                    * ((x - float(o[0])) ** 2 + (y - float(o[1])) ** 2 + h * h) ** 2
                )
            )

        def independent_field(state, surface, material, new, x, y):
            c, sc = np.array(surface.frame, float)
            u, v = (x - c[0]) / sc[0], (y - c[1]) / sc[1]
            a, b, d, j, k, l = material.array()
            mask = (
                1
                if new
                else (
                    (x >= float(r.R[0][0]))
                    & (x <= float(r.R[0][1]))
                    & (y >= float(r.R[1][0]))
                    & (y <= float(r.R[1][1]))
                )
            )
            return (e if new else 0) + (
                a + b * u + d * v + j * u * v + k * u * u + l * v * v
            ) * (
                K(P.poles[0], x, y) * state.T[0]
                + K(P.poles[1], x, y) * state.T[1]
                + mask * state.T[2]
            )

        states = {}
        for i, pm in enumerate(old_p):
            paper = Paper.freeze(f, P, pm)
            for j, nm in enumerate(new_p):
                built = Installed.prepare(mount, paper, N, nm)
                s = built.settle(rates, e)
                states[i, j] = s
                G = np.vstack((paper.G, built.G))
                Y = np.hstack((np.eye(3), np.eye(3)))
                force = f.old.rw * r.actions @ rates
                force[2] -= f.old.rw * r.C * (mount.removed @ rates)
                direct = np.linalg.solve(
                    np.eye(6) - (G * f.alpha) @ Y,
                    G @ force + np.r_[np.zeros(3), e * mount.v],
                )
                assert np.allclose(direct[3:], s.n, rtol=1e-14, atol=0)
                assert np.allclose(
                    s.T, force + f.alpha * (Y @ direct), rtol=1e-14, atol=0
                )
                if (i, j) == (0, 0):
                    base = mount.settle(rates, 0.73, e)
                    for actual, reference in (
                        (s.point(q), base.point(q)),
                        (s.point(n), base.point(n)),
                        (s.projected(nc, True), base.region(nclip, True)),
                        (s.projected(pc, False), base.region(pclip, False)),
                        (s.read(wall), base.ordinary_input(w)),
                        (s.wall(w, q), base.wall(w, q)),
                    ):
                        assert np.isclose(actual, reference, rtol=2e-10, atol=0), (
                            actual,
                            reference,
                        )
                if (i, j) in ((1, 1), (1, 2), (2, 1), (2, 2)):

                    def lp(x, y, s=s, pm=pm):
                        return independent_field(s, P, pm, False, x, y)

                    def ln(x, y, s=s, nm=nm):
                        return independent_field(s, N, nm, True, x, y)

                    indirect = native_area(
                        paper_box, lambda x, y: K(w, x, y) * lp(x, y)
                    ) + triangle_area(N.poly, lambda x, y: K(w, x, y) * ln(x, y))
                    checks = (
                        (s.read(wall), indirect),
                        (s.projected(pc, False), native_area(pclip, lp)),
                        (s.projected(nc, True), triangle_area(cut(N.poly, nclip), ln)),
                        (
                            s.wall(w, q),
                            f.old.rw
                            * (r.pair.coatings[0].lamp(w, rates[:1] + (0,)) + indirect),
                        ),
                    )
                    for actual, reference in checks:
                        assert np.isclose(actual, reference, rtol=2e-10, atol=0), (
                            actual,
                            reference,
                        )
                    print(
                        "patterns, paper/new point, ordinary wall indirect, new clip",
                        i,
                        j,
                        s.point(q),
                        s.point(n),
                        s.read(wall),
                        s.projected(nc, True),
                        flush=True,
                    )
        s = states[1, 1]
        for other in (states[1, 2], states[2, 1]):
            assert other.point(q) != s.point(q) and other.projected(
                nc, True
            ) != s.projected(nc, True)

        def times(fun, *args):
            return median(timed(fun, *args)[1] for _ in range(101))

        print(
            "paper/install/material-independent light update/cached clip & wall ms",
            times(Paper.freeze, f, P, old_p[1]),
            times(Installed.prepare, mount, s.installed.paper, N, new_p[2]),
            times(s.installed.settle, rates, e),
            times(s.projected, nc, True),
            times(s.read, wall),
        )
        print(
            "new clip, paper clip, fresh wall P/N preparation ms, RSS",
            nc_time,
            pc_time,
            tP,
            tN,
            resource.getrusage(0).ru_maxrss,
        )
        print(
            "same-mean material deltas paper/new edits, on hidden point and new clip",
            [
                (v.point(q) - s.point(q), v.projected(nc, True) - s.projected(nc, True))
                for v in (states[2, 1], states[1, 2])
            ],
        )


if __name__ == "__main__":
    verify()
