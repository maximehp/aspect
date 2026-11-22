"""Pointwise sharp passive rank-one mixing on a finite footprint in the real artwork cavity."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import pairwise
from math import sqrt

import numpy as np

from .native_paper_umbra import inside
from .ordinary_bulb_wall_patch import density, solid
from .planar_gap_exchange import area2, guarded_view, sides
from .polynomial_wall_carrier import State, distance_boxes
from .projected_polygon_exchange import clip, halfplanes
from .rectangle_lamp_program import rectangle
from .shadowed_matte_port import in_polygon


def intersect(first, second):
    for n, b in halfplanes(second):
        first = clip(first, (b, -n[0], -n[1]))
    return first if len(first) >= 3 and area2(first) > 0 else ()


def farthest(polygon, vertices, q):
    for u in vertices:
        if q != u:
            # |w-q|² >= |w-u|²
            line = (
                sum(x * x - y * y for x, y in zip(q, u)),
                2 * (u[0] - q[0]),
                2 * (u[1] - q[1]),
            )
            polygon = clip(polygon, line)
    return polygon if len(polygon) >= 3 and area2(polygon) > 0 else ()


@dataclass(frozen=True)
class Mixing:
    polygon: tuple
    near: tuple
    gain: float
    admitted: float
    diameter_bound: float
    cells: int

    @classmethod
    def compile(cls, native, poly):
        c = native.region.pair.coatings[1]
        h = native.cert.h
        bounds = tuple((min(xs), max(xs)) for xs in zip(*poly))
        near = tuple((l - 6 * h, r + 6 * h) for l, r in bounds)
        # Baseline native-row usage for a direction into this footprint.
        k = h * h / (8 * distance_boxes(near, bounds, h, True) ** 2)
        G0 = (native.cert.P[0][1] - native.cert.P[0][0]) * (
            native.cert.P[1][1] - native.cert.P[1][0]
        )
        from .native_paper_umbra import area

        G0 = Fr(5, 4) * (G0 + area(native.cert.D))
        if native.a * G0 + native.b * native.beta > k / 16:
            near = None
        patch = tuple(
            tuple(z + c.d * (s * u + t * v) for z, u, v in zip(c.o, c.u, c.v))
            for s, t in ((-1, -1), (1, -1), (1, 1), (-1, 1))
        )
        domains = (
            (rectangle(c.geom.W), 1),
            (patch, -1),
            (rectangle(native.region.U), -1),
        )
        adm = 0.0
        count = 0
        for q in poly:
            for domain, sign in domains:
                v = farthest(domain, poly, q)
                if not v:
                    continue
                count += 1
                adm += sign * 0.25 * guarded_view(sides(v), q, h)
                if near:
                    extra = intersect(v, rectangle(near))
                    if extra:
                        count += 1
                        adm += (
                            sign * (15 / 16 - 1 / 4) * guarded_view(sides(extra), q, h)
                        )
        d2 = max(sum((x - y) ** 2 for x, y in zip(p, q)) for p in poly for q in poly)
        bound = 1 - 1 / sqrt(1 + float(4 * h * h / d2))
        assert 0 < adm <= bound
        return cls(
            poly, near, native.rw * adm / float(area2(poly) / 2), adm, bound, count
        )

    def strength(self, w, h):
        q = max(self.polygon, key=lambda p: sum((x - y) ** 2 for x, y in zip(w, p)))
        budget = 15 / 16 if self.near and inside(self.near, w) else 1 / 4
        return budget * density(w, q, h) / float(area2(self.polygon) / 2)


@dataclass(frozen=True)
class NativeMix:
    base: object
    paper: Mixing
    remote: Mixing
    self_gain: np.ndarray
    baseline: np.ndarray
    loss: np.ndarray
    response: np.ndarray
    to_mount: np.ndarray
    mount_response: np.ndarray

    @classmethod
    def freeze(cls, base):
        p = Mixing.compile(base, rectangle(base.region.R))
        n = Mixing.compile(base, rectangle(base.region.D))
        P = base.alpha + np.array([0, 0, p.gain])
        G = base.rp * base.paper.G
        s = np.linalg.solve(
            np.eye(3) - P[:, None] * G,
            np.column_stack(
                (base.actions, [0, 0, -base.rw * base.region.C], np.diag(base.alpha))
            ),
        )
        V = s[:, -3:]
        C = base.alpha[:, None] * G
        W = C @ V + np.diag(base.alpha + [0, 0, n.gain])
        return cls(base, p, n, P, s[:, :3], s[:, 3], V, C, W)

    def install(self, poly, gain):
        m = self.base.install(poly)
        return Material.prepare(self, m, gain)


@dataclass(frozen=True)
class Material:
    mix: NativeMix
    mount: object
    gain: float
    solved: np.ndarray

    @classmethod
    def prepare(cls, mix, mount, gain):
        if not 0 <= gain <= 1:
            raise ValueError("Invalid diffuse reflectance")
        G = gain * mount.face.G
        s = np.linalg.solve(
            np.eye(3) - G @ mix.mount_response, np.column_stack((G, mount.face.v))
        )
        return cls(mix, mount, gain, s)

    def settle(self, rates, emission):
        if emission < 0 or any(v < 0 for v in rates):
            raise ValueError("Invalid light")
        m, b = self.mix, self.mix.base
        removed = self.mount.omega * (rates[0] + rates[2])
        d = b.actions @ rates - np.array([0, 0, b.rw * b.region.C * removed])
        P = m.baseline @ rates + m.loss * removed
        N = d + m.to_mount @ P
        n = self.solved[:, :3] @ N + self.solved[:, 3] * emission
        TP = P + m.response @ n
        TN = N + m.mount_response @ n
        p = b.rp * b.paper.G @ TP
        return Fields(self.mount, rates, self.gain, emission, TP, p + n, TN, p, n, m)


@dataclass(frozen=True)
class Fields(State):
    TN: np.ndarray
    p_mass: np.ndarray
    n_mass: np.ndarray
    mix: NativeMix

    def point(self, p):
        f = self.mount.native
        if inside(f.cert.P, p):
            return f.rp * f.paper.g(p) @ self.T
        if in_polygon(self.mount.face.poly, p):
            return self.emission + self.gain * self.mount.face.g(p) @ self.TN
        return 0.0

    def ordinary(self, w):
        f, N = self.mount.native, self.mount.face
        return (
            f.rp * f.paper.wall(w) @ self.T
            + self.gain * N.wall(w) @ self.TN
            + self.emission * guarded_view(sides(N.poly), w, N.h)
        )

    def wall(self, w, p):
        f = self.mount.native
        value = super().wall(w, p)
        r = f.region
        if p is None:
            p = tuple(
                x + (z - x) / r.magnify
                for x, z in zip(r.pair.coatings[1].bulb.position, w)
            )
        if inside(r.U, w) or r.pair.coatings[1].label(w) != "outside":
            return value
        for layer, mass in (
            (self.mix.paper, self.p_mass[2]),
            (self.mix.remote, self.n_mass[2]),
        ):
            if in_polygon(layer.polygon, p):
                return value + f.rw * layer.strength(w, f.cert.h) * mass / density(
                    w, p, f.cert.h
                )
        return value


def independent(layer, f):
    """Integrate the actual farthest-distance law in physical coordinates for a rectangle."""
    from scipy.integrate import quad

    c = f.region.pair.coatings[1]
    h = float(f.cert.h)
    F = np.array(layer.polygon, float)
    mid = (F.min(axis=0) + F.max(axis=0)) / 2
    target = np.array(
        [
            [float(z + c.d * (s * u + t * v)) for z, u, v in zip(c.o, c.u, c.v)]
            for s, t in ((-1, -1), (1, -1), (1, 1), (-1, 1))
        ]
    )

    def region(poly):
        pts = np.array(poly, float)
        knots = {x for x in pts[:, 0]}
        knots.update([mid[0], *(map(float, layer.near[0]) if layer.near else [])])
        knots = sorted(x for x in knots if min(pts[:, 0]) <= x <= max(pts[:, 0]))

        def integral(x):
            yy = [
                a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0])
                for a, b in zip(pts, np.roll(pts, -1, axis=0))
                if min(a[0], b[0]) < x < max(a[0], b[0])
            ]
            if len(yy) != 2:
                return 0.0
            l, r = sorted(yy)
            knots = sorted(
                {
                    l,
                    r,
                    *(
                        v
                        for v in [
                            mid[1],
                            *(map(float, layer.near[1]) if layer.near else []),
                        ]
                        if l < v < r
                    ),
                }
            )

            def line(y):
                q = np.array([x, y])
                d = max(np.einsum("ij,ij->i", F - q, F - q))
                near = layer.near and all(
                    float(a) <= z <= float(b) for z, (a, b) in zip(q, layer.near)
                )
                return (15 / 16 if near else 1 / 4) * h * h / (np.pi * (h * h + d) ** 2)

            return sum(quad(line, a, b, epsabs=1e-12)[0] for a, b in pairwise(knots))

        return sum(quad(integral, a, b, epsabs=2e-12)[0] for a, b in pairwise(knots))

    return region(rectangle(c.geom.W)) - region(target) - region(rectangle(f.region.U))


def verify():
    import resource
    from statistics import median

    import mpmath as mp
    from flint import ctx

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .polynomial_wall_carrier import Native
    from .radial_hidden_paper import mids

    with mp.workdps(55), ctx.workprec(295):
        S, _, r, triangle = fixture_geometry()
        base = Native.freeze(r, S)
        mix, ms = timed(NativeMix.freeze, base)
        for layer in (mix.paper, mix.remote):
            ref = independent(layer, base)
            assert np.isclose(layer.admitted, ref, rtol=5e-11, atol=0), (
                layer.admitted,
                ref,
            )
            print(
                "support, admitted/infinite-plane diameter ceiling, uniform local red fraction, geometry cells",
                float(area2(layer.polygon) / 2),
                layer.admitted,
                layer.diameter_bound,
                base.rp * base.rw * layer.admitted,
                layer.cells,
                flush=True,
            )
        wide = Mixing.compile(base, rectangle(base.cert.P))
        print(
            "whole paper admitted/diameter ceiling, new geometric rows and native refreeze ms",
            wide.admitted,
            wide.diameter_bound,
            ms,
            flush=True,
        )

        def newpoint(x, y):
            return tuple(l + (h - l) * Fr(t) for (l, h), t in zip(r.D, (x, y)))

        quad = tuple(
            newpoint(x, y)
            for x, y in ((".07", ".07"), (".94", ".13"), (".83", ".94"), (".13", ".88"))
        )
        c = r.pair.coatings[1]

        def at(u, v):
            return tuple(
                z + c.d * (Fr(u) * i + Fr(v) * j) for z, i, j in zip(c.o, c.u, c.v)
            )

        crop = tuple(
            at(u, v)
            for u, v in (
                ("-.6", "-.8"),
                (".6", "-.67"),
                (".3", "-.15"),
                ("-.4", "-.24"),
            )
        )
        p, _ = base.paper.camera(crop)
        omega = float(solid(crop, c.bulb.position, r.H))
        q = mids(r.R)
        for poly in (triangle, quad):
            mat, tm = timed(mix.install, poly, 0.73)
            n, vn = mat.mount.face.camera(crop)
            n_ref, v_ref = mat.mount.face.camera(crop, True)
            p_ref, _ = base.paper.camera(crop, True)
            w = at("0", "-.5")
            drive = []
            for rates, e in (
                ((1.0, 0.0, 0.0), 0.0),
                ((0.0, 1.0, 0.0), 0.0),
                ((0.0, 0.0, 1.0), 0.0),
                ((0.0, 0.0, 0.0), 1.0),
                ((30.0, 9.0, 0.0), 0.0),
            ):
                s = mat.settle(rates, e)
                force = base.actions @ rates
                force[2] -= base.rw * r.C * mat.mount.omega * (rates[0] + rates[2])
                PP, PN, NN = map(
                    np.diag,
                    (mix.self_gain, base.alpha, base.alpha + [0, 0, mix.remote.gain]),
                )
                transport = np.block([[PP, PN], [PN, NN]])
                Gram = np.block(
                    [
                        [base.rp * base.paper.G, np.zeros((3, 3))],
                        [np.zeros((3, 3)), mat.gain * mat.mount.face.G],
                    ]
                )
                direct = np.linalg.solve(
                    np.eye(6) - Gram @ transport,
                    Gram @ np.tile(force, 2) + np.r_[np.zeros(3), e * mat.mount.face.v],
                )
                incident = np.tile(force, 2) + transport @ direct
                assert np.allclose(
                    direct, np.r_[s.p_mass, s.n_mass], rtol=1e-14, atol=0
                )
                assert np.allclose(incident, np.r_[s.T, s.TN], rtol=1e-14, atol=0)
                drive.append([*s.T, s.TN[2]])
                indirect = base.rw * (base.rp * p @ s.T + mat.gain * n @ s.TN + e * vn)
                check = base.rw * (
                    base.rp * p_ref @ incident[:3]
                    + mat.gain * n_ref @ incident[3:]
                    + e * v_ref
                )
                assert np.isclose(indirect, check, rtol=3e-9, atol=0)
                if rates[0] == 30:
                    old = mat.mount.settle(rates, 0.73, e)
                    vals = np.linalg.eigvals(Gram @ transport)
                    print(
                        "mounted area/time, leading feedback, hidden red before/after, installation mass red, camera total/indirect, ordinary point",
                        float(area2(poly) / 2),
                        tm,
                        max(vals.real),
                        old.point(q),
                        s.point(q),
                        s.n_mass[2],
                        base.rw * (rates[0] + rates[1]) * omega + indirect,
                        indirect,
                        s.wall(w, q),
                        flush=True,
                    )
            assert np.linalg.matrix_rank(np.array(drive[:4])) == 4
            print(
                "four-source incident rank; cached new light & material edit ms",
                4,
                median(timed(mat.settle, (30.0, 9.0, 0.0), 0.0)[1] for _ in range(101)),
                median(
                    timed(Material.prepare, mix, mat.mount, 0.4)[1] for _ in range(101)
                ),
            )
        print("process RSS", resource.getrusage(0).ru_maxrss)


if __name__ == "__main__":
    verify()
