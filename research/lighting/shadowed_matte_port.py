"""A postselected opaque matte polygon casts a real bulb shadow into a frozen native cavity."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from itertools import combinations_with_replacement, pairwise, product
from math import pi

import mpmath as mp
import numpy as np

from .clipped_lamp_moments import LampMoments
from .native_paper_umbra import area, inside
from .native_wall_outline import aperture, compact_edges
from .native_wall_quadratic import rectangle_field
from .ordinary_bulb_wall_patch import Coating, Frozen, density, solid
from .ordinary_paper_angular_wall import square
from .planar_gap_exchange import area2, cross, difference, guarded_view, sides
from .planar_native_umbra import arrangement
from .projected_polygon_exchange import clip
from .radial_hidden_paper import box, meet, mids
from .studio_lamp_certificate import ranges, rectangles, scene
from .two_ordinary_bulb_patches import Core, Pair
from .two_pole_height_derivatives import gram, polygon_gram


def in_polygon(poly, p):
    return all(cross(difference(b, a), difference(p, a)) >= 0 for a, b in sides(poly))


def cut(poly, b):
    for row in ((-b[0][0], 1, 0), (b[0][1], -1, 0), (-b[1][0], 0, 1), (b[1][1], 0, -1)):
        poly = clip(poly, row)
    return poly if poly and area2(poly) > 0 else ()


def certify_slab(data, W, z, h):
    slab = (*W, (z, z + h))
    bounds = [ranges(s) for s in data["sheets"]]
    for b in data["boxes"]:
        radii = [
            sum(abs(axis[i]) * w for axis, w in zip(b["axes"], b["half"]))
            for i in range(3)
        ]
        bounds.append(tuple((x - r, x + r) for x, r in zip(b["center"], radii)))
    assert all(
        any(b <= l or a >= r for (a, b), (l, r) in zip(obj, slab)) for obj in bounds
    )


@dataclass(frozen=True)
class Region:
    pair: Pair
    D: tuple
    R: tuple
    U: tuple
    H: object
    magnify: object
    C: float
    weights: np.ndarray
    actions: np.ndarray
    clipped_lamp: object = None
    profiles: tuple = ()

    @classmethod
    def compile(cls, pair, L, data, *, slot=None, receiver=None, clipped_lamp=None):
        c = pair.coatings[0]
        g = c.geom
        certify_slab(data, g.W, c.bulb.wall_z, g.gap)
        D = slot or box(("-.70", "-.612"), ("1.73", "1.78"))
        R = receiver or box(("-.609", "-.565"), ("1.73", "1.78"))
        assert not meet(D, g.P) and not meet(D, c.slot) and meet(R, g.P) == R
        H = c.bulb.position[2] - c.bulb.wall_z
        m = H / (H - g.gap)
        U = tuple(tuple(l + m * (p - l) for p in b) for b, l in zip(D, c.bulb.position))
        assert not meet(U, pair.zone) and not meet(U, square(c.o, 4 * c.d))
        if clipped_lamp is None:
            assert all(
                k == "north-wall" or s == "clear"
                for k, s in rectangles(data, U).items()
            )
        assert D[1][0] >= g.P[1][0]  # Existing macroscopic-patch passivity certificate.
        cs = tuple(
            replace(k, other_supports=(*k.other_supports, D)) for k in pair.coatings
        )
        pair = replace(pair, coatings=cs)
        max_far = max(
            sum(max((a - b) ** 2 for a, b in product(x, y)) for x, y in zip(U, s))
            for s in (R, D)
        )
        kmin = g.gap**2 / (g.gap**2 + max_far) ** 2  # omit common pi in ratios
        near = sum(
            max(lo - l, 0, l - hi) ** 2 for (lo, hi), l in zip(U, c.bulb.position)
        )
        kmax = 1 / (g.gap**2 * (1 + near / H**2) ** 2)
        C = float(Fr(7, 8) * kmin / (kmax * (area(R) + area(D))))
        V = rectangle_field(U, H)(*map(float, c.bulb.position[:2]))
        alpha3 = C * float((H / g.gap) ** 2) * V
        threshold = c.strengths[0][1]
        om = float(L.region(U))
        removed = threshold * om
        mass = threshold**2 * float(area(U))
        for rad, k in c.strengths[1:]:
            b = meet(U, square(c.o, rad))
            if b:
                removed += (k - threshold) * float(L.region(b))
                mass += (k * k - threshold**2) * float(area(b))
            threshold = k
        A = np.r_[pair.weights - [mass, 0], alpha3]
        S = np.vstack((pair.source - [[removed, 0], [0, 0]], [C * om, 0]))
        return cls(pair, D, R, U, H, m, C, A, S, clipped_lamp)

    def shadow(self, p):
        return tuple(
            l + self.magnify * (v - l)
            for v, l in zip(p, self.pair.coatings[0].bulb.position)
        )

    def g(self, p):
        return np.r_[self.pair.g(p), int(inside(self.D, p) or inside(self.R, p))]


@dataclass(frozen=True)
class Native:
    region: Region
    old: Core
    G: np.ndarray
    alpha: np.ndarray
    baseline: np.ndarray
    shadow: np.ndarray
    response: np.ndarray

    @classmethod
    def freeze(cls, region, core):
        R = region.R
        cross_entries = region.pair.views(R)
        G = np.block(
            [
                [core.G, cross_entries[:, None]],
                [cross_entries[None, :], np.array([[float(area(R))]])],
            ]
        )
        alpha = core.rw * region.weights
        D = np.eye(3) - alpha[:, None] * core.old.albedo * G
        solved = np.linalg.solve(
            D,
            np.column_stack(
                (core.rw * region.actions, [0, 0, -core.rw * region.C], np.diag(alpha))
            ),
        )
        return cls(region, core, G, alpha, solved[:, :2], solved[:, 2], solved[:, 3:])

    def add_profiles(self, profiles):
        rows = np.zeros((3, len(profiles)))
        rows[2] = [self.region.C * p.whole for p in profiles]
        region = replace(
            self.region,
            actions=np.column_stack((self.region.actions, rows)),
            profiles=(*self.region.profiles, *profiles),
        )
        columns = -self.shadow[:, None] * np.array([p.whole for p in profiles])
        return replace(
            self, region=region, baseline=np.column_stack((self.baseline, columns))
        )

    def attach(self, poly):
        c = self.region.pair.coatings[0]
        h = c.geom.gap
        if (
            len(poly) < 3
            or area2(poly) <= 0
            or any(a == b for a, b in sides(poly))
            or not all(inside(self.region.D, p) and in_polygon(poly, p) for p in poly)
        ):
            raise ValueError(
                "The new plane face must be a counterclockwise convex polygon in the open slot"
            )
        shadow = tuple(self.region.shadow(p) for p in poly)
        moments = (
            self.region.clipped_lamp.moments(shadow) if self.region.clipped_lamp else ()
        )
        omega = float(
            moments[0] if moments else solid(shadow, c.bulb.position, self.region.H)
        )
        removed = np.array(
            [omega, 0.0, *(p.action(moments) for p in self.region.profiles)]
        )
        poles = [c.o for c in self.region.pair.coatings]
        v = [guarded_view(sides(poly), p, h) for p in poles] + [float(area2(poly) / 2)]
        G = np.eye(3)
        for i, j in combinations_with_replacement(range(2), 2):
            G[i, j] = G[j, i] = polygon_gram(poles[i], poles[j], poly, h)
        G[:, 2] = G[2, :] = v
        return Mount(self, poly, shadow, omega, np.array(v), G, moments, removed)


@dataclass(frozen=True)
class Mount:
    native: Native
    poly: tuple
    shadow: tuple
    omega: float
    v: np.ndarray
    G: np.ndarray
    moments: tuple
    removed: np.ndarray

    def with_profiles(self, native):
        if native.response is not self.native.response or not self.moments:
            raise ValueError(
                "Updating these lamp profiles requires the same frozen native operator and previously prepared shadow moments"
            )
        removed = np.array(
            [self.omega, 0.0, *(p.action(self.moments) for p in native.region.profiles)]
        )
        return replace(self, native=native, removed=removed)

    def settle(self, rates, gain, emission):
        if any(x < 0 for x in rates) or not 0 <= gain <= 1 or emission < 0:
            raise ValueError("Invalid light or matte material")
        f = self.native
        T0 = f.baseline @ rates
        dark = f.shadow * (self.removed @ rates)
        n = np.linalg.solve(
            np.eye(3) - gain * self.G @ f.response,
            emission * self.v + gain * self.G @ (T0 + dark),
        )
        T = T0 + dark + f.response @ n
        return Fields(
            self,
            tuple(rates),
            gain,
            emission,
            T,
            T0,
            dark,
            n,
            f.old.old.albedo * f.G @ T + n,
        )


class DirectionalWall:
    def wall(self, w, p, change=False):
        m = self.mount
        f = m.native
        r = f.region
        j = int(inside(r.pair.zone, w))
        c = r.pair.coatings[j]
        mass = self.mass_change() if change else self.mass
        if inside(r.U, w):
            h = c.geom.gap
            l = c.bulb.position
            if p is None:
                p = tuple(a + (v - a) / r.magnify for a, v in zip(l, w))
            if not (inside(r.R, p) or inside(r.D, p)):
                return 0.0
            K = density(w, p, h)
            K_lamp = 1 / (
                pi
                * float(h) ** 2
                * (1 + float(sum((a - b) ** 2 for a, b in zip(w, l)) / r.H**2)) ** 2
            )
            covered = in_polygon(m.shadow, w)
            intensity = self.rates[0] + sum(
                a * p.value(w) for a, p in zip(self.rates[2:], r.profiles)
            )
            source = c.lamp(w, [intensity, 0])
            bulb = (
                (-source if covered else 0.0)
                if change
                else (0.0 if covered else source)
            )
            return f.old.rw * r.C * (bulb + K_lamp * mass[2]) / K
        return c.outgoing(
            w,
            p,
            0.0 if change else c.lamp(w, [self.rates[0] + j * self.rates[1], 0]),
            mass[j],
            lambda w: self.ordinary_input(w, change),
            f.old.rw,
        )


@dataclass(frozen=True)
class Fields(DirectionalWall):
    mount: Mount
    rates: tuple
    gain: float
    emission: float
    T: np.ndarray
    T0: np.ndarray
    dark: np.ndarray
    n: np.ndarray
    mass: np.ndarray

    def point(self, p, change=False):
        f = self.mount.native
        g = f.region.g(p)
        if inside(f.old.old.box, p):
            return (
                f.old.old.albedo
                * g
                @ (self.dark + f.response @ self.n if change else self.T)
            )
        if in_polygon(self.mount.poly, p):
            return self.emission + self.gain * g @ self.T
        return 0.0

    def region(self, b, new):
        m = self.mount
        f = m.native
        r = f.region
        h = r.pair.coatings[0].geom.gap
        if new:
            v = cut(m.poly, b)
            if not v:
                return 0.0
            a = float(area2(v) / 2)
            g = [guarded_view(sides(v), c.o, h) for c in r.pair.coatings] + [a]
            return self.emission * a + self.gain * (self.T @ g)
        q = meet(f.old.old.box, b)
        if not q:
            return 0.0
        active = meet(r.R, q)
        return (
            f.old.old.albedo
            * np.r_[r.pair.views(q), float(area(active)) if active else 0]
            @ self.T
        )

    def ordinary_input(self, w, change=False):
        m = self.mount
        f = m.native
        r = f.region
        h = r.pair.coatings[0].geom.gap
        VN = guarded_view(sides(m.poly), w, h)
        V_R = rectangle_field(r.R, h)(*map(float, w))
        old_field = self.dark + f.response @ self.n if change else self.T
        total = (
            self.emission * VN
            + old_field[2] * f.old.old.albedo * V_R
            + self.T[2] * self.gain * VN
        )
        for i, c in enumerate(r.pair.coatings):
            total += old_field[i] * f.old.old.albedo * gram(
                c.o, w, f.old.old.box, h
            ) + self.T[i] * self.gain * polygon_gram(c.o, w, m.poly, h)
        return total

    def mass_change(self):
        f = self.mount.native
        return f.old.old.albedo * f.G @ (self.dark + f.response @ self.n) + self.n


def verify():
    import resource
    from statistics import median

    from flint import ctx
    from scipy.integrate import dblquad

    from .native_angular_strength import timed

    def poly(coords):
        return tuple(tuple(map(Fr, p)) for p in coords)

    def triangle_integral(vertices, func):
        p, q, r = np.array(vertices, float)
        x, y = q - p, r - p
        J = abs(x[0] * y[1] - x[1] * y[0])

        def fun(v, u):
            return J * func(p + u * x + v * y)

        return dblquad(fun, 0, 1, 0, lambda u: 1 - u, epsabs=5e-15)[0]

    data = scene()
    with mp.workdps(55), ctx.workprec(270):
        geom = arrangement["native_aperture"]()
        prep = aperture(geom)
        L = LampMoments.compile(compact_edges(prepared=prep), data)
        old = Coating.compile(data, geom, prep, L)
        pair = Pair.add(
            old,
            data,
            L,
            o=(Fr(1), Fr(".57")),
            half_width=Fr(".155"),
            patch_half_width=Fr(".09"),
        )
        region, tm = timed(Region.compile, pair, L, data)
        poles = [o.o for o in pair.coatings]
        print(
            "port certified geometry and old source edit ms, C, geo return, source",
            tm,
            region.C,
            region.weights,
            region.actions,
            flush=True,
        )
        triangle = poly((("-.686", "1.739"), ("-.627", "1.750"), ("-.664", "1.773")))
        shapes = (
            triangle,
            tuple((x + Fr(".007"), y - Fr(".004")) for x, y in triangle),
            poly(
                (
                    ("-.683", "1.737"),
                    ("-.635", "1.737"),
                    ("-.624", "1.758"),
                    ("-.670", "1.770"),
                )
            ),
        )
        q = mids(region.R)
        pclip = box(("-.672", "-.638"), ("1.746", "1.764"))
        for j in range(3):
            previous = Core.update(Frozen.compile(old, j), pair)
            f, freeze = timed(Native.freeze, region, previous)
            assert np.linalg.matrix_rank(f.G) == 3
            old_gain = f.old.old.albedo
            for i, shape in enumerate(shapes):
                mount, install = timed(f.attach, shape)
                center = tuple(sum(row) / len(row) for row in zip(*shape))
                assert in_polygon(shape, center)
                if j == 0:
                    s0 = mount.shadow
                    lamp = np.array(old.bulb.position[:2], float)
                    H = float(region.H)
                    om = sum(
                        triangle_integral(
                            (s0[0], u, v),
                            lambda w, H=H, lamp=lamp: (
                                H / (H**2 + sum((w - lamp) ** 2)) ** 1.5
                            ),
                        )
                        for u, v in pairwise(s0[1:])
                    )
                    assert np.isclose(om, mount.omega, rtol=1e-13, atol=0)
                    for k, l in ((0, 0), (0, 1), (1, 1)):

                        def integrand(w, k=k, l=l):
                            h = float(old.geom.gap)

                            def kernel(p):
                                return (
                                    h
                                    * h
                                    / (
                                        pi
                                        * (h * h + sum((w - np.array(p, float)) ** 2))
                                        ** 2
                                    )
                                )

                            return kernel(poles[k]) * kernel(poles[l])

                        ref = sum(
                            triangle_integral((shape[0], u, v), integrand)
                            for u, v in pairwise(shape[1:])
                        )
                        assert np.isclose(ref, mount.G[k, l], rtol=3e-14)
                for gain, (rates, e) in product(
                    (0.0, 0.35, 0.73),
                    (([float(data["rgb"][j]), 0], 0.0), ([11.0, 9.0], 0.015)),
                ):
                    state = mount.settle(rates, gain, e)
                    physical = f.old.rw * region.actions @ rates
                    physical[2] -= f.old.rw * region.C * mount.omega * rates[0]
                    G = np.vstack((old_gain * f.G, gain * mount.G))
                    Y = np.hstack((np.eye(3), np.eye(3)))
                    direct = np.linalg.solve(
                        np.eye(6) - (G * f.alpha) @ Y,
                        G @ physical + np.r_[np.zeros(3), e * mount.v],
                    )
                    assert np.allclose(Y @ direct, state.mass, rtol=6e-15, atol=1e-23)
                    assert np.allclose(direct[3:], state.n, rtol=6e-15, atol=1e-23)
                    solved = physical + f.alpha * (Y @ direct)
                    assert np.isclose(
                        state.point(q), old_gain * (region.g(q) @ solved), rtol=5e-15
                    )
                    if j == 0 and gain == 0.73 and not e:
                        shadow_loss = old_gain * region.g(q) @ state.dark
                        returned = old_gain * region.g(q) @ (f.response @ state.n)
                        assert shadow_loss < 0 < returned
                        darkwall = region.shadow(center)
                        wall = state.wall(darkwall, q)
                        assert wall > 0 and state.wall(darkwall, q, True) < 0
                        oldmass = old_gain * f.G @ state.T0
                        h = old.geom.gap
                        lamp_pos = old.bulb.position
                        kl = 1 / (
                            pi
                            * float(h) ** 2
                            * (
                                1
                                + float(
                                    sum(
                                        (x - y) ** 2 for x, y in zip(darkwall, lamp_pos)
                                    )
                                    / region.H**2
                                )
                            )
                            ** 2
                        )
                        before = (
                            f.old.rw
                            * region.C
                            * (old.lamp(darkwall, rates) + kl * oldmass[2])
                            / density(darkwall, q, h)
                        )
                        assert np.isclose(
                            wall - before, state.wall(darkwall, q, True), rtol=2e-14
                        )
                        print(
                            "shape omega, hidden / shadow / return / net, new point, clip, wall before/after, install ms",
                            i,
                            mount.omega,
                            state.point(q),
                            shadow_loss,
                            returned,
                            state.point(q, True),
                            state.point(center),
                            state.region(pclip, True),
                            before,
                            wall,
                            install,
                            flush=True,
                        )
                        if i == 0:
                            A = tuple(z - old.d * v / 2 for z, v in zip(old.o, old.v))
                            native, nt = timed(state.wall, A, q)
                            V = timed(state.wall, A, q, True)[0]
                            before = f.old.rw * (
                                old.lamp(A, rates)
                                + old_gain
                                * (
                                    sum(
                                        t * gram(k, A, old.geom.P, h)
                                        for k, t in zip(poles, state.T0)
                                    )
                                    + state.T0[2]
                                    * rectangle_field(region.R, h)(*map(float, A))
                                )
                            )
                            assert np.isclose(
                                native - before, V, rtol=5e-12, atol=1e-16
                            )
                            print(
                                "native patch read/change/ms, freeze, update and fresh clip ms",
                                native,
                                V,
                                nt,
                                freeze,
                                median(
                                    timed(mount.settle, rates, gain, e)[1]
                                    for _ in range(201)
                                ),
                                median(
                                    timed(state.region, pclip, True)[1]
                                    for _ in range(41)
                                ),
                                flush=True,
                            )
        print(
            "fresh systems and peak RSS",
            54,
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
