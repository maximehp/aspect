"""An illuminated ordinary wall patch plus the entire native matte paper under the real bulb."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import pi

import mpmath as mp
import numpy as np

from .clipped_lamp_moments import LampMoments
from .compensated_native_patch import radial
from .disk_return_moments import val
from .native_paper_umbra import area, inside
from .native_wall_outline import aperture, compact_edges
from .native_wall_quadratic import Pair, rectangle_field
from .ordinary_paper_angular_wall import Bulb, square
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, meet, mids
from .studio_lamp_certificate import rectangles, scene
from .two_pole_height_derivatives import gram


def dot(p, q):
    return sum(a * b for a, b in zip(p, q))


def density(w, p, h):
    return float(h * h / (h * h + sum((a - b) ** 2 for a, b in zip(w, p))) ** 2) / pi


def solid(vertices, lamp, H):
    """Solid angle of an oriented plane polygon in the upper hemisphere."""
    points = [mp.mpc(*[val(a - b) for a, b in zip(p, lamp)]) for p in vertices]
    height = val(H)

    def angle(a, b):
        cross = a.conjugate() * b
        return 2 * mp.atan2(
            cross.imag,
            (height + mp.hypot(height, abs(a))) * (height + mp.hypot(height, abs(b)))
            + cross.real,
        )

    return sum(angle(p, q) for p, q in zip(points, points[1:] + points[:1]))


@dataclass(frozen=True)
class Coating:
    geom: Pair
    bulb: Bulb
    slot: tuple
    o: tuple
    u: tuple
    v: tuple
    d: object
    volume: object
    strengths: tuple
    effective: float
    lamp_actions: np.ndarray
    edit: tuple
    native_factor: float
    source_factor: float
    escape_budget: object
    other_supports: tuple = ()

    @classmethod
    def compile(cls, data, geom, prep, L):
        g = Pair.compile(data)
        bulb = Bulb.compile(data, geom, prep[0])
        slot = box(("-.655", "-.613"), ("2.025", "2.065"))
        H = bulb.position[2] - bulb.wall_z
        magnify = H / (H - g.gap)
        shadow = tuple(
            tuple(l + magnify * (z - l) for z in pair)
            for l, pair in zip(bulb.position, slot)
        )
        assert rectangles(data, shadow)["window-above"] == "blocked"
        return cls.local(data, L, g, bulb, slot, (Fr("-.597"), Fr("1.86")), g.W)

    @classmethod
    def local(cls, data, L, g, bulb, slot, o, domain, *, patch_half_width=None):
        H = bulb.position[2] - bulb.wall_z
        if meet(domain, g.W) != domain:
            raise ValueError("The coating must fit the finite wall")
        axis = tuple(a - b for a, b in zip(o, bulb.position))
        u = tuple(q / max(map(abs, axis)) for q in axis)
        v = (-u[1], u[0])
        d = g.gap / 26 if patch_half_width is None else patch_half_width
        if patch_half_width is None:
            assert 2 * d * d * dot(u, u) < (g.gap / 16) ** 2
        if not d > 0:
            raise ValueError("The ordinary patch needs positive area")

        def corners(a, b):
            return [
                tuple(z + s * i + t * j for z, i, j in zip(o, u, v))
                for s, t in ((-d, a), (d, a), (d, b), (-d, b))
            ]

        A = corners(-d, 0)
        B = corners(0, d)
        bounds = tuple((min(x), max(x)) for x in zip(*(A + B)))
        assert all(
            k == "north-wall" or st == "clear"
            for k, st in rectangles(data, bounds).items()
        )
        assert meet(domain, bounds) == bounds
        patch = 2 * d * d * dot(u, u)
        omega = solid(A, bulb.position, H)
        assert abs(omega - solid(B, bulb.position, H)) < mp.eps * 100
        edit = box(("-.3", "2.5"), (".04", ".4"))
        assert not meet(bounds, edit)
        assert all(
            k == "north-wall" or st == "clear"
            for k, st in rectangles(data, edit).items()
        )
        far = sum(max((q - a) ** 2 for q in w) for a, w in zip(o, domain))

        def lower(squared):
            t = mp.sqrt(val(squared)) / (2 * val(g.gap))
            return (mp.hypot(1, t) + t) ** -4

        radii = []
        r = g.gap / 2
        while 2 * r * r < far:
            radii.append(r)
            r *= Fr(5, 4)
        source_factor, native_factor, budget = Fr(5, 4), Fr(3, 2), None
        if patch_half_width is None:
            outer = lower(far)
        else:
            # Both native supports are above this horizontal line. Its unbounded
            # half-plane gives a certified upper bound on the native cosine mass.
            R = min(g.P[1][0], slot[1][0]) - o[1]
            assert R > 0
            unit = Fr(3, 2)
            epsilon = d * (unit + 2 * dot(u, u) / unit) / (2 * R)
            assert 0 <= epsilon < 1
            U = (1 - epsilon) ** -4
            low = (1 + epsilon) ** -4
            source_factor, native_factor, budget = U, U**2, Fr(1, 256)
            G = g.gap**2 / (4 * R**2)
            assert (native_factor * G + source_factor * budget) / low < 1
            assert source_factor * G + budget < 1
            # L1 distance gives an upper bound on the displacement anywhere
            # in this finite rectangular coating. The resulting base is constant.
            displacement = sum(
                max(abs(x - a) for x in interval) for interval, a in zip(domain, o)
            )
            outer = val((1 + displacement / R) ** -4)
            radii = []
        levels = [(None, outer)]
        old = outer
        sqmass = outer**2 * val(area(domain))
        q = meet(edit, domain)
        actions = [
            outer * L.region(domain),
            outer * solid_rect(q, bulb.position, H) if q else 0.0,
        ]
        for r in reversed(radii):
            level = lower(2 * r * r)
            clipped = meet(domain, square(o, r))
            sqmass += (level**2 - old**2) * val(area(clipped))
            actions[0] += (level - old) * L.region(clipped)
            q = meet(edit, clipped)
            if q:
                actions[1] += (level - old) * solid_rect(q, bulb.position, H)
            levels.append((r, level))
            old = level
        if radii:
            assert meet(square(o, radii[0]), bounds) == bounds
        # The angular material on the two actual patches replaces the common outer law.
        sqmass += (val(native_factor) - 2 * old**2) * val(patch)
        actions[0] += (val(source_factor) - 2 * old) * omega
        return cls(
            g,
            bulb,
            slot,
            o,
            u,
            v,
            d,
            patch,
            tuple((r, float(level)) for r, level in levels),
            float(sqmass),
            np.array(actions, float),
            edit,
            float(native_factor),
            float(source_factor),
            budget,
        )

    def label(self, w):
        z = tuple(a - b for a, b in zip(w, self.o))
        U = dot(self.u, z) / dot(self.u, self.u)
        V = dot(self.v, z) / dot(self.u, self.u)
        if abs(U) <= self.d and abs(V) <= self.d:
            return "ordinary" if V <= 0 else "companion"
        return "outside"

    def mate(self, w):
        z = tuple(a - b for a, b in zip(w, self.o))
        t = 2 * dot(self.v, z) / dot(self.v, self.v)
        return tuple(a - t * b for a, b in zip(w, self.v))

    def weight(self, w):
        r = max(abs(x - y) for x, y in zip(self.o, w))
        return next(v for d, v in reversed(self.strengths) if d is None or r <= d)

    def lamp(self, w, rates):
        if not self.bulb.lit(w):
            return 0.0
        H = self.bulb.position[2] - self.bulb.wall_z
        rr = H * H + sum((a - b) ** 2 for a, b in zip(w, self.bulb.position))
        return (
            (rates[0] + rates[1] * inside(self.edit, w)) * float(H) / float(rr) ** 1.5
        )

    def brdf(self, w, p, q):
        # None denotes any escaping ray outside the native/reserved directions.
        layer = self.label(w)
        if layer == "ordinary" or (p is None and q is None):
            return 1.0
        both = p is not None and q is not None
        pts = [x for x in (p, q) if x is not None]
        g = np.prod([density(self.o, x, self.geom.gap) for x in pts])
        K = np.prod([density(w, x, self.geom.gap) for x in pts])
        if layer == "outside":
            return self.weight(w) ** len(pts) * g / K
        mate = self.mate(w)
        base = np.prod([density(mate, x, self.geom.gap) for x in pts])
        return ((self.native_factor if both else self.source_factor) * g - base) / K

    def outgoing(self, w, p, lamp, mass, ordinary_input, rw):
        layer = self.label(w)
        if p is not None and not any(
            inside(s, p) for s in (self.geom.P, self.slot, *self.other_supports)
        ):
            if self.escape_budget is not None and layer == "companion":
                h = self.geom.gap
                H = self.bulb.position[2] - self.bulb.wall_z
                difference = sum(
                    ((q - a) / h - (l - a) / H) ** 2
                    for q, a, l in zip(p, w, self.bulb.position)
                )
                if difference > self.escape_budget:
                    return 0.0
            p = None
        if layer == "ordinary":
            return rw * (lamp + ordinary_input(w))
        if layer == "companion":
            a = self.mate(w)
            other = ordinary_input(a)
            if p is None:
                return rw * (lamp + self.source_factor * mass - other)
            h = self.geom.gap
            return rw * (
                self.brdf(w, None, p) * lamp
                + (
                    self.native_factor * density(self.o, p, h) * mass
                    - density(a, p, h) * other
                )
                / density(w, p, h)
            )
        b = self.weight(w)
        if p is None:
            return rw * (lamp + b * mass)
        return rw * (lamp + b * mass) * self.brdf(w, None, p)


def solid_rect(b, lamp, H):
    (a, c), (l, r) = b
    return solid([(a, l), (c, l), (c, r), (a, r)], lamp, H)


@dataclass(frozen=True)
class Face:
    box: tuple
    albedo: float
    view: float
    gram: float

    @classmethod
    def compile(cls, coating, box, albedo):
        h = coating.geom.gap
        o = coating.o
        return cls(
            box,
            albedo,
            rectangle_field(box, h)(*map(float, o)),
            float(val(h) ** 4 * radial(4, box, o, h) / mp.pi**2),
        )


@dataclass(frozen=True)
class Frozen:
    coating: Coating
    native: Face
    rw: float
    alpha: float
    old_response: float

    @classmethod
    def compile(cls, coating, j):
        g = coating.geom
        old = Face.compile(coating, g.P, float(g.paper_rgb[j]))
        rw = float(g.wall_rgb[j])
        alpha = rw * coating.effective
        return cls(coating, old, rw, alpha, 1 / (1 - alpha * old.albedo * old.gram))

    def attach(self, b, albedo):
        if meet(b, self.coating.slot) != b or not 0 <= albedo <= 1:
            raise ValueError("The matte cell must fit the optical slot and be passive")
        return Face.compile(self.coating, b, albedo)

    def settle(self, face, rates, gain, emission):
        if not 0 <= gain <= 1 or emission < 0 or any(q < 0 for q in rates):
            raise ValueError("Nonpassive source or gain")
        T0 = self.old_response * self.rw * (self.coating.lamp_actions @ rates)
        v = self.alpha * self.old_response
        D = gain * face.albedo * face.gram
        n = (emission * face.view + D * T0) / (1 - v * D)
        T = T0 + v * n
        return Fields(
            self,
            face,
            tuple(rates),
            gain * face.albedo,
            emission,
            T,
            self.native.albedo * self.native.gram * T + n,
            T0,
        )


@dataclass(frozen=True)
class Fields:
    frozen: Frozen
    face: Face
    rates: tuple
    gain: float
    emission: float
    T: float
    m: float
    T0: float

    def read(self, p):
        f = self.frozen
        c = f.coating
        g = density(c.o, p, c.geom.gap)
        if inside(f.native.box, p):
            return f.native.albedo * self.T * g
        if inside(self.face.box, p):
            return self.emission + self.gain * self.T * g
        return 0.0

    def region(self, b, mounted):
        f = self.frozen
        c = f.coating
        rect = meet(self.face.box if mounted else f.native.box, b)
        if not rect:
            return 0.0
        v = rectangle_field(rect, c.geom.gap)(*map(float, c.o))
        return (self.emission * float(area(rect)) if mounted else 0) + (
            self.gain if mounted else f.native.albedo
        ) * self.T * v

    def ordinary_input(self, w):
        f = self.frozen
        c = f.coating
        h = c.geom.gap
        return self.T * (
            f.native.albedo * gram(w, c.o, f.native.box, h)
            + self.gain * gram(w, c.o, self.face.box, h)
        ) + self.emission * rectangle_field(self.face.box, h)(*map(float, w))

    def wall(self, w, p):
        # Supply the wall ray's intersection with the supporting plane. Points outside
        # the fixed native paper and slot correspond to ordinary escaping directions.
        f = self.frozen
        c = f.coating
        lamp = c.lamp(w, self.rates)
        return c.outgoing(w, p, lamp, self.m, self.ordinary_input, f.rw)


def verify():
    import resource
    from statistics import median
    from types import SimpleNamespace

    from flint import ctx
    from scipy.integrate import quad

    from .native_angular_strength import area_reference, timed

    data = scene()
    with ctx.workprec(270), mp.workdps(55):
        geom, t0 = timed(arrangement["native_aperture"])
        prep, t1 = timed(aperture, geom)
        L, t2 = timed(LampMoments.compile, compact_edges(prepared=prep), data)
        c, t3 = timed(Coating.compile, data, geom, prep, L)
        # Independent projected-area computation of the fixed wall source, including
        # the paired fully lit patches in physical area coordinates.
        levels = c.strengths
        bands = tuple(
            (r, y - z) for (r, y), (_, z) in zip(levels[:0:-1], levels[-2::-1])
        )
        model = SimpleNamespace(lamp=(L,), base=levels[0][1], bands=bands)
        native = area_reference(prep, model, c.o, True)
        H = float(c.bulb.position[2] - c.bulb.wall_z)

        def lamp_unit(v, u):
            w = [
                float(z) + u * float(a) + v * float(b) for z, a, b in zip(c.o, c.u, c.v)
            ]
            return (
                H
                / (H**2 + sum((x - float(y)) ** 2 for x, y in zip(w, c.bulb.position)))
                ** 1.5
            )

        d = float(c.d)
        single = (
            float(dot(c.u, c.u))
            * quad(lambda u: quad(lamp_unit, -d, 0, args=(u,))[0], -d, d)[0]
        )
        assert np.isclose(
            c.lamp_actions[0], native + (1.25 - 2 * levels[-1][1]) * single, rtol=2e-11
        )
        A = tuple(z - c.d * n / 2 for z, n in zip(c.o, c.v))
        B = c.mate(A)
        assert c.label(A) == "ordinary" and c.label(B) == "companion"
        P = c.geom.P
        pts = [
            tuple(map(Fr, p))
            for p in (("-.597", "1.885"), (".25", "1.94"), ("1", "1.05"))
        ]
        checks = 0
        for p, q in product([None, c.o, *pts, mids(c.slot)], repeat=2):
            for w in (A, B, mids(c.geom.W), mids(c.slot)):
                assert 0 <= c.brdf(w, p, q) <= 1 + 1e-14
                assert c.brdf(w, p, q) == c.brdf(w, q, p)
        print(
            "native patch mm², physical square bands, equivalent area, source actions",
            float(c.volume) * 1e6,
            len(levels) - 1,
            c.effective,
            c.lamp_actions,
            flush=True,
        )
        print(
            "geometry, outline, elliptic preparation, physical source/return compilation ms",
            t0,
            t1,
            t2,
            t3,
            flush=True,
        )
        for j in range(3):
            f, ft = timed(Frozen.compile, c, j)
            for b in (
                box(("-.652", "-.625"), ("2.028", "2.055")),
                box(("-.639", "-.618"), ("2.032", "2.058")),
            ):
                N, install = timed(f.attach, b, 0.87)
                point = mids(b)
                clip = tuple(((a + t) / 2, (h + t) / 2) for (a, h), t in zip(b, point))
                for gain, (rates, e) in product(
                    (0.35, 0.73),
                    (([float(data["rgb"][j]), 0.0], 0.0), ([11.0, 9.0], 0.015)),
                ):
                    s = f.settle(N, rates, gain, e)
                    supply = f.rw * (c.lamp_actions @ rates)
                    D = np.array(
                        [f.native.albedo * f.native.gram, gain * N.albedo * N.gram]
                    )
                    # Two separate face masses, from their original continuous balances.
                    direct = np.linalg.solve(
                        np.eye(2) - f.alpha * D[:, None] * np.ones((1, 2)),
                        D * supply + [0.0, e * N.view],
                    )
                    assert np.isclose(sum(direct), s.m, rtol=4e-15)
                    assert np.isclose(s.T, supply + f.alpha * sum(direct), rtol=4e-15)
                    if j == 0 and gain == 0.73 and not e:
                        na, ms = timed(s.wall, A, c.o)
                        nb, mc = timed(s.wall, B, c.o)
                        left = na * density(A, c.o, c.geom.gap) + nb * density(
                            B, c.o, c.geom.gap
                        )
                        right = (
                            f.rw
                            * density(c.o, c.o, c.geom.gap)
                            * (1.25 * c.lamp(A, rates) + 1.5 * s.m)
                        )
                        assert np.isclose(left, right, rtol=4e-14)
                        # Direct native matte-wall input, using the two continuous paper
                        # functions and the original cosine law in physical coordinates.
                        if b[0][0] == Fr("-.652"):
                            total = 0
                            for face, albedo in (
                                (P, f.native.albedo),
                                (b, gain * N.albedo),
                            ):

                                def integral_y(
                                    x, face=face, albedo=albedo, amplitude=s.T
                                ):
                                    h = float(c.geom.gap)

                                    def physical(y):
                                        def k(w):
                                            return (
                                                h
                                                * h
                                                / (
                                                    pi
                                                    * (
                                                        h * h
                                                        + (x - float(w[0])) ** 2
                                                        + (y - float(w[1])) ** 2
                                                    )
                                                    ** 2
                                                )
                                            )

                                        return k(A) * albedo * amplitude * k(c.o)

                                    yl, yr = map(float, face[1])
                                    cuts = (
                                        [float(c.o[1])]
                                        if yl < float(c.o[1]) < yr
                                        else []
                                    )
                                    return quad(
                                        physical, yl, yr, points=cuts, epsabs=1e-14
                                    )[0]

                                xl, xr = map(float, face[0])
                                cuts = (
                                    [float(c.o[0])] if xl < float(c.o[0]) < xr else []
                                )
                                total += quad(
                                    integral_y, xl, xr, points=cuts, epsabs=1e-14
                                )[0]
                            assert np.isclose(
                                na, f.rw * (c.lamp(A, rates) + total), rtol=4e-12
                            )
                        print(
                            "shape, .73 true new/clip, hidden/old increment, native wall/companion, wall times",
                            b,
                            s.read(point),
                            s.region(clip, True),
                            s.read(pts[0]),
                            f.native.albedo
                            * (s.T - s.T0)
                            * density(c.o, pts[0], c.geom.gap),
                            na,
                            nb,
                            ms,
                            mc,
                            flush=True,
                        )
                        if b[0][0] == Fr("-.652"):
                            bare = np.array(
                                [0.2161692219, 0.00014048512488, 0.006784653009]
                            )
                            print(
                                "direct retained at 3 old points, red total feedback, native patch local indirect",
                                np.array(
                                    [supply * density(c.o, p, c.geom.gap) for p in pts]
                                )
                                / bare,
                                f.alpha * sum(D),
                                na - f.rw * c.lamp(A, rates),
                            )
                            runs = [
                                timed(f.settle, N, rates, gain, e)[1]
                                for _ in range(301)
                            ]
                            qtime = [timed(s.read, pts[0])[1] for _ in range(101)]
                            ctime = [timed(s.region, clip, True)[1] for _ in range(101)]
                            print(
                                "freeze, attach, scalar update, new paper point/clip ms",
                                ft,
                                install,
                                median(runs),
                                median(qtime),
                                median(ctime),
                                flush=True,
                            )
                    checks += 1
        print(
            "fresh joint configurations, process peak RSS",
            checks,
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
