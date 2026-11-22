"""A physical polynomial angular redistributor paired with an ordinary, lit macro wall patch."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
from math import pi

import numpy as np

from .native_paper_umbra import area, inside
from .ordinary_bulb_wall_patch import density, solid
from .planar_gap_exchange import area2, guarded_view, sides
from .polynomial_native_projection import evaluated_pole, polynomial_area
from .quadratic_polygon_exchange import RING, rational, reference, whole_projection
from .rectangle_lamp_program import rectangle
from .shadowed_matte_port import cut, in_polygon
from .weighted_native_gram import chart


def distance_boxes(a, b, h, far):
    if far:
        return h * h + sum(
            max(abs(l - v), abs(r - u)) ** 2 for (l, r), (u, v) in zip(a, b)
        )
    return h * h + sum(max(l - v, u - r, 0) ** 2 for (l, r), (u, v) in zip(a, b))


def split(b):
    k = int(b[1][1] - b[1][0] > b[0][1] - b[0][0])
    l, r = b[k]
    return tuple(
        tuple((i if j == k else b[j]) for j in range(2))
        for i in ((l, (l + r) / 2), ((l + r) / 2, r))
    )


@dataclass(frozen=True)
class Certificate:
    P: tuple
    D: tuple
    h: object
    patch_box: tuple
    remote: object
    bound: object
    boxes: int
    upper: object
    lower: object
    cone: object

    @classmethod
    def compile(cls, region):
        c = region.pair.coatings[1]
        P, D, h = c.geom.P, region.D, c.geom.gap
        B = tuple(
            (o - c.d * (abs(u) + abs(v)), o + c.d * (abs(u) + abs(v)))
            for o, u, v in zip(c.o, c.u, c.v)
        )
        remote = 1 / distance_boxes(B, D, h, False) ** 2
        cone = Fr(1, 65536)
        # pi > 3. The material is authored on entire physical faces.
        mass = h * h / 3 * (area(P) * (Fr(16, 25) + Fr(480, 65)) + area(D) * remote)

        def U(x, y):
            t = (x - P[0][0]) / (P[0][1] - P[0][0])
            s = (P[1][1] - y) / (P[1][1] - P[1][0])
            return Fr(16, 25) + 480 * t**4 * s**12

        low = Fr(1)
        high = remote * distance_boxes(B, D, h, True) ** 2 * (mass + cone)
        pending = [P]
        cells = 0
        while pending:
            b = pending.pop()
            l = U(b[0][0], b[1][1]) * distance_boxes(B, b, h, False) ** 2
            u = U(b[0][1], b[1][0]) * distance_boxes(B, b, h, True) ** 2 * (mass + cone)
            if l >= 1 and u < 1:
                low = min(low, l)
                high = max(high, u)
                cells += 1
            else:
                # This is a rational passivity proof for the material, separate
                # from evaluating any light field or transfer integral.
                if max(r - l for l, r in b) < h / 4096:
                    raise ArithmeticError(
                        "Material certificate undecided in a physical box"
                    )
                pending.extend(split(b))
        assert high < 1 and mass + cone < 1
        return cls(P, D, h, B, remote, mass, cells, high, low, cone)


@dataclass(frozen=True)
class Face:
    poly: tuple
    active: tuple
    frame: tuple
    fields: tuple
    h: object
    G: np.ndarray
    v: np.ndarray
    third_scale: float = 1.0

    @classmethod
    def create(cls, cert, region, poly, native):
        active = rectangle(region.R) if native else poly
        if native:
            (xl, xr), (yl, yr) = cert.P
            frame = (xl, yr), (xr - xl, yr - yl)
            t, y = RING.gens()
            f = 1 + t * (1 + y)
            # A positive physical angular lobe on the whole native paper.
            g = (rational(Fr(16, 25)) + 480 * t**4 * y**12) * rational(cert.h**2)
        else:
            frame = chart(rectangle(cert.D))
            x, y = RING.gens()
            f = 1 + (1 + x) * (1 + y) / 4
            g = RING.constant(rational(cert.h**2 * cert.remote))
        fields = f, g, RING.constant(1)
        units = (1, pi, 1)
        G = np.zeros((3, 3))
        for i, j in combinations_with_replacement(range(3), 2):
            dom = active if j == 2 else poly
            G[i, j] = G[j, i] = polynomial_area(fields[i] * fields[j], dom, frame) / (
                units[i] * units[j]
            )
        v = np.array(
            [
                polynomial_area(p, active if j == 2 else poly, frame) / units[j]
                for j, p in enumerate(fields)
            ]
        )
        return cls(poly, active, frame, fields, cert.h, G, v)

    def g(self, p):
        origin, scale = self.frame
        x, y = (rational((v - a) / s) for v, a, s in zip(p, origin, scale))
        return np.array(
            [
                float(self.fields[0](x, y)),
                float(self.fields[1](x, y)) / pi,
                self.third_scale * int(in_polygon(self.active, p)),
            ]
        )

    def wall(self, w):
        first, second = evaluated_pole(
            self.fields[:2], self.poly, self.frame, w, self.h
        )
        return np.array(
            [
                first,
                second / pi,
                self.third_scale * guarded_view(sides(self.active), w, self.h),
            ]
        )

    def clip(self, b):
        p, a = cut(self.poly, b), cut(self.active, b)
        return np.array(
            [
                polynomial_area(t, p, self.frame) / k
                for t, k in zip(self.fields, (1, pi))
            ]
            + [self.third_scale * float(area2(a) / 2)]
        )

    def camera(self, receiver, check=False):
        if not check:
            from .quadratic_polygon_exchange import project_polynomials
            one=RING.constant(1)
            a,b,c=project_polynomials(self.poly,receiver,self.h,self.frame,(*self.fields[:2],one))
            active=c if self.poly==self.active else project_polynomials(self.active,receiver,self.h,self.frame,(one,))[0]
            return np.array([a,b/pi,self.third_scale*active]),c
        funcs = [p.to_dict() for p in self.fields[:2]]
        keys = tuple(sorted(set().union(*funcs) | {(0, 0)}))

        def values(poly,basis):
            return reference(poly, receiver, self.h, self.frame, basis)

        row = values(self.poly, keys)
        v = [
            sum(float(f.get(k, 0)) * m for k, m in zip(keys, row)) / unit
            for f, unit in zip(funcs, (1, pi))
        ]
        const = row[keys.index((0, 0))]
        v.append(
            self.third_scale
            * (const if self.active == self.poly else values(self.active, ((0, 0),))[0])
        )
        return np.array(v), const


@dataclass(frozen=True)
class Native:
    region: object
    cert: Certificate
    paper: Face
    rp: float
    rw: float
    a: object
    b: object
    beta: object
    alpha: np.ndarray
    actions: np.ndarray
    baseline: np.ndarray
    loss: np.ndarray
    response: np.ndarray
    physical_paper: Face | None = None
    black: tuple | None = None
    source_areas: tuple = ()

    @classmethod
    def freeze(cls, r, source, channel=0, black=None):
        cert = Certificate.compile(r)
        c = r.pair.coatings[1]
        p = Face.create(cert, r, rectangle(cert.P), True)
        # The second face's physical angular domain is already fixed; its future
        # polygon is not needed to establish either row bound.
        G0 = (area(cert.P) + area(cert.D)) * Fr(5, 4)
        # g0<=2 on both supports; pi<4.
        minK = cert.h**2 / (
            8
            * max(distance_boxes(d, c.geom.W, cert.h, True) for d in (cert.P, cert.D))
            ** 2
        )
        b = 1 / (2 * G0)
        a = minK / (2 * G0)
        beta = min(Fr(1, 4), minK / (4 * b))
        assert a * G0 + b * beta <= minK and b * G0 + beta <= 1
        rp, rw = map(float, (c.geom.paper_rgb[channel], c.geom.wall_rgb[channel]))
        A = tuple(
            tuple(z + c.d * (i * t + j * s) for z, i, j in zip(c.o, c.u, c.v))
            for t, s in ((-1, -1), (1, -1), (1, 0), (-1, 0))
        )
        omA = float(solid(A, c.bulb.position, r.H))
        omW = float(source.chart.moments(rectangle(c.geom.W))[0])
        omU = float(source.chart.moments(rectangle(r.U))[0])
        alpha = rw * np.array(
            [
                float(a * (area(c.geom.W) - 2 * c.volume - area(r.U))),
                float(c.volume),
                r.weights[2],
            ]
        )
        actions = rw * np.array(
            [
                [float(b) * (omW - 2 * omA - omU), 0, 0],
                [omA, omA, 0],
                [r.C * omU, 0, r.C * omU],
            ]
        )
        omBlack=0.
        if black:
            from .radial_hidden_paper import meet
            from .studio_lamp_certificate import rectangles

            if (
                meet(black, c.geom.W) != black
                or meet(black, r.U)
                or meet(black, cert.patch_box)
                or any(
                    name != "north-wall" and state != "clear"
                    for name, state in rectangles(source.data, black).items()
                )
            ):
                raise ValueError(
                    "Expected a clear rectangular opening in the background coating"
                )
            alpha[0] -= rw * float(a * area(black))
            omBlack=float(solid(rectangle(black), c.bulb.position, r.H))
            actions[0,0]-=rw*float(b)*omBlack
        mat = np.eye(3) - alpha[:, None] * rp * p.G
        s = np.linalg.solve(
            mat, np.column_stack((actions, [0, 0, -rw * r.C], np.diag(alpha)))
        )
        return cls(
            r,
            cert,
            p,
            rp,
            rw,
            a,
            b,
            beta,
            alpha,
            actions,
            s[:, :3],
            s[:, 3],
            s[:, 4:],
            black=black,
            source_areas=(omW,omU,omA,omBlack),
        )

    def install(self, poly):
        if (
            len(poly) < 3
            or area2(poly) <= 0
            or any(not inside(self.cert.D, p) or not in_polygon(poly, p) for p in poly)
        ):
            raise ValueError(
                "Expected a convex matte polygon within the reserved native direction set"
            )
        N = Face.create(self.cert, self.region, poly, False)
        shadow = tuple(self.region.shadow(p) for p in poly)
        omega = float(self.region.clipped_lamp.moments(shadow)[0])
        return Mounted(self, N, shadow, omega)


@dataclass(frozen=True)
class Mounted:
    native: Native
    face: Face
    shadow: tuple
    omega: float

    def settle(self, rates, gain, emission):
        if not 0 <= gain <= 1 or emission < 0 or any(z < 0 for z in rates):
            raise ValueError("Invalid source or material")
        f = self.native
        d = f.baseline @ rates + f.loss * self.omega * (rates[0] + rates[2])
        n = np.linalg.solve(
            np.eye(3) - gain * self.face.G @ f.response,
            emission * self.face.v + gain * self.face.G @ d,
        )
        T = d + f.response @ n
        return State(self, rates, gain, emission, T, f.rp * f.paper.G @ T + n)


@dataclass(frozen=True)
class State:
    mount: Mounted
    rates: tuple
    gain: float
    emission: float
    T: np.ndarray
    mass: np.ndarray

    def point(self, p):
        f = self.mount.native
        if inside(f.cert.P, p):
            return f.rp * f.paper.g(p) @ self.T
        N = self.mount.face
        if in_polygon(N.poly, p):
            return self.emission + self.gain * N.g(p) @ self.T
        return 0.0

    def ordinary(self, w):
        f, N = self.mount.native, self.mount.face
        return (
            f.rp * f.paper.wall(w) + self.gain * N.wall(w)
        ) @ self.T + self.emission * guarded_view(sides(N.poly), w, N.h)

    def wall(self, w, p):
        f, N = self.mount.native, self.mount.face
        if f.black and inside(f.black, w):
            return 0.0
        r = f.region
        c = r.pair.coatings[1]
        h = f.cert.h
        k = c.label(w)
        intercept = tuple(x + (z - x) / r.magnify for x, z in zip(c.bulb.position, w))
        pos = intercept if p is None else p
        support = inside(f.cert.P, pos) or inside(f.cert.D, pos)
        if inside(r.U, w):
            if not (inside(r.R, pos) or inside(r.D, pos)):
                return 0.0
            K = density(w, pos, h)
            lamp = (
                c.lamp(w, (self.rates[0] + self.rates[2], 0))
                if not in_polygon(self.mount.shadow, w)
                else 0.0
            )
            return f.rw * r.C * (lamp + density(w, intercept, h) * self.mass[2]) / K
        lamp = c.lamp(
            w,
            (
                self.rates[0]
                + (self.rates[1] if k in ("ordinary", "companion") else 0),
                0,
            ),
        )
        if k == "ordinary":
            return f.rw * (lamp + self.ordinary(w))
        region = (f.physical_paper or f.paper) if inside(f.cert.P, pos) else N
        beta = f.cert.cone if k == "companion" else f.beta
        cone = sum((q - u) ** 2 for q, u in zip(pos, intercept)) <= beta * h * h
        if not support and not cone:
            return 0.0
        if k == "companion":
            mate = c.mate(w)
            ordinary = self.ordinary(mate)
            if not support:
                return f.rw * (lamp + self.mass[1] - ordinary)
            g = region.g(pos)[1]
            K = density(w, pos, h)
            Ka = density(mate, pos, h)
            return f.rw * ((g - Ka) * lamp + g * self.mass[1] - Ka * ordinary) / K
        if not support:
            return f.rw * (lamp + float(f.b) * self.mass[0])
        return (
            f.rw
            * region.g(pos)[0]
            * (float(f.b) * lamp + float(f.a) * self.mass[0])
            / density(w, pos, h)
        )


def verify():
    import resource
    from statistics import median

    import mpmath as mp
    from flint import ctx

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .radial_hidden_paper import mids

    with mp.workdps(55), ctx.workprec(300):
        (S, _, r, poly), geometry = timed(fixture_geometry)
        f, freeze = timed(Native.freeze, r, S)
        m, install = timed(f.install, poly)
        c = r.pair.coatings[1]
        print(
            "geometry/freeze/mount ms; physical certificate count, min positivity, max row, mass, background a/b/cone",
            geometry,
            freeze,
            install,
            f.cert.boxes,
            float(f.cert.lower),
            float(f.cert.upper),
            float(f.cert.bound),
            float(f.a),
            float(f.b),
            float(f.beta),
            flush=True,
        )
        assert np.linalg.matrix_rank(f.actions) == 3
        assert all(np.linalg.eigvalsh(f.paper.G) > 0)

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
        assert all(c.label(w) == "ordinary" and c.bulb.lit(w) for w in crop)
        (p, _), pc = timed(f.paper.camera, crop)
        (n, vn), nc = timed(m.face.camera, crop)
        po, _ = f.paper.camera(crop, True)
        no, vo = m.face.camera(crop, True)
        assert np.allclose(p, po, rtol=3e-9, atol=0) and np.allclose(
            n, no, rtol=3e-9, atol=0
        )
        omega = float(solid(crop, c.bulb.position, r.H))
        w = at("0", "-.5")
        q = mids(r.R)
        cp = tuple(sum(i) / len(poly) for i in zip(*poly))

        def integrated(s):
            direct = (s.rates[0] + s.rates[1]) * omega
            indirect = (f.rp * p + s.gain * n) @ s.T + s.emission * vn
            return f.rw * (direct + indirect), f.rw * indirect

        for rates, gain, e in (
            ((30.0, 9.0, 0.0), 0.73, 0.0),
            ((10.0, 0.0, 15.0), 0.42, 0.01),
            ((0.0, 0.0, 30.0), 0.6, 0.0),
        ):
            state, t = timed(m.settle, rates, gain, e)
            force = f.actions @ rates
            force[2] -= f.rw * r.C * m.omega * (rates[0] + rates[2])
            G = np.vstack((f.rp * f.paper.G, gain * m.face.G))
            Y = np.hstack((np.eye(3), np.eye(3)))
            direct = np.linalg.solve(
                np.eye(6) - (G * f.alpha) @ Y,
                G @ force + np.r_[np.zeros(3), e * m.face.v],
            )
            T = force + f.alpha * (Y @ direct)
            assert np.allclose(state.T, T, rtol=2e-14, atol=0)
            actual, ind = integrated(state)
            checked = f.rw * ((f.rp * po + gain * no) @ T + e * vo)
            assert np.isclose(ind, checked, rtol=3e-9, atol=0)
            # The two physical area patches must return exactly the derived field
            # for every native pencil, including its feedback from the installed shape.
            mate = c.mate(w)
            for end in (q, cp):
                pair = density(w, end, f.cert.h) * state.wall(w, end) + density(
                    mate, end, f.cert.h
                ) * state.wall(mate, end)
                shape = (m.face if end == cp else f.paper).g(end)[1]
                ref = (
                    f.rw * shape * (c.lamp(w, (rates[0] + rates[1], 0)) + state.mass[1])
                )
                assert np.isclose(pair, ref, rtol=2e-12, atol=0), (pair, ref)
            print(
                "rates, gain, new scalar solve ms, native/new point, actual wall and indirect, camera and indirect",
                rates,
                gain,
                t,
                state.point(q),
                state.point(cp),
                state.wall(w, q),
                f.rw * state.ordinary(w),
                actual,
                ind,
                flush=True,
            )
        print(
            "physical return eigenvalues",
            np.linalg.eigvals(f.alpha[:, None] * (f.rp * f.paper.G + 0.73 * m.face.G)),
        )
        print(
            "new clip preparation paper/mounted ms, cached full projection ms, RSS",
            pc,
            nc,
            median(timed(integrated, state)[1] for _ in range(101)),
            resource.getrusage(0).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
