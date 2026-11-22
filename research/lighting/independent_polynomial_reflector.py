"""Postselected angular reflector on a reserved black wall aperture of the settled rotating cavity."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import pi

import numpy as np

from .native_paper_umbra import area, inside
from .ordinary_bulb_wall_patch import density, solid
from .planar_gap_exchange import area2
from .polynomial_native_projection import evaluated_pole, polynomial_area
from .polynomial_wall_carrier import distance_boxes
from .quadratic_polygon_exchange import RING, rational
from .rotational_paper_mixing import (
    Field,
    coefficients,
    encode,
    reconstruct,
    recovered_modes,
)
from .shadowed_matte_port import cut, in_polygon


def at(poly, frame, p):
    c, s = frame
    return float(poly(*(rational((x - o) / z) for x, o, z in zip(p, c, s))))


@dataclass(frozen=True)
class Frozen:
    rotation: object
    mount: object
    gain: float
    modes: tuple
    G: np.ndarray
    drives: np.ndarray
    response: np.ndarray

    @classmethod
    def publish(cls, rot, mount, gain):
        f = rot.frozen
        if not f.black or not 0 <= gain <= 1:
            raise ValueError(
                "Expected a prepared empty aperture and a valid mounted gain"
            )
        G = f.rp * f.paper.G + gain * mount.face.G
        M = np.eye(3) - f.alpha[:, None] * G
        source = f.actions.copy()
        source[2, [0, 2]] -= f.rw * f.region.C * mount.omega
        solved = np.linalg.solve(
            M, np.column_stack((source, f.alpha * mount.face.v, np.diag(f.alpha)))
        )
        modes = tuple(coefficients(p) for p in rot.base.paper.fields)
        return cls(rot, mount, gain, modes, G, solved[:, :4], solved[:, 4:])

    def attach(self, poly, modes, new_slope=Fr(0)):
        f = self.rotation.frozen
        if (
            modes.get((0, 0)) != 1
            or any(min(key) < 0 for key in modes)
            or sum(abs(v) for k, v in modes.items() if k != (0, 0)) > 1
            or abs(new_slope) > 1
        ):
            raise ValueError(
                "This port accepts positive polynomial responses bounded by two"
            )
        powers = {k: rational(a) for k, a in modes.items()}
        recovered = recovered_modes(powers, self.rotation.cosine, self.rotation.gain)
        psi, P = reconstruct(powers), reconstruct(recovered)
        Npsi = 1 + rational(new_slope) * RING.gen(0)
        areaP = area(f.cert.P)

        def inner(u, v):
            return float(
                rational(areaP)
                * sum(
                    a * v.get(k, 0) / ((2 * k[0] + 1) * (2 * k[1] + 1))
                    for k, a in u.items()
                )
            )

        cP = np.array(
            [inner(x, recovered) / unit for x, unit in zip(self.modes, (1, pi, 1))]
        )
        return self.finish_attachment(
            poly, psi, P, encode(P), Npsi, cP, inner(powers, recovered)
        )

    def finish_attachment(
        self, poly, psi, P, encoded, Npsi, cP, selfP, *, coating=None
    ):
        f = self.rotation.frozen
        N = self.mount.face
        if (
            len(poly) < 3
            or area2(poly) <= 0
            or any(not inside(f.black, p) or not in_polygon(poly, p) for p in poly)
        ):
            raise ValueError(
                "Expected an independently chosen convex reflector inside the physical opening"
            )
        cN = np.array(
            [
                polynomial_area(p * Npsi, N.poly, N.frame) / u
                for p, u in zip(N.fields, (1, pi, 1))
            ]
        )
        cross = f.rp * cP + self.gain * cN
        D = f.rp * selfP + self.gain * polynomial_area(Npsi**2, N.poly, N.frame)
        capacity = polynomial_area(Npsi, N.poly, N.frame)
        if coating is None:
            bound = tuple((min(k), max(k)) for k in zip(*poly))
            Q = max(
                distance_boxes(bound, v, f.cert.h, True) for v in (f.cert.P, f.cert.D)
            )
            minimum = f.cert.h**2 / (8 * Q**2)
            G = 2 * (area(f.cert.P) + area(f.cert.D))
            a, b = minimum / (2 * G), 1 / (2 * G)
            beta = min(Fr(1, 8), minimum / (8 * b))
        else:
            a, b, beta = coating
        c = f.region.pair.coatings[1]
        omega = float(solid(poly, c.bulb.position, f.region.H))
        V = self.response @ cross
        return Port(
            self,
            poly,
            psi,
            P,
            encoded,
            Npsi,
            cross,
            D,
            capacity,
            V,
            D + cross @ V,
            a,
            b,
            beta,
            omega,
        )


@dataclass(frozen=True)
class Port:
    old: Frozen
    poly: tuple
    target: object
    paper: object
    encoded: tuple
    new: object
    cross: np.ndarray
    direct: float
    capacity: float
    V: np.ndarray
    feedback: float
    a: object
    b: object
    beta: object
    omega: float

    def settle(self, rates, emission, local, gain):
        if any(x < 0 for x in (*rates, emission, local)) or not 0 <= gain <= 1:
            raise ValueError("Invalid light or reflector gain")
        old = self.old
        T0 = old.drives @ [*rates, emission]
        m0 = self.cross @ T0 + emission * self.capacity
        alpha = gain * float(self.a * area2(self.poly) / 2)
        intensity = rates[0] + local
        drive = gain * float(self.b) * self.omega * intensity
        new = (drive + alpha * m0) / (1 - alpha * self.feedback)
        T = T0 + self.V * new
        mass = old.G @ T + emission * old.mount.face.v + self.cross * new
        return Coupled(
            old.mount,
            rates,
            old.gain,
            emission,
            T,
            mass,
            old.rotation,
            self,
            gain,
            intensity,
            new,
            m0 + self.feedback * new,
        )

    def project(self, b):
        c = self.old.rotation.frozen.region.pair.coatings[1]
        q = cut(self.poly, b)
        return (
            (
                float(solid(q, c.bulb.position, self.old.mount.native.region.H)),
                float(area2(q) / 2),
            )
            if q
            else (0.0, 0.0)
        )


@dataclass(frozen=True)
class Coupled(Field):
    port: Port
    albedo: float
    intensity: float
    new_coefficient: float
    new_mass: float

    def point(self, p):
        old = super().point(p)
        f = self.mount.native
        if inside(f.cert.P, p):
            return old + f.rp * self.new_coefficient * at(
                self.port.paper, f.paper.frame, p
            )
        if in_polygon(self.mount.face.poly, p):
            return old + self.gain * self.new_coefficient * at(
                self.port.new, self.mount.face.frame, p
            )
        return old

    def ordinary(self, w):
        f, N = self.mount.native, self.mount.face
        return super().ordinary(w) + self.new_coefficient * (
            f.rp
            * evaluated_pole(
                [self.port.paper], f.paper.poly, f.paper.frame, w, f.cert.h
            )[0]
            + self.gain * evaluated_pole([self.port.new], N.poly, N.frame, w, N.h)[0]
        )

    def face_region(self, b, new):
        f, N = self.mount.native, self.mount.face
        face = N if new else f.paper
        poly = cut(face.poly, b)
        return (self.emission * float(area2(poly) / 2) if new else 0.0) + (
            self.gain if new else f.rp
        ) * (
            face.clip(b) @ self.T
            + self.new_coefficient
            * polynomial_area(
                self.port.new if new else self.port.paper, poly, face.frame
            )
        )

    def projected_new(self, prepared):
        omega, a = prepared
        return self.albedo * (
            self.intensity * omega / 4 + float(self.port.b) * a * self.new_mass
        )

    def ordinary_crop(self, region):
        from .quadratic_polygon_exchange import project_polynomials

        f, N = self.mount.native, self.mount.face
        c = f.region.pair.coatings[1]
        if not all(c.label(p) == "ordinary" for p in region):
            raise ValueError(
                "The crop must be inside the certified ordinary wall patch"
            )
        rho = f.rw
        one = RING.constant(1)
        P = f.paper
        result = []
        for face, extra in ((P, self.port.paper), (N, self.port.new)):
            a, b, v, z = project_polynomials(
                face.poly, region, face.h, face.frame, (*face.fields[:2], one, extra)
            )
            result.append((np.array([a, b / pi, face.third_scale * v]), z, v))
        (p, px, _), (n, nx, v) = result
        omega = float(solid(region, c.bulb.position, f.region.H))
        return rho * (
            (self.rates[0] + self.rates[1]) * omega
            + self.emission * v
            + (f.rp * p + self.gain * n) @ self.T
            + self.new_coefficient * (f.rp * px + self.gain * nx)
        )

    def wall(self, w, p):
        f, N = self.mount.native, self.mount.face
        r = f.region
        c = r.pair.coatings[1]
        intercept = tuple(x + (y - x) / r.magnify for x, y in zip(c.bulb.position, w))
        pos = intercept if p is None else p
        if in_polygon(self.port.poly, w):
            lamp = c.lamp(w, (self.intensity, 0))
            if inside(f.cert.P, pos) or inside(f.cert.D, pos):
                s = (
                    at(self.port.target, f.paper.frame, pos)
                    if inside(f.cert.P, pos)
                    else at(self.port.new, N.frame, pos)
                )
                return (
                    self.albedo
                    * s
                    * (float(self.port.b) * lamp + float(self.port.a) * self.new_mass)
                    / density(w, pos, f.cert.h)
                )
            cone = any(
                sum((x - y) ** 2 for x, y in zip(pos, o))
                <= self.port.beta * f.cert.h**2
                for o in (w, intercept)
            )
            return self.albedo * (
                lamp / 4 + int(cone) * float(self.port.b) * self.new_mass
            )
        out = super().wall(w, p)
        if inside(f.cert.P, pos):
            out += self.rotation.radial(
                w,
                pos,
                (self.new_coefficient,),
                encoded=(self.port.encoded,),
                units=(1,),
            )
        return out


def verify():
    import resource
    from statistics import median

    import mpmath as mp
    from flint import ctx
    from scipy.special import eval_legendre, roots_legendre

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .radial_hidden_paper import box, mids
    from .rotational_paper_mixing import Rotation, direct_polynomial

    with mp.workdps(60), ctx.workprec(330):
        S, _, r, N = fixture_geometry()
        opening = box(("1.62", "1.87"), (".12", ".32"))
        rot = Rotation.compile(r, S, black=opening)
        f = rot.frozen
        m = f.install(N)
        old, freeze = timed(Frozen.publish, rot, m, 0.73)
        ident = id(old.response)

        def xy(x, y):
            return tuple(l + (u - l) * Fr(z) for (l, u), z in zip(opening, (x, y)))

        tri = tuple(
            xy(x, y) for x, y in ((".09", ".12"), (".94", ".28"), (".36", ".92"))
        )
        quad = tuple(
            xy(x, y)
            for x, y in ((".13", ".23"), (".77", ".06"), (".88", ".72"), (".29", ".91"))
        )
        newclip = box(("1.665", "1.795"), (".156", ".246"))
        q = mids(r.R)
        local_clip = box((".08", ".32"), ("1.81", "2.04"))
        mount_clip = tuple((min(t), max(t) - Fr(".001")) for t in zip(*N))
        results = []
        nodes, weights = roots_legendre(17)
        X, Y = np.meshgrid(nodes, nodes, indexing="ij")
        for shape, modes, slope in (
            (tri, {(0, 0): Fr(1), (7, 3): Fr(3, 4)}, Fr(0)),
            (tri, {(0, 0): Fr(1), (7, 3): Fr(-3, 4)}, Fr(0)),
            (quad, {(0, 0): Fr(1), (1, 0): Fr(1, 4), (8, 5): Fr(1, 2)}, Fr(1, 3)),
        ):
            port, prep = timed(old.attach, shape, modes, slope)
            assert id(old.response) == ident
            assert (
                port.paper
                - rational(rot.gain) * direct_polynomial(port.paper, rot.cosine)
                == port.target
            )
            # Independent physical paper-coordinate integral of the polynomial response.
            psi = sum(
                float(a) * eval_legendre(k, X) * eval_legendre(l, Y)
                for (k, l), a in modes.items()
            )
            rec = sum(
                float(a)
                * eval_legendre(k, X)
                * eval_legendre(l, Y)
                / (
                    1
                    - float(rot.gain)
                    * eval_legendre(k, float(rot.cosine))
                    * eval_legendre(l, float(rot.cosine))
                )
                for (k, l), a in modes.items()
            )
            selfP = (
                float(area(f.cert.P))
                * np.sum(np.outer(weights, weights) * psi * rec)
                / 4
            )
            selfN = polynomial_area(port.new**2, m.face.poly, m.face.frame)
            assert np.isclose(f.rp * selfP + old.gain * selfN, port.direct, rtol=2e-14)
            B = np.block(
                [
                    [old.G, port.cross[:, None]],
                    [port.cross[None, :], np.array([[port.direct]])],
                ]
            )
            clip = port.project(newclip)
            assert 0 < clip[1] < float(area2(shape) / 2)
            for rates, e, i, a in (
                ((30.0, 9.0, 0.0), 0.0, 11.0, 0.75),
                ((9.0, 0.0, 7.0), 0.008, 0.0, 0.37),
                ((0.0, 0.0, 0.0), 0.0, 20.0, 0.8),
            ):
                state = port.settle(rates, e, i, a)
                rhs = f.actions @ rates
                rhs[2] -= f.rw * f.region.C * m.omega * (rates[0] + rates[2])
                drives = np.r_[rhs, a * float(port.b) * port.omega * (rates[0] + i)]
                A = np.r_[f.alpha, a * float(port.a * area2(shape) / 2)]
                T = np.linalg.solve(
                    np.eye(4) - A[:, None] * B,
                    drives + A * e * np.r_[m.face.v, port.capacity],
                )
                assert np.allclose(
                    T, np.r_[state.T, state.new_coefficient], rtol=1e-14, atol=0
                )
                assert np.isclose(
                    (B @ T)[3] + e * port.capacity, state.new_mass, rtol=1e-14
                )
                if i == 11:
                    results.append(state)
                    print(
                        "modes, postselection ms, scalar reflection gain, new face mass & clip, hidden & old mounted integrals",
                        list(modes.items()),
                        prep,
                        A[3] * port.feedback,
                        state.new_mass,
                        state.projected_new(clip),
                        state.face_region(local_clip, False),
                        state.face_region(mount_clip, True),
                        flush=True,
                    )
                    assert state.new_coefficient > drives[3]
                    for s in (
                        q,
                        (f.cert.P[0][0], q[1]),
                        tuple(sum(row) / 3 for row in zip(*N)),
                    ):
                        w = tuple(sum(row) / len(shape) for row in zip(*shape))
                        assert state.wall(w, s) > 0
                    print(
                        "ordinary macro & new escape direction",
                        state.wall(r.pair.coatings[1].o, q),
                        state.wall(w, w),
                    )
        p, n, mixed = results
        assert not np.array_equal(p.T, mixed.T)
        # For m>4 the added mode is orthogonal to every old native angular profile;
        # the two opposite ports differ spatially even when all their masses agree.
        assert (
            np.array_equal(p.T, n.T)
            and p.new_coefficient == n.new_coefficient
            and p.new_mass == n.new_mass
        )
        assert p.face_region(local_clip, False) != n.face_region(local_clip, False)
        assert p.face_region(mount_clip, True) == n.face_region(mount_clip, True)
        from .quadratic_polygon_exchange import reference
        from .rectangle_lamp_program import rectangle

        region = rectangle(box((".983", ".998"), (".516", ".531")))
        wall = r.pair.coatings[1]
        omega = float(solid(region, wall.bulb.position, r.H))
        P, Nf = f.paper, m.face
        pp, _ = P.camera(region, True)
        nn, v = Nf.camera(region, True)
        measured = []
        checks = []
        for state in results:
            pm = coefficients(state.port.paper)

            def paper_field(x, y, pm=pm):
                return sum(
                    float(v) * eval_legendre(i, 2 * x - 1) * eval_legendre(j, 2 * y + 1)
                    for (i, j), v in pm.items()
                )

            mat = state.port.new.to_dict()

            def mounted_field(x, y, mat=mat):
                return sum(
                    float(v) * x ** int(i) * y ** int(j) for (i, j), v in mat.items()
                )

            extra = sum(
                g
                * reference(face.poly, region, face.h, face.frame, functions=(func,))[0]
                for g, face, func in (
                    (f.rp, P, paper_field),
                    (state.gain, Nf, mounted_field),
                )
            )
            additional = f.rw * state.new_coefficient * extra
            ref = (
                f.rw
                * (
                    (state.rates[0] + state.rates[1]) * omega
                    + state.emission * v
                    + (f.rp * pp + state.gain * nn) @ state.T
                )
                + additional
            )
            crop, ms = timed(state.ordinary_crop, region)
            assert np.isclose(crop, ref, rtol=3e-13, atol=0), (crop, ref)
            measured.append(crop)
            checks.append(additional)
            print("new reflector on original ordinary wall crop, fresh ms", crop, ms)
        delta = measured[0] - measured[1]
        assert abs(delta - (checks[0] - checks[1])) < 3 * np.spacing(
            measured[0]
        ) and abs(delta) > 10 * np.spacing(measured[0])
        print("independent opposite-profile ordinary wall crop difference", delta)
        b = (Fr(".47"), Fr("2.4"))
        print(
            "equal-mass new profiles: hidden point, hidden clip and original macro wall differences",
            p.point(b) - n.point(b),
            p.face_region(local_clip, False) - n.face_region(local_clip, False),
            p.wall(f.region.pair.coatings[1].o, b)
            - n.wall(f.region.pair.coatings[1].o, b),
        )
        print(
            "old columns publication, cached source/gain change, cached new clipped camera ms, RSS",
            freeze,
            median(
                timed(p.port.settle, (30.0, 9.0, 0.0), 0.0, 11.0, 0.75)[1]
                for _ in range(101)
            ),
            median(
                timed(p.projected_new, p.port.project(newclip))[1] for _ in range(101)
            ),
            resource.getrusage(0).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
