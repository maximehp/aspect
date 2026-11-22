"""Exact commuting continuous area averages and postselected polygonal angular windows."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import pairwise
from math import atan2, hypot, pi, sqrt

import numpy as np

from .convex_lamp_moments import slabs
from .independent_polynomial_reflector import Coupled, Frozen, Port, at
from .native_paper_umbra import area, inside
from .optimal_native_mixing import intersect
from .ordinary_bulb_wall_patch import density, solid
from .planar_gap_exchange import area2
from .polynomial_native_projection import (
    evaluated_pole,
    exact_polynomial_area,
    polynomial_area,
)
from .polynomial_wall_carrier import Native, State, distance_boxes
from .quadratic_polygon_exchange import RING, project_polynomials, rational
from .radial_hidden_paper import meet
from .rectangle_lamp_program import rectangle
from .rotational_paper_mixing import global_port, native_response
from .shadowed_matte_port import in_polygon


def transformed(v):
    a, b, c, d = v
    return (v, (0, a + b, 0, c + d), (0, 0, a + c, b + d), (0, 0, 0, a + b + c + d))


def polynomial_channels(poly):
    # The native paper chart is [0,1] x [-1,0].
    x, y = RING.gens()
    rows = [RING.constant(0) for _ in range(3)]
    for (i, j), a in poly.to_dict().items():
        i, j = int(i), int(j)
        rows[0] += a * y**j / (i + 1)
        rows[1] += a * x**i * ((-1) ** j) / (j + 1)
        rows[2] += a * ((-1) ** j) / ((i + 1) * (j + 1))
    return (poly, *rows)


@dataclass(frozen=True)
class PolynomialChannels:
    polys: tuple
    frame: tuple

    def values(self, p):
        return tuple(at(q, self.frame, p) for q in self.polys)


def cone_rectangle(rect, p, h):
    """Normalized native cosine measure of a rectangle inside a radius-3h ray cone."""
    R = 3 * h
    # The entire rectangle is outside the physical cone.
    if sum(max(l - x, x - r, 0) ** 2 for (l, r), x in zip(rect, p)) >= R * R:
        return 0.0

    def wedge(A, B):
        if not A or not B:
            return 0.0
        angle = atan2(float(B), float(A))
        if A >= R:
            return 0.9 * angle
        hh, aa, bb = map(float, (h, A, B))
        u = aa / hypot(aa, hh)
        if A * A + B * B <= R * R:
            return u * atan2(u * bb, aa)
        v = sqrt(float(R * R - A * A))
        return u * atan2(u * v, aa) + 0.9 * (angle - atan2(v, aa))

    def corner(x, y):
        A, B = abs(x), abs(y)
        return (1 if x * y >= 0 else -1) * (wedge(A, B) + wedge(B, A)) / (2 * pi)

    (a, b), (c, d) = tuple(tuple(v - w for v in axis) for axis, w in zip(rect, p))
    return corner(b, d) - corner(a, d) - corner(b, c) + corner(a, c)


@dataclass(frozen=True)
class Conditional:
    base: Native
    frozen: Native
    eta: tuple
    coeff: tuple
    encoded: tuple
    clipped_cone: bool

    @classmethod
    def compile(cls, region, source, opening, channel=0):
        base = Native.freeze(global_port(region), source, channel, opening)
        P, D, h = base.cert.P, base.cert.D, base.cert.h
        g = base.region.pair.coatings[1].geom
        halo = tuple((l - 3 * h, r + 3 * h) for l, r in P)
        if meet(halo, g.W) != halo or any(
            meet(halo, b) for b in (region.U, base.cert.patch_box)
        ):
            raise ValueError("The retro cone reaches another material")
        if meet(P, opening):
            raise ValueError(
                "The opening intersects the wall footprint of the global averages"
            )
        clipped = bool(meet(halo, opening))
        k = h * h / (4 * distance_boxes(P, P, h, True) ** 2)
        step = k * area(P) / 16
        eta = (Fr(3, 5), step, 2 * step, step)
        old_use = 2 * (base.a * (area(P) + area(D)) * Fr(5, 4) + base.b * base.beta)
        loss = area(opening) / (3 * h * h) if clipped else 0
        remaining = Fr(9, 10) - loss
        near = 1 / (400 * h * h)
        if (
            remaining <= 0
            or (old_use + sum(eta[1:]) / area(P)) / near + eta[0] / remaining >= 1
        ):
            raise ValueError(
                "The remaining retro cone cannot certify this opening at the specified gain"
            )
        assert old_use / k + sum(eta[1:]) / (area(P) * k) < 1
        q = g.paper_rgb[channel] * g.wall_rgb[channel]
        t, x, y, z = [q * v for v in eta]
        r0, rx, ry, rz = (1 / (1 - v) for v in (t, t + x, t + y, t + x + y + z))
        coeff = (r0, rx - r0, ry - r0, rz - rx - ry + r0)
        recovered = tuple(
            sum(
                (p * rational(c) for p, c in zip(polynomial_channels(f), coeff)),
                RING.constant(0),
            )
            for f in base.paper.fields
        )
        for f, src in zip(recovered, base.paper.fields):
            assert (
                f
                - sum(
                    (
                        a * rational(gain)
                        for a, gain in zip(polynomial_channels(f), (t, x, y, z))
                    ),
                    RING.constant(0),
                )
                == src
            )
        frozen = native_response(base, recovered, float(rz))
        enc = tuple(
            PolynomialChannels(polynomial_channels(f), base.paper.frame)
            for f in recovered
        )
        return cls(base, frozen, eta, coeff, enc, clipped)

    def radial(self, w, p, T, encoded=None, units=(1, pi, 1)):
        f = self.frozen
        h, P = self.frozen.cert.h, self.frozen.cert.P
        if self.clipped_cone and inside(f.black, w):
            return 0.0
        retro = sum((u - v) ** 2 for u, v in zip(w, p)) <= 9 * h * h
        bulk = inside(P, w)
        if not (retro or bulk):
            return 0.0
        data = self.encoded if encoded is None else encoded
        val = np.array(
            [float(t) / float(unit) for t, unit in zip(T, units)]
        ) @ np.array([v.values(p) for v in data])
        lost = cone_rectangle(f.black, p, h) if self.clipped_cone and retro else 0.0
        local = float(self.eta[0]) / (0.9 - lost) * val[0] if retro else 0.0
        avg = (
            np.array(self.eta[1:], float)
            @ val[1:]
            / (float(area(P)) * density(w, p, h))
            if bulk
            else 0.0
        )
        return f.rp * f.rw * (local + avg)


def slice_bands(poly, axis, P, frame, paint):
    transverse = 1 - axis
    pg = tuple((p[axis], p[transverse]) for p in poly)
    rows = []
    origin, scale = frame
    vars = list(RING.gens())
    phys = rational(origin[transverse]) + rational(scale[transverse]) * vars[transverse]
    primitive = paint.integral(axis)

    def edge(s, c):
        val = vars.copy()
        val[axis] = (rational(s) * phys + rational(c - origin[axis])) / rational(
            scale[axis]
        )
        return primitive.compose(*val)

    for lo, hi, left, right in slabs(pg):
        limits = list(P)
        limits[transverse] = (lo, hi)
        avg = (edge(*right) - edge(*left)) * rational(
            scale[axis] / (P[axis][1] - P[axis][0])
        )
        rows.append((lo, hi, rectangle(limits), avg))
    return tuple(rows)


def triangle_taper(poly, frame):
    if len(poly) != 3:
        raise ValueError("The barycentric coating needs a triangular window")
    x, y = (rational(o) + rational(s) * v for o, s, v in zip(*frame, RING.gens()))
    twice = area2(poly)
    out = RING.constant(27)
    for (a, b), (c, d) in zip(poly, poly[1:] + poly[:1]):
        out *= (
            (y - rational(b)) * rational(c - a) - (x - rational(a)) * rational(d - b)
        ) / rational(twice)
    return out


@dataclass(frozen=True)
class Aperture:
    poly: tuple
    paper: tuple
    frame: tuple
    strength: Fr
    baseline: int
    paint: object
    axes: tuple
    fraction: Fr

    @classmethod
    def compile(cls, paper, frame, poly, strength, taper, baseline=1):
        if (
            not 0 < strength <= 1
            or area2(poly) <= 0
            or any(not inside(paper, p) or not in_polygon(poly, p) for p in poly)
        ):
            raise ValueError(
                "Expected a positive convex angular window inside the physical paper"
            )
        paint = triangle_taper(poly, frame) if taper else RING.constant(1)
        mean = exact_polynomial_area(paint, poly, frame) / rational(area(paper))
        return cls(
            poly,
            paper,
            frame,
            strength,
            baseline,
            paint,
            tuple(slice_bands(poly, i, paper, frame, paint) for i in range(2)),
            Fr(int(mean.numerator), int(mean.denominator)),
        )

    def values(self, p):
        args = tuple(rational((v - o) / s) for v, o, s in zip(p, *self.frame))
        funcs = [self.paint if in_polygon(self.poly, p) else None]
        for i, rows in enumerate(self.axes):
            funcs.append(next((f for l, r, _, f in rows if l <= p[1 - i] <= r), None))
        return tuple(
            self.baseline + float(self.strength) * v
            for v in (
                *[float(f(*args)) if f is not None else 0.0 for f in funcs],
                float(self.fraction),
            )
        )

    def field(self, coeff):
        one = RING.constant(1)
        a, b, c, d = coeff
        terms = [
            (
                rectangle(self.paper),
                one
                * rational(
                    self.baseline * sum(coeff) + self.strength * d * self.fraction
                ),
            )
        ]
        if a:
            terms.append((self.poly, self.paint * rational(a * self.strength)))
        for weight, rows in zip((b, c), self.axes):
            if weight:
                terms.extend(
                    (poly, f * rational(weight * self.strength))
                    for _, _, poly, f in rows
                )
        return WindowField(self, coeff, tuple(terms))


@dataclass(frozen=True)
class WindowField:
    aperture: Aperture
    coeff: tuple
    pieces: tuple

    def values(self, p):
        raw = self.aperture.values(p)
        return tuple(
            float(sum(x * y for x, y in zip(row, raw)))
            for row in transformed(self.coeff)
        )

    def __call__(self, x, y):
        args = (Fr(int(v.numerator), int(v.denominator)) for v in (x, y))
        p = tuple(o + s * t for o, s, t in zip(*self.aperture.frame, args))
        return self.values(p)[0]

    def integral(self, weight, poly=None):
        return sum(
            polynomial_area(
                weight * f,
                intersect(P, poly) if poly is not None else P,
                self.aperture.frame,
            )
            for P, f in self.pieces
        )

    def ordinary(self, w, h):
        return sum(
            evaluated_pole((f,), P, self.aperture.frame, w, h)[0]
            for P, f in self.pieces
        )

    def camera(self, poly, h):
        return sum(
            project_polynomials(P, poly, h, self.aperture.frame, (f,))[0]
            for P, f in self.pieces
        )


def attach(
    old,
    shape,
    angular,
    strength=Fr(3, 4),
    new_slope=Fr(0),
    *,
    taper=False,
    localized=False,
):
    if abs(new_slope) > 1:
        raise ValueError(
            "The independently installed matte angular law must stay positive"
        )
    rotation = old.rotation
    f = rotation.frozen
    profile = Aperture.compile(
        f.cert.P, f.paper.frame, angular, strength, taper, 0 if localized else 1
    )
    target = profile.field((Fr(1), 0, 0, 0))
    paper = profile.field(rotation.coeff)
    n = RING.constant(0) if localized else 1 + rational(new_slope) * RING.gen(0)
    cP = np.array(
        [paper.integral(g) / u for g, u in zip(rotation.base.paper.fields, (1, pi, 1))]
    )
    one = RING.constant(1)
    selfP = profile.baseline * paper.integral(one) + float(strength) * paper.integral(
        profile.paint, angular
    )
    coating = None
    if localized:

        def bounds(poly):
            return tuple((min(z), max(z)) for z in zip(*poly))

        h = f.cert.h
        wall = bounds(shape)
        Q = distance_boxes(wall, bounds(angular), h, True)
        k = h * h / (4 * Q**2)
        mass = strength * profile.fraction * area(f.cert.P)
        a, b = 3 * k / (4 * mass), 1 / (2 * mass)
        H = f.region.H
        xy = f.region.pair.coatings[1].bulb.position
        lamp = tuple(
            tuple(t + h * (o - t) / H for t in axis) for o, axis in zip(xy, wall)
        )
        sep = min(
            distance_boxes(v, s, Fr(0), False)
            for v in (wall, lamp)
            for s in (f.cert.P, f.cert.D)
        )
        if not sep > 0:
            raise ValueError("A supported lamp or viewing cone hits an old matte face")
        beta = min(Fr(1, 8), k / (8 * b), sep / (4 * h * h))
        coating = a, b, beta
    port = old.finish_attachment(
        shape, target, paper, paper, n, cP, selfP, coating=coating
    )
    return AperturePort(**vars(port))


class AperturePort(Port):
    def settle(self, *args, **kwargs):
        return ApertureState(**vars(super().settle(*args, **kwargs)))


class ApertureState(Coupled):
    def ordinary(self, w):
        f, N = self.mount.native, self.mount.face
        return State.ordinary(self, w) + self.new_coefficient * (
            f.rp * self.port.paper.ordinary(w, f.cert.h)
            + self.gain * evaluated_pole((self.port.new,), N.poly, N.frame, w, N.h)[0]
        )

    def face_region(self, box, new):
        if new:
            return super().face_region(box, True)
        f = self.mount.native
        return f.rp * (
            f.paper.clip(box) @ self.T
            + self.new_coefficient
            * self.port.paper.integral(RING.constant(1), rectangle(box))
        )

    def ordinary_crop(self, region):
        f, N = self.mount.native, self.mount.face
        c = f.region.pair.coatings[1]
        if not all(c.label(p) == "ordinary" for p in region):
            raise ValueError("Crop outside the certified ordinary wall")
        p, _ = f.paper.camera(region)
        n, one = N.camera(region)
        extra = (
            f.rp * self.port.paper.camera(region, f.cert.h)
            + self.gain
            * project_polynomials(N.poly, region, N.h, N.frame, (self.port.new,))[0]
        )
        omega = float(solid(region, c.bulb.position, f.region.H))
        return f.rw * (
            (self.rates[0] + self.rates[1]) * omega
            + self.emission * one
            + (f.rp * p + self.gain * n) @ self.T
            + self.new_coefficient * extra
        )


def verify():
    import resource
    from statistics import median

    import mpmath as mp
    from flint import ctx
    from scipy.special import roots_legendre

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .quadratic_polygon_exchange import reference
    from .radial_hidden_paper import box, mids

    with ctx.workprec(320), mp.workdps(60):
        S, _, r, N = fixture_geometry()
        opening = box(("1.62", "1.87"), (".12", ".32"))
        optic, build = timed(Conditional.compile, r, S, opening)
        f = optic.frozen
        m = f.install(N)
        old, publish = timed(Frozen.publish, optic, m, 0.73)
        print(
            "native preparation/publication ms, wall strengths, native four response coefficients",
            build,
            publish,
            list(map(float, optic.eta)),
            list(map(float, optic.coeff)),
            flush=True,
        )

        def points(seq):
            return tuple(tuple(map(Fr, p)) for p in seq)

        tri = points((("1.66", ".14"), ("1.82", ".16"), ("1.72", ".30")))
        quad = points(
            (("1.65", ".15"), ("1.80", ".135"), ("1.84", ".255"), ("1.71", ".293"))
        )
        angular = points((("-.42", "1.30"), (".53", "1.48"), ("-.19", "2.40")))
        diamond = points(
            (("-.45", "1.70"), (".11", "1.35"), (".69", "1.89"), (".02", "2.62"))
        )
        clipbox = box(("1.665", "1.795"), (".156", ".246"))
        camera = rectangle(box((".983", ".998"), (".516", ".531")))
        w = r.pair.coatings[1].o
        paper = f.paper
        q = f.rp * f.rw
        nodes, weights = roots_legendre(6)

        def verify_marginal(field, p, axis):
            # Independent direct slice of the issued field, cut at true rectangle
            # and angular edges. The Gauss rule here only checks the endpoint law.
            lo, hi = f.cert.P[axis]
            knots = {lo, hi, *(a[axis] for a in field.aperture.poly)}
            for a, b in zip(
                field.aperture.poly, field.aperture.poly[1:] + field.aperture.poly[:1]
            ):
                k = 1 - axis
                if min(a[k], b[k]) < p[k] < max(a[k], b[k]):
                    knots.add(
                        a[axis] + (p[k] - a[k]) * (b[axis] - a[axis]) / (b[k] - a[k])
                    )
            cuts = sorted(knots)
            value = 0
            for a, b in pairwise(cuts):
                for t, weight in zip(nodes, weights):
                    loc = list(p)
                    loc[axis] = (a + b + (b - a) * Fr(float(t))) / 2
                    value += (
                        float((b - a) / (2 * (hi - lo))) * weight * field.values(loc)[0]
                    )
            return value

        for shape, mask, taper in (
            (tri, angular, False),
            (tri, angular, True),
            (quad, diamond, False),
        ):
            port, post = timed(
                attach, old, shape, mask, Fr(3, 4), Fr(1, 3), taper=taper
            )
            field = port.paper
            center = tuple(sum(x) / len(mask) for x in zip(*mask))
            # Average-on-average identities and the original local response.
            for p in (center, (f.cert.P[0][1], center[1]), mids(f.cert.P), mask[0]):
                vals = field.values(p)
                for axis in (0, 1):
                    assert np.isclose(
                        verify_marginal(field, p, axis),
                        vals[axis + 1],
                        rtol=3e-13,
                        atol=0,
                    )
                assert np.isclose(
                    vals[0] - q * (np.array(optic.eta, float) @ vals),
                    port.target.values(p)[0],
                    rtol=8e-15,
                )
            # Independent reciprocal cross action uses the older recovered
            # polynomial fields against the newly issued angular law on its raw support.
            ref = tuple(
                polynomial_area(g, paper.poly, paper.frame)
                + 0.75 * polynomial_area(g * field.aperture.paint, mask, paper.frame)
                for g in paper.fields
            )
            cross = f.rp * np.array(ref) / [1, pi, 1] + old.gain * np.array(
                [
                    polynomial_area(g * port.new, m.face.poly, m.face.frame) / unit
                    for g, unit in zip(m.face.fields, (1, pi, 1))
                ]
            )
            assert np.allclose(port.cross, cross, rtol=3e-14, atol=0)
            block = np.block(
                [[old.G, cross[:, None]], [cross[None, :], np.array([[port.direct]])]]
            )
            view = port.project(clipbox)
            for rates, e, extra, gain in (
                ((30, 9, 0), 0.0, 11.0, 0.75),
                ((0, 0, 13), 0.002, 0.0, 0.45),
                ((0, 0, 0), 0.0, 18.0, 0.7),
            ):
                s = port.settle(rates, e, extra, gain)
                row = f.actions @ rates
                row[2] = (
                    f.rw
                    * f.region.C
                    * (f.source_areas[1] - m.omega)
                    * (rates[0] + rates[2])
                )
                strengths = np.r_[f.alpha, gain * float(port.a * area2(shape) / 2)]
                direct = np.r_[
                    row, gain * float(port.b) * port.omega * (rates[0] + extra)
                ]
                sol = np.linalg.solve(
                    np.eye(4) - strengths[:, None] * block,
                    direct + strengths * e * np.r_[m.face.v, port.capacity],
                )
                assert np.allclose(
                    sol, np.r_[s.T, s.new_coefficient], rtol=2e-14, atol=0
                )
                assert np.isclose(
                    s.new_mass, (block @ sol)[3] + e * port.capacity, rtol=3e-14
                )
                if extra != 11:
                    continue
                # Independent source-plane integration of the additional native
                # field on each open piece. The base rows use their physical oracle.
                pr, _ = paper.camera(camera, True)
                nr, v = m.face.camera(camera, True)
                added = 0
                for poly, func in field.pieces:
                    keys = tuple(func.to_dict())
                    row = reference(poly, camera, paper.h, paper.frame, keys)
                    added += sum(
                        float(a) * b for a, b in zip(func.to_dict().values(), row)
                    )
                nkey = tuple(port.new.to_dict())
                nv = sum(
                    float(a) * b
                    for a, b in zip(
                        port.new.to_dict().values(),
                        reference(m.face.poly, camera, m.face.h, m.face.frame, nkey),
                    )
                )
                expect = f.rw * (
                    (rates[0] + rates[1])
                    * float(solid(camera, r.pair.coatings[1].bulb.position, r.H))
                    + (f.rp * pr + s.gain * nr) @ s.T
                    + e * v
                    + s.new_coefficient * (f.rp * added + s.gain * nv)
                )
                projected, t = timed(s.ordinary_crop, camera)
                assert np.isclose(expect, projected, rtol=3e-13, atol=0), (
                    expect,
                    projected,
                )
                loc = tuple(sum(row) / len(shape) for row in zip(*shape))
                print(
                    "window, taper, terms, postselection ms, hidden paper, old matte, new facet, clip, ordinary crop ms",
                    len(mask),
                    taper,
                    len(field.pieces),
                    post,
                    s.point(center),
                    s.point(tuple(sum(row) / len(N) for row in zip(*N))),
                    s.wall(loc, center),
                    s.projected_new(view),
                    projected,
                    t,
                    flush=True,
                )
                print(
                    "old directional wall, ordinary wall, native clip, changed light and prepared new clip ms",
                    s.wall(center, center),
                    s.wall(w, center),
                    s.face_region(box(("-.31", "-.06"), ("1.21", "1.93")), False),
                    median(
                        timed(port.settle, rates, e, extra, gain)[1] for _ in range(51)
                    ),
                    median(timed(s.projected_new, view)[1] for _ in range(51)),
                    flush=True,
                )
        print("peak process RSS", resource.getrusage(0).ru_maxrss)


if __name__ == "__main__":
    verify()
