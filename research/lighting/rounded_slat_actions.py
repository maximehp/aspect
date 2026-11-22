"""Direct tangent contours and lamp solid angles for a moving native rounded box."""

from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property
from itertools import pairwise, product

import mpmath as mp
from flint import acb, acb_poly, arb, ctx

from .convex_slat_outline import UnsupportedSupportGeometry, cross, dot, radical_sign
from .frozen_radial_endpoints import EllipticChart, real
from .native_wall_outline import dom, world
from .optimal_native_mixing import intersect
from .ordinary_paper_angular_wall import Bulb
from .planar_gap_exchange import boundary, orient, sides


def sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    if x.is_zero():
        return 0
    raise UnsupportedSupportGeometry(
        "A coincident algebraic boundary needs an exact limiting chart"
    )


def mid(x):
    return mp.mpf(x.mid().str(mp.mp.dps, radius=False))


def mpcomplex(z):
    return mp.mpc(mid(z.real), mid(z.imag))


def det(z, w):
    return z.real * w.imag - z.imag * w.real


def fan(a, b, H):
    ab = a.conjugate() * b
    return 2 * arb.atan2(
        ab.imag,
        (H + (H * H + a.real * a.real + a.imag * a.imag).sqrt())
        * (H + (H * H + b.real * b.real + b.imag * b.imag).sqrt())
        + ab.real,
    )


def quadratic_roots(c, b, a):
    if not sign(a):
        return () if not sign(b) else (-c / b,)
    d = b * b - 4 * a * c
    s = sign(d)
    if s < 0:
        return ()
    if not s:
        return (-b / (2 * a),)
    t = -(b + (1 if b >= 0 else -1) * d.sqrt()) / 2
    return t / a, c / t


@dataclass(frozen=True)
class AngularArc:
    chart: tuple
    zeros: tuple
    weights: tuple

    @classmethod
    def prepare(cls, N, W, H):
        X = acb_poly([v.real for v in N])
        Y = acb_poly([v.imag for v in N])
        weights = acb_poly(list(W))
        P = X * X + Y * Y + (H * weights) ** 2
        # Arithmetic isolation of four roots of the one fixed physical quartic.
        roots = P.roots(arb(2) ** (-ctx.prec // 2), maxprec=ctx.prec * 2)
        upper = [z for z in roots if z.imag > 0]
        if len(upper) != 2:
            raise UnsupportedSupportGeometry(
                "Physical angular arc needs its repeated-root chart"
            )
        p, q = upper
        if not sign(p.real - q.real):
            c = p.real
            a = b = None
            k, h = sorted((p.imag, q.imag))
            scale = 1 / P[4].real.sqrt()
        else:
            c = (
                q.real * q.real + q.imag * q.imag - p.real * p.real - p.imag * p.imag
            ) / (2 * (q.real - p.real))
            radius = abs(p - c)
            a, b = c - radius, c + radius
            k, h = sorted(((z - a) / (b - z)).imag for z in upper)
            scale = (b - a) / (P[4].real.sqrt() * abs(b - p) * abs(b - q))
        z = (N[1] ** 2 - 4 * N[2] * N[0]).sqrt() if not N[2].is_zero() else None
        zeros = (
            ((-N[1] + z) / (2 * N[2]), (-N[1] - z) / (2 * N[2]))
            if z is not None
            else (-N[0] / N[1],)
        )
        if any(not sign(v.imag) for v in zeros):
            raise UnsupportedSupportGeometry(
                "Rotate the solid-angle gauge at an azimuth pole"
            )
        return cls((a, b, c, k, h, scale), zeros, W)

    def flux(self, l, r, H):
        a, b, c, k, h, scale = self.chart

        def endpoint(t, infinity=0):
            if infinity:
                s, w, cs = arb(infinity), arb(1), arb(0)
            else:
                v = t - c if a is None else (t - a) / (b - t)
                rk = (k * k + v * v).sqrt()
                s, cs, w = v / rk, (k / rk) ** 2, rk / (h * h + v * v).sqrt()
            d = cs + (k * s / h) ** 2
            return s**3, s * s, cs, d, w, s * acb.elliptic_rf(cs, d, 1).real / h, ()

        if b is not None and l < b < r:
            ends = ((endpoint(l), endpoint(b, 1)), (endpoint(b, -1), endpoint(r)))
        else:
            ends = ((endpoint(l), endpoint(r)),)
        C = EllipticChart(a, b, k, h, scale, ends, c)
        base = scale * sum(hi[5] - lo[5] for lo, hi in ends)
        # The linear and real constant parts of W/(t-z) have zero azimuth flux.
        m = self.weights[2] * sum(z.imag for z in self.zeros) * base
        az = arb(0)
        for z in self.zeros:
            w0, w1, w2 = self.weights
            m += (((w2 * z + w1) * z + w0) * C.pole(z)).imag
            az += ((r - z) / (l - z)).arg()
        value = az - H * m
        if not value.is_finite():
            raise ArithmeticError("Angular endpoint chart lost arithmetic separation")
        return value


@dataclass(frozen=True)
class Segment:
    N: tuple
    W: tuple
    H: arb
    inverse_depth: tuple

    @classmethod
    def line(cls, a, b, H, depth_a, depth_b):
        return cls((a, b - a), (arb(1),), H, (depth_a, depth_b - depth_a))

    @classmethod
    def corner(cls, a, m, b, H, depth, weight):
        def power(values):
            l, c, r = values
            return l, 2 * (c - l), l - 2 * c + r

        den = a[1]
        if min(sign(q[1] / den) for q in (a, m, b)) <= 0:
            raise UnsupportedSupportGeometry(
                "Corner contact arc crosses the projection horizon"
            )
        return cls(
            power(tuple(q[0] / den for q in (a, m, b))),
            power(tuple(q[1] / den for q in (a, m, b))),
            H,
            power(tuple((depth / den) * u for u in (1, weight, 1))),
        )

    def point(self, t):
        if len(self.W) == 1:
            return self.N[0] + t * self.N[1]
        return ((self.N[2] * t + self.N[1]) * t + self.N[0]) / (
            (self.W[2] * t + self.W[1]) * t + self.W[0]
        )

    @cached_property
    def chart(self):
        return AngularArc.prepare(self.N, self.W, self.H)

    def measure(self, l, r):
        if len(self.W) == 1:
            return fan(self.point(l), self.point(r), self.H)
        return self.chart.flux(l, r, self.H)

    def intersections(self, a, b):
        d = b - a
        coeff = [
            det(d, n - a * (self.W[i] if i < len(self.W) else 0))
            for i, n in enumerate(self.N)
        ]
        for t in quadratic_roots(*coeff, *([arb(0)] * (3 - len(coeff)))):
            if t < 0 or t > 1:
                continue
            v = self.point(t) - a
            u = v.real / d.real if abs(d.real) > abs(d.imag) else v.imag / d.imag
            if u < 0 or u > 1:
                continue
            if not (0 < t < 1 and 0 < u < 1):
                raise UnsupportedSupportGeometry(
                    "A clip vertex meets a native contact; its incidence needs a limiting chart"
                )
            yield t, u


def tangent_contour(leg, H):
    """The wall chart has origin directly beneath the eye and axes of one physical metre."""
    o, _, rows, half, r = leg
    d = tuple(v[0] for v in rows)
    du, dv = (tuple(v[i] - v[0] for v in rows) for i in (1, 2))
    nz = cross(du, dv)
    depth = dot(nz, d)
    center = -dot(nz, o)
    dev = sum(abs(a) * b for a, b in zip(nz, half))
    margin = (
        min(center, depth - center) - dev
        if depth > 0
        else min(-center, center - depth) - dev
    )
    if min(half) <= 0 or margin <= 0 or margin * margin <= r * r * dot(nz, nz):
        raise UnsupportedSupportGeometry(
            "Rounded core must lie strictly between lamp and receiver"
        )
    nx, ny = cross(dv, d), cross(d, du)

    def project(v):
        return acb(dot(nx, v), dot(ny, v)), dot(nz, v)

    centre, weight = project(tuple(-v for v in o))
    inside = centre / weight
    edges = []
    joins = {}
    for free in range(3):
        a, b = (free + 1) % 3, (free + 2) % 3
        for sa, sb in product((-1, 1), repeat=2):
            x, y = sa * half[a] - o[a], sb * half[b] - o[b]
            q = x * x + y * y
            rad = q - r * r
            if rad <= 0:
                if not rad:
                    raise UnsupportedSupportGeometry(
                        "Lamp tangent to a full edge cylinder"
                    )
                continue
            for branch in (-1, 1):
                ca, cb = -r * x, -r * y
                ea, eb = -branch * y, branch * x
                signs = sa * radical_sign(ca, ea, rad), sb * radical_sign(cb, eb, rad)
                if min(signs) < 0:
                    continue
                if not min(signs):
                    raise UnsupportedSupportGeometry(
                        "Face-on tangent requires its limiting support"
                    )
                root = arb(rad).sqrt()
                n = [arb(0)] * 3
                n[a], n[b] = (ca + root * ea) / q, (cb + root * eb) / q
                contacts = []
                for sf in (-1, 1):
                    side = [0] * 3
                    side[a], side[b], side[free] = sa, sb, sf
                    C = tuple(h * s - v for h, s, v in zip(half, side, o))
                    coord = project(tuple(k + r * j for k, j in zip(C, n)))
                    contacts.append(
                        (tuple(side), C, tuple(n), coord, coord[0] / coord[1])
                    )
                l, h = contacts
                if sign(det(h[-1] - l[-1], inside - l[-1])) < 0:
                    l, h = h, l
                edges.append(
                    Segment.line(l[-1], h[-1], H, depth / l[-2][1], depth / h[-2][1])
                )
                for contact, role in ((l, 1), (h, 0)):
                    slots = joins.setdefault(contact[0], {})
                    if role in slots:
                        raise UnsupportedSupportGeometry("Nonregular corner incidence")
                    slots[role] = contact
    if not joins or any(len(v) != 2 for v in joins.values()):
        raise UnsupportedSupportGeometry(
            "Expected a closed contour of alternating tangent and corner pieces"
        )
    for side, (first, last) in (
        (s, (entry[0], entry[1])) for s, entry in joins.items()
    ):
        _, C, n0, start, _ = first
        _, _, n1, end, _ = last
        norm = dot(C, C)
        nc = tuple(-arb(r) * k / norm for k in C)
        u, v = (tuple(j - m for j, m in zip(n, nc)) for n in (n0, n1))
        radiussq = 1 - arb(r * r) / norm
        w = ((1 + dot(u, v) / radiussq) / 2).sqrt()
        middle = tuple(w * m + (a + b) / (2 * w) for m, a, b in zip(nc, u, v))
        # Nonnegative Bernstein coefficients certify the entire minor arc
        # lies in the core vertex's outer normal cone.
        if any(sign(j * s) < 0 for j, s in zip(middle, side)):
            raise UnsupportedSupportGeometry(
                "Native corner needs a different arc in its normal cone"
            )
        control = project(tuple(w * k + r * j for k, j in zip(C, middle)))
        edges.append(Segment.corner(start, control, end, H, depth, w))
    return tuple(edges)


def position(p, lamp):
    return acb(*(real(x - y) for x, y in zip(p, lamp)))


@dataclass(frozen=True)
class Window:
    cells: tuple
    edges: tuple
    angular: tuple

    @classmethod
    def freeze(cls, static, poly):
        cells = orient(
            [tuple(world(v)[:2] for v in pg) for pg in static.polygons["cells"]]
        )
        cells = tuple(q for p in cells if (q := intersect(p, poly)))
        segments = boundary(cells)
        lamp = static.data["lamp"]
        points = tuple(tuple(position(p, lamp) for p in c) for c in cells)
        return cls(
            points,
            segments,
            tuple((position(a, lamp), position(b, lamp)) for a, b in segments),
        )

    def contains(self, z):
        for cell in self.cells:
            vals = [det(b - a, z - a) for a, b in sides(cell)]
            if any(x < 0 for x in vals):
                continue
            if all(x >= 0 for x in vals):
                return True
            raise UnsupportedSupportGeometry(
                "Moving contour coincides with a stationary boundary"
            )
        return False


@dataclass(frozen=True)
class Shadow:
    contour: tuple
    bulb: Bulb
    H: arb

    @classmethod
    def prepare(cls, data):
        lamp = data["lamp"]
        z = next(s["center"][2] for s in data["sheets"] if s["id"] == "north-wall")
        tri = tuple((lamp[0] + i, lamp[1] + j, z) for i, j in ((0, 0), (1, 0), (0, 1)))
        bulb = Bulb.compile(
            data, {"solids": [d.get("solid") for d in data["lampDomains"]]}, tri
        )
        if len(bulb.legs) != 1:
            raise UnsupportedSupportGeometry("Expected one moving rounded blocker")
        H = real(lamp[2] - z)
        return cls(tangent_contour(bulb.legs[0], H), bulb, H)

    def moving_boundary(self, window):
        cuts = [[arb(0), arb(1)] for _ in window.edges]
        accepted = []
        for seg in self.contour:
            knots = [arb(0), arb(1)]
            for j, (a, b) in enumerate(window.angular):
                for t, u in seg.intersections(a, b):
                    knots.append(t)
                    cuts[j].append(u)
            for l, h in pairwise(sorted(knots)):
                if not l < h:
                    raise UnsupportedSupportGeometry(
                        "Overlapping intersection ordinates"
                    )
                if window.contains(seg.point((l + h) / 2)):
                    accepted.append((seg, l, h))
        return accepted, cuts

    def angle(self, window):
        accepted, cuts = self.moving_boundary(window)
        value = -sum((seg.measure(l, h) for seg, l, h in accepted), arb(0))
        conics = sum(len(seg.W) > 1 for seg, _, _ in accepted)
        lines = len(accepted) - conics
        for (a, b), (az, bz), events in zip(window.edges, window.angular, cuts):
            for l, h in pairwise(sorted(events)):
                if not l < h:
                    raise UnsupportedSupportGeometry("Nonregular polygon intersection")
                # A rational witness strictly between algebraic crossings gives
                # the exact finite native first-hit predicate on the entire interval.
                t = Fraction(float((l + h) / 2))
                if not l < real(t) < h:
                    t = Fraction(str(mid((l + h) / 2)))
                    if not l < real(t) < h:
                        raise ArithmeticError(
                            "No separated rational witness at the current arithmetic precision"
                        )
                p = tuple(x + t * (y - x) for x, y in zip(a, b))
                if not dom["blocked"](
                    self.bulb.legs[0], *(x - y for x, y in zip(p, self.bulb.origin))
                ):
                    value += fan(az + l * (bz - az), az + h * (bz - az), self.H)
                    lines += 1
        return value, (lines, conics)


@dataclass(frozen=True)
class SourceEdit:
    static: object
    native: object
    data: dict
    bulb: Bulb

    @cached_property
    def generic(self):
        # A later request for higher-order lamp moments uses its own physical primitive.
        return self.static.source(self.data, self.native)

    @property
    def chart(self):
        return self.generic.chart

    def moments(self, poly):
        return self.generic.moments(poly)


def verify():
    import resource
    from statistics import median

    import numpy as np

    from .curved_shadow_sources import fixture_geometry
    from .independent_polynomial_reflector import Frozen
    from .native_angular_strength import timed
    from .radial_hidden_paper import box, mids
    from .rectangle_lamp_program import rectangle
    from .rotational_paper_mixing import Rotation
    from .slat_source_reuse import Static, rebind
    from .studio_lamp_certificate import scene

    with mp.workdps(65), ctx.workprec(345):
        S, _, r, N = fixture_geometry()
        static, planar = timed(Static.freeze, S.data)
        opening = box(("1.62", "1.87"), (".12", ".32"))
        f = Rotation.compile(r, S, black=opening)
        first = Frozen.publish(f, f.frozen.install(N), 0.73)
        poly = tuple(
            tuple(l + (u - l) * Fraction(x) for (l, u), x in zip(opening, p))
            for p in ((".09", ".12"), (".94", ".28"), (".36", ".92"))
        )
        modes = {(0, 0): Fraction(1), (7, 3): Fraction(3, 4)}
        port = first.attach(poly, modes)
        detector = port.project(box(("1.665", "1.795"), (".156", ".246")))
        targets = (
            rectangle(r.pair.coatings[1].geom.W),
            rectangle(r.U),
            first.mount.shadow,
        )

        def windows():
            return tuple(Window.freeze(static, p) for p in targets)

        regions, freeze = timed(windows)
        print(
            "fixed planar arrangement, three region programs ms, boundary sizes",
            planar,
            freeze,
            [len(w.edges) for w in regions],
        )
        p = mids(r.R)
        q = tuple(sum(coord) / len(N) for coord in zip(*N))
        for angle in (23, 24, 25, -46):
            data, load = timed(scene, angle_degrees=angle)
            _, certify = timed(static.validate, data, f.frozen)

            def measures(data=data):
                sh, sc = timed(Shadow.prepare, data)
                rows, t = timed(lambda: tuple(sh.angle(win) for win in regions))
                return sh, rows, sc, t

            runs = [measures() for _ in range(3)]
            sh, rows, _, _ = runs[-1]
            source = SourceEdit(static, f.frozen, data, sh.bulb)
            (bound, _), update = timed(rebind, port, source, [v for v, k in rows])
            # Independent full algebraic sweep in the authored chart including physical
            # curved occlusion, all six angular moments and all equilibrium responses.
            SS, _, rr, nn = fixture_geometry(angle)
            rot = Rotation.compile(rr, SS, black=opening)
            orig = Frozen.publish(rot, rot.frozen.install(nn), 0.73).attach(poly, modes)
            ref = (
                rot.frozen.source_areas[0],
                rot.frozen.source_areas[1],
                orig.old.mount.omega,
            )
            assert np.allclose([float(v) for v, k in rows], ref, rtol=2e-14, atol=0), (
                ref,
                rows,
            )
            for rates, e, extra, gain in (
                ((30, 9, 0), 0, 11, 0.75),
                ((0, 0, 30), 0.01, 0, 0.45),
            ):
                states = (b.settle(rates, e, extra, gain) for b in (bound, orig))

                def reads(s):
                    return (
                        *s.T,
                        s.new_mass,
                        s.point(p),
                        s.point(q),
                        s.wall(mids(r.U), p),
                        s.projected_new(detector),
                    )

                lhs, rhs = map(reads, states)
                assert np.allclose(lhs, rhs, rtol=3e-14, atol=0), (lhs, rhs)
            assert "generic" not in source.__dict__
            print(
                "slat, sr, retained straight/conic fragments",
                angle,
                [(float(x), size) for x, size in rows],
            )
            print(
                "load, gap + visibility certificate, contour, all changed measures, light update ms",
                load,
                certify,
                median(a for _, _, a, _ in runs),
                median(t for _, _, _, t in runs),
                update,
                flush=True,
            )
        print("peak process RSS", resource.getrusage(0).ru_maxrss)


if __name__ == "__main__":
    verify()
