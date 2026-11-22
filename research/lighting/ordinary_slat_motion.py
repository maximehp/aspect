"""Exact spatial shape derivative of the ordinary bulb-wall-paper supply under physical slat motion."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import prod

import mpmath as mp
import numpy as np
from flint import acb, acb_poly, arb, ctx

from .bare_radial_receiver import quartic_roots
from .conic_solid_angle import _quartic_moments
from .frozen_radial_endpoints import EllipticChart, complex_ball, real
from .rounded_slat_actions import Shadow, Window, mid, position


def shifted(poly, l, h):
    return acb_poly(list(poly))(acb_poly([l, h - l]))


@dataclass(frozen=True)
class Straight:
    H: arb
    e: acb
    d: arb
    A: arb
    interval: tuple
    affine: tuple

    @classmethod
    def prepare(cls, seg, l, h):
        a, b = seg.point(l), seg.point(h)
        e = (b - a) / abs(b - a)
        s, t = ((z * e.conjugate()).real for z in (a, b))
        d = (a * e.conjugate()).imag
        A = (d * d + seg.H * seg.H).sqrt()
        ka, kb = [seg.inverse_depth[0] + v * seg.inverse_depth[1] for v in (l, h)]
        slope = (kb - ka) / (t - s)
        const = ka - s * slope
        return cls(
            seg.H,
            e,
            d,
            A,
            tuple((v + (v * v + A * A).sqrt()) / A for v in (s, t)),
            (
                (e.imag * const, e.imag * slope),
                (-e.real * const, -e.real * slope),
                (0, -1),
            ),
        )

    def read(self, p, h):
        rotated = p * self.e.conjugate()
        norm = ((self.d - rotated.imag) ** 2 + h * h).sqrt()
        z = acb(rotated.real, norm) / self.A
        rad = (1 + z * z).sqrt()
        upper = (acb(0, 1), z + rad, z - rad)
        allp = tuple(q for z in upper for q in (z, z.conjugate()))
        lo, hi = self.interval
        v0 = v1 = arb(0)
        for idx, z in enumerate(upper):
            others = [w for j, w in enumerate(allp) if j != 2 * idx]
            g = self.A**4 * prod((z - w) ** 2 for w in others)
            logder = sum(2 / (z - w) for w in others)
            L = ((hi - z) / (lo - z)).log()
            D = 1 / (lo - z) - 1 / (hi - z)
            f = 64 * z**5 / self.A**2
            s = self.A * (z - 1 / z) / 2
            s1 = self.A * (1 + 1 / z**2) / 2
            common = f / g * (D + (5 / z - logder) * L)
            v0 += 2 * common.real
            v1 += 2 * (s * common + f / g * s1 * L).real
        return tuple(a * v0 + b * v1 for a, b in self.affine)


@dataclass(frozen=True)
class Curve:
    X: acb_poly
    Y: acb_poly
    W: acb_poly
    P: tuple
    roots: tuple
    branches: tuple
    base: object
    chart: object
    numerators: tuple

    @classmethod
    def prepare(cls, seg, l, h):
        xy = shifted(seg.N, l, h)
        X, Y = [acb_poly([getattr(z, axis) for z in xy]) for axis in ("real", "imag")]
        W = shifted(seg.W, l, h)
        # W is positive on the physical interval in this chart.
        L = shifted(seg.inverse_depth, l, h)
        P = X * X + Y * Y + (seg.H * W) ** 2
        px = X.derivative() * W - X * W.derivative()
        py = Y.derivative() * W - Y * W.derivative()
        mult = W**4
        numerators = tuple(mult * v for v in (L * py, -L * px, -(X * px + Y * py)))
        coeff = tuple(mid(q.real) for q in P)
        upper = [v for v in quartic_roots(coeff) if v.imag > 0]
        roots = tuple(a for b in upper for a in (b, b.conjugate()))
        base, *branches = _quartic_moments(
            coeff, [], roots=roots, include_branches=True
        )
        temp = cls(
            X,
            Y,
            W,
            coeff,
            roots,
            tuple(map(complex_ball, branches)),
            real(base),
            None,
            numerators,
        )
        return cls(
            X,
            Y,
            W,
            coeff,
            roots,
            temp.branches,
            temp.base,
            EllipticChart.freeze(temp),
            numerators,
        )

    def read(self, p, h):
        P = acb_poly([real(q) for q in self.P])
        V = (
            (self.X - p.real * self.W) ** 2
            + (self.Y - p.imag * self.W) ** 2
            + (h * self.W) ** 2
        )
        n = self.numerators
        # Known geometric degrees give a constant quotient even if the ball
        # implementation retains tiny high-degree cancellation enclosures.
        out = [f[12] * self.base / (P[4] * V[4] ** 2) for f in n]
        for q, J in zip(self.roots, self.branches):
            z = complex_ball(q)
            coef = J / (P.derivative()(z) * V(z) ** 2)
            for i, a in enumerate(n):
                out[i] += a(z) * coef
        vr = V.roots(arb(2) ** (-ctx.prec // 2), maxprec=ctx.prec * 2)
        for z in (v for v in vr if v.imag > 0):
            j, dj = self.chart.pole(z, derivative=True)
            a, b = V.derivative()(z), P(z)
            weight = 1 / (b * a * a)
            logder = P.derivative()(z) / b + V.derivative().derivative()(z) / a
            for i, f in enumerate(n):
                out[i] += (
                    2
                    * (weight * (f(z) * (dj - logder * j) + f.derivative()(z) * j)).real
                )
        if any(not v.real.is_finite() for v in out):
            raise ArithmeticError(
                "Receiver activates a confluent pole or an unresolved arithmetic cancellation"
            )
        return tuple(v.real for v in out)


@dataclass(frozen=True)
class SupplyMotion:
    pieces: tuple
    lamp: tuple
    center: tuple
    h: arb
    scale: arb

    @classmethod
    def compile(cls, shadow, window, native, center):
        edges, _ = shadow.moving_boundary(window)
        pieces = tuple(
            (Straight if len(seg.W) == 1 else Curve).prepare(seg, l, h)
            for seg, l, h in edges
        )
        # Unit lamp intensity. The wall reflection and the receiving paper are both ordinary.
        g = native.pair.coatings[1].geom
        h = real(g.gap)
        scale = -real(g.paper_rgb[0] * g.wall_rgb[0]) * shadow.H * h * h / arb.pi()
        return cls(pieces, shadow.bulb.position, center, h, scale)

    def field(self, p):
        pt = position(p, self.lamp)
        x, y, z = map(
            sum,
            zip(
                (arb(0), arb(0), arb(0)),
                *(piece.read(pt, self.h) for piece in self.pieces),
            ),
        )
        dx, dy = (real(l - c) for l, c in zip(self.lamp, self.center))
        return tuple(self.scale * v for v in (x, y, z - dy * x + dx * y))


def displaced(data, v, angle):
    """Rigidly move the fixed authored affine metric, including its small anisotropy."""
    from math import lcm

    center = data["boxes"][0]["center"]
    # Rational tangent-half-angle motion agrees to first order with radians.
    u = angle / 2
    sine, cosine = 2 * u / (1 + u * u), (1 - u * u) / (1 + u * u)
    solid = next(d["solid"] for d in data["lampDomains"] if "solid" in d)
    out = []
    for line in solid["rows"]:
        x, y, z, c = map(int, line)
        a, b = x * cosine - y * sine, x * sine + y * cosine
        out.append(
            (
                a,
                b,
                Fr(z),
                c
                + x * center[0]
                + y * center[1]
                - a * (center[0] + v[0])
                - b * (center[1] + v[1]),
            )
        )
    scale = lcm(*(v.denominator for row in out for v in row))
    return {
        "rows": [[int(k * scale) for k in row] for row in out],
        "core": [int(n) * scale for n in solid["core"]],
        "radius": int(solid["radius"]) * scale,
    }


def area_check(static, solid, points, h, H, rgb):
    """Verification only, fresh source-plane integration on the original independent native sweep."""
    from scipy.integrate import quad_vec
    from scipy.special import roots_legendre

    from .cosine_lamp_native_patch import midpoint
    from .native_angular_strength import section
    from .native_wall_outline import aperture, conic, integer_point

    data = static.data
    geom = {"row": static.polygons, "solids": [solid]}
    tri, bands, _ = aperture(geom, target=(0, integer_point(data["lamp"])))
    x0, y0 = map(float, tri[0][:2])
    dx, dy = float(tri[1][0] - tri[0][0]), float(tri[2][1] - tri[0][1])
    lx, ly = map(float, data["lamp"][:2])
    x, y = np.array(points, float).T
    nodes, weights = roots_legendre(40)
    values = np.zeros_like(x)
    for lo, hi, spans in bands:
        if not spans:
            continue
        begin, end = (y0 + dy * float(midpoint(conic["point"](v))) for v in (lo, hi))

        def at(Y, spans=spans):
            d = np.hypot(h, y - Y)
            total = np.zeros_like(x)
            for left, right in spans:
                a, b = (x0 + dx * section(q, (Y - y0) / dy) for q in (left, right))
                l, r = np.arctan((a - x) / d), np.arctan((b - x) / d)
                t = ((r - l)[:, None] * nodes + (l + r)[:, None]) / 2
                X = x[:, None] + d[:, None] * np.tan(t)
                density = H / (H * H + (lx - X) ** 2 + (ly - Y) ** 2) ** 1.5
                total += ((np.cos(t) ** 2 * density) @ weights) * (r - l) / (2 * d**3)
            return total

        values += quad_vec(
            at,
            begin,
            end,
            epsabs=3e-12,
            epsrel=1e-11,
            points=[v for a in y for v in (a - 2 * h, a, a + 2 * h) if begin < v < end],
        )[0]
    return rgb * h * h / np.pi * values


def verify():
    import resource

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .rectangle_lamp_program import rectangle
    from .slat_source_reuse import Static

    with mp.workdps(78), ctx.workprec(380):
        S, _, r, _ = fixture_geometry()
        static = Static.freeze(S.data)
        shadow = Shadow.prepare(S.data)
        geom = r.pair.coatings[1].geom
        win = Window.freeze(static, rectangle(geom.W))
        f, prep = timed(
            SupplyMotion.compile, shadow, win, r, S.data["boxes"][0]["center"][:2]
        )
        print(
            "moving ordinary source boundary lines/conics and derivative compilation ms",
            [sum(isinstance(p, typ) for p in f.pieces) for typ in (Straight, Curve)],
            prep,
            flush=True,
        )
        pts = [
            tuple(map(Fr, p))
            for p in (
                (".25", "1.94"),
                ("-.605", "1.34"),
                (".50", "2.30"),
                ("1.08", ".97"),
            )
        ]
        times = []
        vals = []
        for p in pts:
            got, t = timed(f.field, p)
            vals.append([float(v) for v in got])
            times.append(t)
        print(
            "unit-intensity derivatives at four paper points (x/y metres, z rotation radians), read ms",
            vals,
            times,
            flush=True,
        )
        rgb = float(geom.paper_rgb[0] * geom.wall_rgb[0])

        def value(tx, ty, rot):
            solid = displaced(S.data, (tx, ty), rot)
            return area_check(static, solid, pts, float(geom.gap), float(shadow.H), rgb)

        directions = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -2, Fr(2, 3))]
        for direction in directions:
            analytic = np.array(vals) @ np.array(direction, float)
            rows = []
            for dt in (Fr(1, 2000), Fr(1, 4000)):
                a = value(*(dt * j for j in direction))
                b = value(*(-dt * j for j in direction))
                rows.append((a - b) / (2 * float(dt)))
            independent = (4 * rows[-1] - rows[0]) / 3
            print(
                "motion, relative field derivative error",
                direction,
                (analytic - independent) / np.maximum(abs(analytic), 1e-18),
                flush=True,
            )
            assert np.allclose(analytic, independent, rtol=3e-6, atol=2e-13), (
                direction,
                analytic,
                independent,
            )
        print("peak process RSS", resource.getrusage(0).ru_maxrss)


if __name__ == "__main__":
    verify()
