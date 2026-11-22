"""Bilinear area moments of the true isotropic lamp clipped by moving axis-aligned bounds."""

from dataclasses import dataclass
from itertools import pairwise

import mpmath as mp
from flint import acb_poly

from .bare_radial_receiver import poly, quartic_roots, squared_distance
from .disk_return_moments import val
from .frozen_radial_endpoints import EllipticChart, complex_ball, real


def line_flux(a, b, H):
    """Four oriented Green fluxes for 1,X,Y,XY. Coordinates relative to the lamp."""
    if a.imag == b.imag:
        return (0,) * 4
    if a.real == b.real:
        x = a.real
        A = mp.hypot(H, x)

        def endpoint(y):
            Z = mp.hypot(A, y)
            return (
                mp.atan(x * y / (H * Z)),
                -H * mp.asinh(y / A),
                -H * mp.asinh(x / mp.hypot(H, y)),
                -H * Z,
            )

        return tuple(v - u for u, v in zip(endpoint(a.imag), endpoint(b.imag)))
    slope = (b.real - a.real) / (b.imag - a.imag)
    c = a.real - slope * a.imag
    k = mp.hypot(1, slope)
    y0 = -slope * c / k**2
    A = mp.hypot(H, c / k) / k

    def param(y):
        return mp.exp(mp.asinh((y - y0) / A))

    v0, v1 = map(param, (a.imag, b.imag))
    L = mp.log(v1 / v0) / k
    Y = y0 * L + (mp.hypot(H, abs(b)) - mp.hypot(H, abs(a))) / k**2
    pole = (mp.j * H - y0) / A
    root = mp.sqrt(1 + pole**2)
    # X==0 identically gives zero azimuth flux even when a simple pole conflues.
    if not slope and not c:
        return (0, -H * L, 0, -H * Y)
    p, q = pole + root, pole - root
    P = (mp.log((v1 - p) / (v0 - p)) - mp.log((v1 - q) / (v0 - q))) / (k * A * root)
    return (
        H * ((slope + c / (mp.j * H)) * P).real,
        -H * L,
        H * (slope * L + ((c - slope * H**2 / (mp.j * H)) * P).real),
        -H * Y,
    )


@dataclass(frozen=True)
class Conic:
    P: tuple
    roots: tuple
    constant: tuple
    terms: tuple

    @classmethod
    def freeze(cls, N, weights, H, *, quadratic=False):
        p = squared_distance(N, weights, H)
        roots = [q for q in quartic_roots(p) if q.imag > 0]
        ordered = tuple(v for q in roots for v in (q, q.conjugate()))
        X, Y, W = [
            acb_poly([real(x) for x in q])
            for q in ([n.real for n in N], [n.imag for n in N], weights)
        ]
        h = real(H)
        T = Y.derivative() * W - Y * W.derivative()
        B = Y * Y + h * h * W * W
        polynomials = (h * X * T, -h * T, h * X * Y * T, -h * Y * T)
        denominators = (B, W, W * B, W * W)
        if quadratic:
            tx = X.derivative() * W - X * W.derivative()
            polynomials += (h * X * T, h * Y * tx)
            denominators += (W * W, W * W)
        count = len(polynomials)
        constant = tuple(
            n[len(d) - 1] / d[len(d) - 1] if len(n) >= len(d) else 0
            for n, d in zip(polynomials, denominators)
        )
        # B=(Y+iHW)(Y-iHW) and W are fixed optical polynomials in the edge chart.
        yr = [n.imag for n in N]
        bs = [
            sum(
                yr[i] * yr[j] + H**2 * weights[i] * weights[j]
                for i in range(3)
                for j in range(3)
                if i + j == k
            )
            for k in range(5)
        ]
        wb = [p for p in mp.polyroots(weights[::-1], extraprec=130) if p.imag > 0]
        bb = [p for p in quartic_roots(bs) if p.imag > 0]
        assert len(wb) == 1 and len(bb) == 2
        terms = []
        for v, order in [(v, 1) for v in bb] + [(v, 2) for v in wb]:
            z = complex_ball(v)
            first = [0] * count
            second = [0] * count
            for i in (0, 2) if order == 1 else range(1, count):
                n = polynomials[i]
                d = denominators[i]
                if i < 3:
                    first[i] = n(z) / d.derivative()(z)
                else:
                    dw = W.derivative()(z)
                    second[i] = n(z) / dw**2
                    first[i] = (
                        n.derivative()(z) / dw**2
                        - second[i] * W.derivative().derivative()(z) / dw
                    )
            terms.append((z, order, first, second))
        return cls(tuple(p), ordered, constant, tuple(terms))

    def flux(self, l, h):
        chart = EllipticChart.freeze(self, l, h)
        base = chart.scale * sum(b[5] - a[5] for a, b in chart.ends)
        v = [c * base for c in self.constant]
        for p, order, first, second in self.terms:
            if order == 1:
                m, dm = chart.pole(p), 0
            else:
                m, dm = chart.pole(p, derivative=True)
            for i in range(len(v)):
                v[i] += 2 * (first[i] * m + second[i] * dm).real
        if any(not q.real.is_finite() for q in v):
            raise ArithmeticError(
                "The fixed optical poles require more arithmetic guard bits"
            )
        return tuple(mp.mpf(x.real.mid().str(mp.mp.dps, radius=False)) for x in v)


@dataclass(frozen=True)
class Edge:
    N: tuple
    W: tuple
    curve: object
    H: object
    whole: tuple

    @classmethod
    def freeze(cls, num, den, lamp, H):
        sign = mp.sign(den[0])
        W = tuple(w * sign for w in den)
        N = tuple(
            n * sign - lamp * (W[i] if i < len(W) else 0) for i, n in enumerate(num)
        )
        if len(W) == 1:
            whole = line_flux(N[0] / W[0], sum(N) / W[0], H)
            return cls(N, W, None, H, whole)
        c = Conic.freeze(N, W, H)
        return cls(N, W, c, H, c.flux(0, 1))

    def point(self, t):
        return poly(self.N, t) / poly(self.W, t)

    def roots_at(self, coordinate, cut):
        return self.line_roots(
            1 if coordinate == 0 else 0, 1 if coordinate == 1 else 0, -cut
        )

    def line_roots(self, a, b, c):
        coeff = [
            a * n.real + b * n.imag + c * (self.W[i] if i < len(self.W) else 0)
            for i, n in enumerate(self.N)
        ]
        while coeff and not coeff[-1]:
            coeff.pop()
        if len(coeff) < 2:
            return ()
        if len(coeff) == 2:
            roots = (-coeff[0] / coeff[1],)
        else:
            c, b, a = coeff
            d = b * b - 4 * a * c
            if d < 0:
                return ()
            if not d:
                roots = (-b / (2 * a),)
            else:
                t = -(b + (1 if b >= 0 else -1) * mp.sqrt(d)) / 2
                roots = (t / a, c / t)
        return tuple(x for x in roots if 0 < x < 1)

    def flux(self, a, b, start, stop):
        if a == 0 and b == 1:
            return self.whole
        return self.curve.flux(a, b) if self.curve else line_flux(start, stop, self.H)


def constant_window(l, r):
    return ((l, r, 1, 0),) if l < r else ()


def overlap(l, r, d):
    # Length of [l,r] intersected with [x-d,x+d], in global coordinates x.
    knots = sorted({l - d, l + d, r - d, r + d})
    values = [max(0, min(r, x + d) - max(l, x - d)) for x in knots]
    out = []
    for (a, b), (u, v) in zip(pairwise(knots), pairwise(values)):
        if u or v:
            slope = (v - u) / (b - a)
            out.append((a, b, u - slope * a, slope))
    return tuple(out)


@dataclass(frozen=True)
class LampMoments:
    lamp: tuple
    H: object
    edges: tuple

    @classmethod
    def compile(cls, edges, data):
        lamp = tuple(data["lamp"][:2])
        wall = next(s for s in data["sheets"] if s["id"] == "north-wall")
        H = val(data["lamp"][2] - wall["center"][2])
        xy = mp.mpc(*map(val, lamp))
        return cls(lamp, H, tuple(Edge.freeze(n, d, xy, H) for n, d in edges))

    def apply(self, xpieces, ypieces):
        if not xpieces or not ypieces:
            return mp.mpf(0)
        bands = [
            tuple(
                (val(a - o), val(b - o), val(c + k * o), val(k))
                for a, b, c, k in pieces
            )
            for pieces, o in zip((xpieces, ypieces), self.lamp)
        ]
        cuts = [{s[i] for s in row for i in (0, 1)} for row in bands]
        total = mp.mpf(0)
        for edge in self.edges:
            if not edge.curve and not edge.N[1].imag:
                continue
            knots = sorted(
                {
                    0,
                    1,
                    *(
                        v
                        for axis, c in enumerate(cuts)
                        for u in c
                        for v in edge.roots_at(axis, u)
                    ),
                }
            )
            for l, r in pairwise(knots):
                middle = edge.point((l + r) / 2)
                yband = next((k for k in bands[1] if k[0] <= middle.imag <= k[1]), None)
                if yband is None:
                    continue
                start, end = edge.point(l), edge.point(r)

                def column(x, start=start, end=end):
                    return line_flux(mp.mpc(x, start.imag), mp.mpc(x, end.imag), self.H)

                for a, b, c, k in bands[0]:
                    if middle.real <= a:
                        break
                    target = (
                        column(b) if middle.real >= b else edge.flux(l, r, start, end)
                    )
                    origin = column(a)
                    f, g = yband[2:]
                    v = (c * f, k * f, c * g, k * g)
                    total += sum(w * (u - t) for w, u, t in zip(v, target, origin))
        return total

    def region(self, box):
        return self.apply(*(constant_window(*b) for b in box))

    def weighted_regions(self, point, bands):
        return sum(
            weight * float(self.region(tuple((v - r, v + r) for v in point)))
            for r, weight in bands
        )

    def weighted_projected(self, box, bands):
        return sum(weight * float(self.projected(box, r)) for r, weight in bands)

    def projected(self, box, d):
        return self.apply(*(overlap(*b, d) for b in box))


def certify_optical_poles(data, prepared):
    import sympy as sp

    from .native_wall_outline import dom

    tri, sections, _ = prepared
    light = data["lamp"]
    H = light[2] - tri[0][2]
    dx = tri[1][0] - tri[0][0]
    dy = tri[2][1] - tri[0][1]
    M = sp.Matrix(
        [
            [1 / dx, 0, (light[0] - tri[0][0]) / dx],
            [0, 1 / dy, (light[1] - tri[0][1]) / dy],
            [0, 0, 1],
        ]
    )
    P = sp.diag(1, 1, sp.Rational(H**2))
    lam = sp.Symbol("lambda")
    supporting = {v[0] for _, _, spans in sections for pair in spans for v in pair}
    for coeff in supporting:
        if not dom["conic_determinant"](coeff):
            continue
        c, u, v, t, k, m = coeff
        G = M.T * sp.Matrix([[2 * t, k, u], [k, 2 * m, v], [u, v, 2 * c]]) * M
        assert G.det() and G[:2, :2].det() > 0 and G[0, 0] != 0
        assert G[0, 0] != G[1, 1] or G[0, 1] != 0
        assert sp.discriminant((G + lam * P).det(), lam) != 0
        # Each line Y=+/-iH has two simple finite intersections, neither at X=0.
        y = sp.I * H
        C = G[1, 1] * y**2 + 2 * G[1, 2] * y + G[2, 2]
        B = 2 * (G[0, 1] * y + G[0, 2])
        assert sp.expand(C) != 0 and sp.expand(B**2 - 4 * G[0, 0] * C) != 0


def verify():
    from fractions import Fraction as Fr
    from time import perf_counter_ns

    from flint import ctx

    from .conic_solid_angle import solid_angle
    from .native_wall_outline import aperture, compact_edges
    from .studio_lamp_certificate import scene

    data = scene()
    with ctx.workprec(300), mp.workdps(60):
        prepared = aperture()
        certify_optical_poles(data, prepared)
        edges = compact_edges(prepared=prepared)
        time = perf_counter_ns()
        L = LampMoments.compile(edges, data)
        print(
            "prepare all source edge moments ms",
            (perf_counter_ns() - time) / 1e6,
            flush=True,
        )
        huge = ((-10, 10), (-10, 10))
        ref = solid_angle(
            edges,
            L.lamp,
            data["lamp"][2]
            - next(s for s in data["sheets"] if s["id"] == "north-wall")["center"][2],
        )
        assert abs(L.region(huge) - ref) < mp.mpf("1e-45"), (L.region(huge), ref)
        # Independent per-edge check over actual rational parametrizations, including split curved intervals.
        errors = []
        for e in L.edges:
            for a, b in ((0, 1), (mp.mpf(".23"), mp.mpf(".77"))):

                def f(t, e=e):
                    w = e.point(t)
                    n, dn = mp.polyval(e.N[::-1], t, derivative=True)
                    d, dd = mp.polyval(e.W[::-1], t, derivative=True)
                    dy = ((dn - n * dd / d) / d).imag
                    X, Y = w.real, w.imag
                    v = L.H * dy / mp.hypot(L.H, abs(w))
                    return [
                        v * X / (L.H**2 + Y * Y),
                        -v,
                        v * X * Y / (L.H**2 + Y * Y),
                        -v * Y,
                    ]

                original = [mp.quad(lambda t, i=i: f(t)[i], [a, b]) for i in range(4)]
                actual = e.flux(a, b, e.point(a), e.point(b))
                errors.extend(abs(x - y) for x, y in zip(actual, original))
        assert max(errors) < mp.mpf("1e-43"), mp.nstr(max(errors), 10)
        # An arbitrary physical rectangle cuts through one of the three actual arcs.
        e = next(e for e in L.edges if e.curve)
        z = e.point(mp.mpf(".37"))
        corner = (Fr(str(z.real + val(L.lamp[0]))), Fr(str(z.imag + val(L.lamp[1]))))
        box = (
            (corner[0] - Fr(1, 30), corner[0]),
            (corner[1] - Fr(1, 20), corner[1] + Fr(1, 50)),
        )
        print(
            "whole source; mixed curved rectangle/overlap; max edge check",
            float(ref),
            float(L.region(box)),
            float(L.projected(box, Fr(1, 50))),
            mp.nstr(max(errors), 4),
        )
        # A constant entire box reproduces exactly its solid angle, including an internal source-band split.
        _, y = huge
        v = L.apply(((-10, 0, 1, 0), (0, 10, 1, 0)), (y + (1, 0),))
        assert abs(v - ref) < mp.mpf("1e-45")


if __name__ == "__main__":
    verify()
