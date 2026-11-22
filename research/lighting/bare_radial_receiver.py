"""Bare finite radial face under the actual lamp reflected once by the native wall."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import prod

import mpmath as mp

from .conic_solid_angle import _quartic_moments
from .disk_return_moments import val
from .native_edge_return import pole_moment
from .native_wall_outline import aperture, compact_edges
from .native_wall_quadratic import Pair
from .planar_native_umbra import PlanarShadow, arrangement
from .studio_lamp_certificate import scene

direction = (Fr(285, 293), Fr(-68, 293))
domain = ((Fr(834, 100), Fr(846, 100)), (Fr(16, 1000), Fr(24, 1000)))


def squared_distance(N, W, h):
    return [
        sum(
            (N[j] * N[n - j].conjugate()).real + h * h * W[j] * W[n - j]
            for j in range(max(0, n - 2), min(2, n) + 1)
        )
        for n in range(5)
    ]


def poly(coeff, t):
    return mp.polyval(coeff[::-1], t)


def quartic_roots(c):
    return mp.polyroots(c[::-1], extraprec=180, maxsteps=500)


@dataclass(frozen=True)
class Line:
    d: object
    tangent: object
    A: object
    limits: tuple

    @classmethod
    def freeze(cls, N, H):
        step = N[1]
        tangent = step / abs(step)
        local = N[0] * tangent.conjugate()
        A = mp.hypot(local.imag, H)
        t = local.real
        return cls(
            local.imag,
            tangent,
            A,
            tuple(mp.exp(mp.asinh(s / A)) for s in (t, t + abs(step))),
        )

    def poles(self, offset, z):
        target = offset * self.tangent.conjugate()
        b = mp.hypot(z, self.d - target.imag)
        c = mp.mpc(target.real, b) / self.A
        root = mp.sqrt(1 + c * c)
        upper = (c + root, c - root)
        return tuple(p for v in upper for p in (v, v.conjugate()))

    def read(self, offset, z):
        roots = [(p, 1) for p in self.poles(offset, z)] + [
            (mp.j, 2),
            (-mp.j, 2),
        ]
        total = 0
        for p, m in roots:
            num = 16 * p * p * (p * p - 1) / self.A**3
            other = [(q, n) for q, n in roots if q != p]
            coeff = num / prod((p - q) ** n for q, n in other)
            total += coeff * pole_moment(p, m, *self.limits)
            if m == 2:
                deriv = 2 / p + 2 * p / (p * p - 1) - sum(n / (p - q) for q, n in other)
                total += coeff * deriv * pole_moment(p, 1, *self.limits)
        return total.real

    def height_primitive(self, offset, z):
        # Positive real rationalization of d(log D)/sqrt(S). The -2 ds/s
        # from the homogeneous denominator is independent of height and cancels.
        roots = self.poles(offset, z)
        value = sum(
            2 * p / (self.A * (p * p + 1)) * pole_moment(p, 1, *self.limits)
            for p in roots
        )
        for p in (mp.j, -mp.j):
            value += (
                sum(1 / (p - q) for q in roots)
                * pole_moment(p, 1, *self.limits)
                / self.A
            )
        return value.real


@dataclass(frozen=True)
class Arc:
    N: tuple
    W: tuple
    P: tuple
    roots: tuple
    base: object
    branches: tuple
    top: object

    @classmethod
    def freeze(cls, N, W, H):
        P = squared_distance(N, W, H)
        roots = quartic_roots(P)
        upper = [p for p in roots if p.imag > 0]
        ordered = [p for q in upper for p in (q, q.conjugate())]
        base, *branches = _quartic_moments(P, [], roots=roots, include_branches=True)
        # The degree-five coefficient of P'W-2PW' vanishes identically.
        top = W[2] ** 2 * (2 * P[4] * W[1] - P[3] * W[2])
        return cls(
            tuple(N), tuple(W), tuple(P), tuple(ordered), base, tuple(branches), top
        )

    def read(self, offset, z):
        N, W, P = self.N, self.W, self.P
        V = squared_distance([n - offset * w for n, w in zip(N, W)], W, z)
        roots = quartic_roots(V)
        # Real coefficients pair all conjugate residues.
        upper = [v for v in roots if v.imag > 0]
        _, *parts = _quartic_moments(P, upper, roots=self.roots)
        total = self.top * self.base / (P[-1] * V[-1])
        for v, term in zip(upper, parts):
            w, dw = mp.polyval(W[::-1], v, derivative=True)
            p, dp = mp.polyval(P[::-1], v, derivative=True)
            _, dv = mp.polyval(V[::-1], v, derivative=True)
            total += 2 * (term * w * w * (dp * w - 2 * p * dw) / (dv * p)).real
        for v, term in zip(self.roots, self.branches):
            total += term * poly(W, v) ** 3 / poly(V, v)
        return total.real

    def height_primitive(self, offset, z):
        V = squared_distance(
            [n - offset * w for n, w in zip(self.N, self.W)], self.W, z
        )
        upper = [v for v in quartic_roots(V) if v.imag > 0]
        _, *parts = _quartic_moments(self.P, upper, roots=self.roots)
        # The linear polynomial part of W V'/V cancels between heights.
        return -self.W[2] * V[3] / V[4] * self.base + 2 * sum(
            (poly(self.W, v) * m).real for v, m in zip(upper, parts)
        )


@dataclass(frozen=True)
class RadialWall:
    edges: tuple
    H: object
    axis: object
    clearance: Fr

    @classmethod
    def freeze(cls, data, geom, edges):
        g = Pair.compile(data)
        wall = next(s for s in data["sheets"] if s["id"] == "north-wall")
        lamp = data["lamp"]
        H = val(lamp[2] - wall["center"][2])
        lamp_xy = mp.mpc(*map(val, lamp[:2]))
        e = direction
        assert sum(x * x for x in e) == 1
        vis = PlanarShadow.compile(g, geom)
        margin = min(
            e[1] * (x - lamp[0]) - e[0] * (y - lamp[1]) for pg in vis.lit for x, y in pg
        )
        assert margin > 0
        for r, z in product(*domain):
            x, y = (l + r * k for l, k in zip(lamp, e))
            assert all(a <= t <= b for t, (a, b) in zip((x, y), g.W))
            assert (
                0 < z < g.gap
                and x > (1 - z / g.gap) * g.W[0][1] + z / g.gap * g.P[0][1]
            )
        compiled = []
        for num, den in edges:
            if len(den) == 1:
                compiled.append(
                    Line.freeze([num[0] / den[0] - lamp_xy, num[1] / den[0]], H)
                )
            else:
                sign = mp.sign(den[0])
                W = [sign * w for w in den]
                N = [sign * n - lamp_xy * w for n, w in zip(num, W)]
                compiled.append(Arc.freeze(N, W, H))
        return cls(tuple(compiled), H, mp.mpc(*map(val, e)), margin)

    def field(self, r, z):
        r, z = map(val, (r, z))
        return (
            -self.H
            * z
            * sum(edge.read(r * self.axis, z) for edge in self.edges)
            / (4 * mp.pi * r)
        )

    def height_integral(self, r, lo, hi):
        r, lo, hi = map(val, (r, lo, hi))
        off = r * self.axis
        total = sum(
            edge.height_primitive(off, hi) - edge.height_primitive(off, lo)
            for edge in self.edges
        )
        return -self.H * total / (4 * mp.pi * r)


def geometry_certificate(data, prepared):
    """Rational whole-face proof of separated simple optical poles."""
    import sympy as sp

    tri, bands, _ = prepared
    supports = {cf for _, _, spans in bands for pair in spans for cf, _ in pair}
    lamp = data["lamp"]
    wall = next(s for s in data["sheets"] if s["id"] == "north-wall")
    H = lamp[2] - wall["center"][2]
    dx = tri[1][0] - tri[0][0]
    dy = tri[2][1] - tri[0][1]
    a, b = direction
    # Homogeneous transform from physical (radial, tangential) to aperture chart.
    M = sp.Matrix(
        [
            [a / dx, -b / dx, (lamp[0] - tri[0][0]) / dx],
            [b / dy, a / dy, (lamp[1] - tri[0][1]) / dy],
            [0, 0, 1],
        ]
    )
    rr, ss = domain
    sq = (ss[0] ** 2, ss[1] ** 2)
    rc, sc = (sum(k) / 2 for k in (rr, sq))
    dr, ds = ((k[1] - k[0]) / 2 for k in (rr, sq))
    R, S, L = sp.symbols("R S L")
    r, z2 = R + rc, S + sc
    # Distinct roots of the pencil determinant imply four transverse intersections.
    # In its three distinct eigenvector directions the symmetric forms diagonalize.
    V = sp.Matrix([[1, 0, -r], [0, 1, 0], [-r, 0, r * r + z2]])
    P = sp.diag(1, 1, sp.Rational(H**2))

    def excludes_zero(f):
        poly = sp.Poly(f, R, S)
        constant = abs(poly.coeff_monomial(1))
        excursion = sum(abs(c) * dr**i * ds**j for (i, j), c in poly.terms() if i + j)
        return constant > excursion

    curved = 0
    for c, u, v, t, k, m in supports:
        if not (t or k or m):
            # Dot of the world line's tangent with e. The conjugate simple
            # line poles cannot coincide with a branch of its lamp radical.
            assert a * v / dy - b * u / dx
            continue
        G = M.T * sp.Matrix([[2 * t, k, u], [k, 2 * m, v], [u, v, 2 * c]]) * M
        if G.det() == 0:
            assert G[1, 1] != 0
            continue
        assert G[0, 0] != G[1, 1] or G[0, 1] != 0  # No circular points at infinity.
        assert sp.discriminant((G + L * P).det(), L) != 0
        disc = sp.discriminant((G + L * V).det(), L)
        assert excludes_zero(disc)
        # A finite common root of both circles would lie at real xi and
        # nonzero purely imaginary eta. Its imaginary conic equation is linear.
        twice_r_xi = r * r + z2 - H * H
        imag = G[0, 1] * twice_r_xi + 2 * r * G[1, 2]
        real = (
            (G[0, 0] - G[1, 1]) * twice_r_xi**2
            + 4 * r * G[0, 2] * twice_r_xi
            + 4 * r * r * (G[2, 2] - G[1, 1] * H * H)
        )
        assert excludes_zero(imag) or excludes_zero(real)
        curved += 1
    return len(supports), curved


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import numpy as np
    from flint import ctx
    from scipy.integrate import quad_vec

    data = scene()
    g = Pair.compile(data)
    geom = arrangement["native_aperture"]()
    lamp = mp.mpc(*map(val, data["lamp"][:2]))
    with ctx.workprec(320), mp.workdps(70):
        start = perf_counter_ns()
        prepared = aperture(geom)
        edges = compact_edges(prepared=prepared)
        geometry = (perf_counter_ns() - start) / 1e6
        start = perf_counter_ns()
        print(
            "support certificates",
            geometry_certificate(data, prepared),
            "ms",
            (perf_counter_ns() - start) / 1e6,
        )
        start = perf_counter_ns()
        owner = RadialWall.freeze(data, geom, edges)
        prepare = (perf_counter_ns() - start) / 1e6
        pts = (*product(*domain), (Fr(84, 10), Fr(2, 100)))
        print(
            "outline / prepare ms; lines/arcs; sided margin",
            geometry,
            prepare,
            len(edges),
            sum(isinstance(k, Arc) for k in owner.edges),
            float(owner.clearance),
        )
        for r, z in pts:
            off = owner.axis * val(r)
            height = val(z)
            errors = []
            for (num, den), compiled in zip(edges, owner.edges):

                def integrand(s, num=num, den=den, off=off, height=height):
                    w, dw = mp.polyval(num[::-1], s, derivative=True)
                    D, dD = mp.polyval(den[::-1], s, derivative=True)
                    dw = (dw - w * dD / D) / D
                    w = w / D - lamp
                    return (
                        2
                        * (w.conjugate() * dw).real
                        / (
                            (abs(w - off) ** 2 + height**2)
                            * mp.hypot(owner.H, abs(w)) ** 3
                        )
                    )

                errors.append(
                    abs(mp.quad(integrand, [0, 1]) - compiled.read(off, height))
                )
            assert max(errors) < mp.mpf("1e-45"), max(errors)
            result = owner.field(r, z) * val(data["rgb"][0] * g.wall_rgb[0])
            print(
                "r,z / red first irradiance / max edge error",
                float(r),
                float(z),
                mp.nstr(result, 15),
                mp.nstr(max(errors), 4),
            )
        # Independent physical area integral of the original two cosines, source and visibility.
        tgt = np.array([complex(lamp + owner.axis * val(r)) for r, z in pts])
        heights = np.array([float(z) for r, z in pts])
        origin = complex(-1.5, 1)
        axis = complex(owner.axis)
        H = float(owner.H)
        factor = float(data["rgb"][0] * g.wall_rgb[0]) * H / np.pi
        acc = np.zeros(len(pts))
        for num, den in edges:
            N = np.array(num, dtype=complex)
            D = np.array(den, dtype=float)
            dn = np.polynomial.polynomial.polyder(N)
            dd = np.polynomial.polynomial.polyder(D)

            def scan(s, N=N, D=D, dn=dn, dd=dd):
                ev = np.polynomial.polynomial.polyval
                q = ev(s, D)
                w = ev(s, N) / q
                dw = (ev(s, dn) - w * ev(s, dd)) / q
                step = w - origin
                jac = (step.conjugate() * dw).imag

                def radial(t):
                    xy = origin + t * step
                    y = ((xy - complex(lamp)) * axis.conjugate()).imag
                    return (
                        -t
                        * jac
                        * factor
                        * y
                        * heights
                        / (
                            (H * H + abs(xy - complex(lamp)) ** 2) ** 1.5
                            * (abs(xy - tgt) ** 2 + heights**2) ** 2
                        )
                    )

                return quad_vec(radial, 0, 1, epsabs=1e-17, epsrel=1e-10)[0]

            acc += quad_vec(scan, 0, 1, epsabs=1e-17, epsrel=1e-10)[0]
        fresh = np.array(
            [
                float(owner.field(r, z) * val(data["rgb"][0] * g.wall_rgb[0]))
                for r, z in pts
            ]
        )
        assert np.allclose(fresh, acc, rtol=5e-12, atol=0), (fresh, acc)
        print("physical area max relative difference", np.max(abs(fresh / acc - 1)))
        times = []
        for _ in range(3):
            start = perf_counter_ns()
            owner.field(*pts[-1])
            times.append((perf_counter_ns() - start) / 1e6)
        tracemalloc.start()
        owner.field(*pts[-1])
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print("point median ms/traced bytes", median(times), peak)


if __name__ == "__main__":
    verify()
