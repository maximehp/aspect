"""Freeze the native lamp's elliptic charts, then substitute a moving radial receiver."""

from dataclasses import dataclass
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
from flint import acb, acb_poly, arb, ctx

from .bare_radial_receiver import Arc, Line, RadialWall


def real(x):
    if isinstance(x, Fr):
        return arb(x.numerator) / x.denominator
    return arb(mp.nstr(x, mp.mp.dps)) if isinstance(x, mp.mpf) else arb(x)


def complex_ball(x):
    return acb(real(x.real), real(x.imag))


@dataclass(frozen=True)
class EllipticChart:
    a: object
    b: object
    k: arb
    h: arb
    scale: arb
    ends: tuple
    center: object

    @classmethod
    def freeze(cls, arc, begin=0, end=1):
        p, q = arc.roots[::2]
        if p.real == q.real:
            pivot = p.real
            a = b = None
            k, h = sorted((p.imag, q.imag))
            scale = 1 / mp.sqrt(arc.P[-1])
            intervals = ((begin - pivot, end - pivot),)
        else:
            pivot = (abs(q) ** 2 - abs(p) ** 2) / (2 * (q.real - p.real))
            distance = abs(p - pivot)
            a, b = pivot - distance, pivot + distance

            def mob(t):
                return (t - a) / (b - t)

            k, h = sorted((mob(p).imag, mob(q).imag))
            scale = (b - a) / mp.sqrt(mp.polyval(arc.P[::-1], b))
            if begin < b < end:
                intervals = ((mob(begin), mp.inf), (-mp.inf, mob(end)))
            else:
                intervals = (
                    (
                        -mp.inf if b == begin else mob(begin),
                        mp.inf if b == end else mob(end),
                    ),
                )

        def endpoint(v):
            if mp.isinf(v):
                s, c, w = mp.sign(v), mp.mpf(0), mp.mpf(1)
            else:
                s = v / mp.hypot(k, v)
                c = (k / mp.hypot(k, v)) ** 2
                w = mp.hypot(k, v) / mp.hypot(h, v)
            d = c + (k * s / h) ** 2
            args = (c, d, mp.mpf(1))
            frozen = tuple(
                real(x * mp.elliprd(*[args[(i + j) % 3] for j in (1, 2, 0)]))
                if x
                else real(0)
                for i, x in enumerate(args)
            )
            return (
                *map(real, (s**3, s * s, c, d, w, s * mp.elliprf(c, d, 1) / h)),
                frozen,
            )

        return cls(
            None if a is None else real(a),
            None if b is None else real(b),
            real(k),
            real(h),
            real(scale),
            tuple((endpoint(lo), endpoint(hi)) for lo, hi in intervals),
            real(pivot),
        )

    def pole(self, p, *, derivative=False):
        if self.b is None:
            constant, residue, z = 0, 1, p - self.center
        else:
            denominator = self.b - p
            constant, residue, z = (
                1 / denominator,
                (self.b - self.a) / denominator**2,
                (p - self.a) / denominator,
            )
        n = 1 + (self.k / z) ** 2
        A = self.h * self.h + z * z
        root = ((self.k * self.k + z * z) / A).sqrt()
        total = rate = 0
        for lo, hi in self.ends:
            even = even_rate = 0
            for sign, (s3, s2, c, d, w, base, frozen) in ((-1, lo), (1, hi)):
                v = 1 - n * s2
                j = acb.elliptic_rj(c, d, 1, v)
                even += sign * (base + (n - 1) * s3 * j / (3 * self.h))
                if derivative and s3 != 0:
                    dj = -sum(
                        (v * j - x) / (v - a) for a, x in zip((c, d, 1), frozen)
                    ) / (2 * v)
                    even_rate += sign * s3 * (j - (n - 1) * s2 * dj) / (3 * self.h)
            l, h = lo[4], hi[4]
            odd = (
                ((h - root) / (l - root)).log() - ((h + root) / (l + root)).log()
            ) / (2 * A * root)
            base = hi[5] - lo[5]
            part = odd - even / z
            total += constant * base + residue * part
            if derivative:
                dr = root * z * (1 / (self.k * self.k + z * z) - 1 / A)
                log_rate = dr * (
                    1 / (l - root) - 1 / (h - root) + 1 / (l + root) - 1 / (h + root)
                )
                odd_rate = log_rate / (2 * A * root) - odd * (2 * z / A + dr / root)
                dn = -2 * self.k * self.k / z**3
                rate += (
                    residue * residue * (odd_rate + even / z**2 - even_rate * dn / z)
                )
                if self.b is not None:
                    rate += constant**2 * base + 2 * residue * constant * part
        return (
            (self.scale * total, self.scale * rate)
            if derivative
            else self.scale * total
        )


@dataclass(frozen=True)
class CompiledArc:
    chart: EllipticChart
    distance: tuple
    P: acb_poly
    dP: acb_poly
    W: acb_poly
    dW: acb_poly
    branches: tuple
    base: arb
    quotient: arb
    numerator: acb_poly
    numerator_prime: acb_poly

    @classmethod
    def freeze(cls, arc, axis, H):
        P = acb_poly([real(k) for k in arc.P])
        W = acb_poly([real(k) for k in arc.W])
        X = acb_poly([real((v * axis.conjugate()).real) for v in arc.N])
        U = W * W
        branches = tuple(
            (complex_ball(v), 2 * complex_ball(m) * W(complex_ball(v)) ** 3)
            for v, m in zip(arc.roots[::2], arc.branches[::2])
        )
        numerator = W * W * (P.derivative() * W - 2 * P * W.derivative())
        return cls(
            EllipticChart.freeze(arc),
            (P - real(H) ** 2 * U, -2 * X * W, U),
            P,
            P.derivative(),
            W,
            W.derivative(),
            branches,
            real(arc.base),
            real(arc.base * arc.top / arc.P[-1]),
            numerator,
            numerator.derivative(),
        )

    def evaluate(self, r, z, height=False, *, derivative=False):
        A, B, C = self.distance
        V = A + B * r + C * (r * r + z * z)
        roots = V.roots(arb(2) ** (42 - ctx.prec))
        upper = [p for p in roots if p.imag > 0]
        if len(upper) != 2:
            raise ArithmeticError("The moving quartic root pairs were not isolated")
        if height:
            value = -self.W[2] * V[3] / V[4] * self.base
            for p in upper:
                value += 2 * (self.W(p) * self.chart.pole(p)).real
        else:
            dV = V.derivative()
            value = self.quotient / V[4]
            if derivative:
                Vr = B + 2 * r * C
                rate = -value * Vr[4] / V[4]
                Vrr = Vr.derivative()
                d2V = dV.derivative()
            for p, coeff in self.branches:
                term = coeff / V(p)
                value += term.real
                if derivative:
                    rate -= (term * Vr(p) / V(p)).real
            for p in upper:
                v, dp = self.P(p), dV(p)
                weight = self.numerator(p) / (v * dp)
                if derivative:
                    moment, dm = self.chart.pole(p, derivative=True)
                    speed = -Vr(p) / dp
                    dweight = (
                        self.numerator_prime(p) / (v * dp) - weight * self.dP(p) / v
                    ) * speed - weight * (Vrr(p) + d2V(p) * speed) / dp
                    rate += 2 * (dm * speed * weight + moment * dweight).real
                else:
                    moment = self.chart.pole(p)
                value += 2 * (moment * weight).real
            if derivative:
                if not (value.is_finite() and rate.is_finite()):
                    raise ArithmeticError(
                        "Insufficient derivative arithmetic precision"
                    )
                return value.real, rate.real
        if not value.is_finite():
            raise ArithmeticError("Increase arithmetic guard bits for this pencil")
        return value.real


@dataclass(frozen=True)
class Lines:
    tangent: np.ndarray
    d: np.ndarray
    A: np.ndarray
    lo: np.ndarray
    hi: np.ndarray

    @classmethod
    def freeze(cls, lines, axis):
        return cls(
            np.array([complex(axis * k.tangent.conjugate()) for k in lines]),
            *[
                np.array(values, float)[:, None]
                for values in (
                    [k.d for k in lines],
                    [k.A for k in lines],
                    [k.limits[0] for k in lines],
                    [k.limits[1] for k in lines],
                )
            ],
        )

    def evaluate(self, r, z, *, derivative=False):
        target = float(r) * self.tangent[:, None]
        c = (target.real + 1j * np.hypot(float(z), self.d - target.imag)) / self.A
        radical = np.sqrt(1 + c * c)
        p = c + radical
        # The second root is exactly -1/p, including when the first is small.
        p = np.where(abs(p) >= 1, p, c - radical)
        upper = np.concatenate((p, -1 / p), axis=1)
        simple = np.concatenate((upper, upper.conjugate()), axis=1)
        powers = np.log1p((self.hi - self.lo) / (self.lo - simple))
        # Simple roots use the derivative of their own quadratic and the
        # other quadratic, avoiding one partial-fraction product per edge.
        conjugate = c.conjugate()
        simple_den = (
            (2 * upper - 2 * c)
            * (upper**2 - 2 * conjugate * upper - 1)
            * (upper * upper + 1) ** 2
        )
        moving = np.sum(
            16 * upper**2 * (upper**2 - 1) * powers[:, :2] / simple_den,
            axis=1,
            keepdims=True,
        )
        fixed = 1j
        q = (
            16
            * fixed**2
            * (fixed**2 - 1)
            / ((2j) ** 2 * np.prod(fixed - simple, axis=1, keepdims=True))
        )
        dq = (
            2 / fixed
            + 2 * fixed / (fixed**2 - 1)
            - 2 / (2j)
            - np.sum(1 / (fixed - simple), axis=1, keepdims=True)
        )
        log = np.log1p((self.hi - self.lo) / (self.lo - fixed))
        double = (self.hi - self.lo) / ((self.hi - fixed) * (self.lo - fixed))
        value = np.sum(2 * (moving + q * (dq * log + double)).real / self.A**3)
        if not derivative:
            return value
        # Differentiate the rational density on the straight edge itself. The
        # four moving roots and the two fixed roots now all have multiplicity two.
        unit = self.tangent[:, None]
        dc = (
            unit.real
            + 1j
            * unit.imag
            * (target.imag - self.d)
            / np.hypot(float(z), self.d - target.imag)
        ) / self.A
        poles = np.concatenate((upper, np.ones_like(p) * 1j), axis=1)
        all_roots = np.concatenate((poles, poles.conjugate()), axis=1)
        gaps = poles[:, :, None] - all_roots[:, None, :]
        ind = np.arange(3)
        gaps[:, ind, ind] = 1
        log_deriv = 2 * (np.sum(1 / gaps, axis=2) - 1)
        denom = np.prod(gaps, axis=2) ** 2
        t = poles
        q1 = t * t - 2 * c * t - 1
        q2 = t * t - 2 * conjugate * t - 1
        g = dc * q2 + dc.conjugate() * q1
        dg = dc * 2 * (t - conjugate) + dc.conjugate() * 2 * (t - c)
        num = 32 * t**3 * (t * t - 1) * g / self.A**3
        dnum = 32 * ((5 * t**4 - 3 * t * t) * g + t**3 * (t * t - 1) * dg) / self.A**3
        first = (dnum - num * log_deriv) / denom
        logs = np.log1p((self.hi - self.lo) / (self.lo - t))
        double = (self.hi - self.lo) / ((self.hi - t) * (self.lo - t))
        return value, np.sum(2 * (first * logs + num / denom * double).real)

    def height_change(self, r, lo, hi):
        # Compute the log divided difference before rounding either endpoint.
        target = float(r) * self.tangent[:, None]
        delta = float((hi - lo) * (hi + lo))

        def pair(z):
            b = np.hypot(float(z), self.d - target.imag)
            c = (target.real + 1j * b) / self.A
            d = np.sqrt(1 + c * c)
            return b, c, d, np.concatenate((c + d, c - d), axis=1)

        bl, cl, dl, pl = pair(lo)
        bh, ch, dh, ph = pair(hi)
        dc = 1j * delta / (self.A * (bl + bh))
        dr = (ch + cl) / (dh + dl)
        dp = dc * np.concatenate((1 + dr, 1 - dr), axis=1)
        width = self.hi - self.lo
        df = 2 * dp * (1 - ph * pl) / ((1 + ph**2) * (1 + pl**2))
        log_l = np.log1p(width / (self.lo - pl))
        jump = dp * width / ((self.lo - ph) * (self.hi - pl))
        dlog = 0.5 * np.log1p(2 * jump.real + abs(jump) ** 2) + 1j * np.arctan2(
            jump.imag, 1 + jump.real
        )
        running = (
            2
            * np.sum(
                df * log_l + 2 * ph / (1 + ph**2) * dlog, axis=1, keepdims=True
            ).real
        )

        def fixed(h, l, d):
            return d / ((1j - h) * (1j - l))

        fixed_change = fixed(ph, pl, dp) + fixed(
            ph.conjugate(), pl.conjugate(), dp.conjugate()
        )
        fixed_term = (
            2
            * (
                np.sum(fixed_change, axis=1, keepdims=True)
                * np.log1p(width / (self.lo - 1j))
            ).real
        )
        return np.sum((running + fixed_term) / self.A)


@dataclass(frozen=True)
class Endpoints:
    lines: Lines
    arcs: tuple
    H: float

    @classmethod
    def compile(cls, owner):
        return cls(
            Lines.freeze([e for e in owner.edges if isinstance(e, Line)], owner.axis),
            tuple(
                CompiledArc.freeze(e, owner.axis, owner.H)
                for e in owner.edges
                if isinstance(e, Arc)
            ),
            float(owner.H),
        )

    def field(self, r, z, *, derivative=False):
        rr, zz = real(r), real(z)
        line = self.lines.evaluate(r, z, derivative=derivative)
        arcs = [a.evaluate(rr, zz, derivative=derivative) for a in self.arcs]
        scale = -self.H * float(z) / (4 * np.pi * float(r))
        if derivative:
            q = line[0] + sum(float(v[0]) for v in arcs)
            dq = line[1] + sum(float(v[1]) for v in arcs)
            return scale * q, scale * (dq - q / float(r))
        return scale * (line + sum(map(float, arcs)))

    def height_integral(self, r, lo, hi):
        rr, ll, hh = map(real, (r, lo, hi))
        change = self.lines.height_change(r, lo, hi)
        change += sum(
            float(a.evaluate(rr, hh, True) - a.evaluate(rr, ll, True))
            for a in self.arcs
        )
        return -self.H * change / (4 * np.pi * float(r))


def verify():
    import tracemalloc
    from itertools import product
    from statistics import median
    from time import perf_counter_ns

    from .bare_radial_receiver import domain
    from .native_wall_outline import compact_edges
    from .planar_native_umbra import arrangement
    from .studio_lamp_certificate import scene

    data = scene()
    geom = arrangement["native_aperture"]()
    with ctx.workprec(300), mp.workdps(65):
        src = RadialWall.freeze(data, geom, compact_edges(geom))
        with ctx.workprec(160):
            start = perf_counter_ns()
            record = Endpoints.compile(src)
            cold = (perf_counter_ns() - start) / 1e6
            radii = (*domain[0], Fr(42, 5), Fr(8371, 1000))
            heights = (*domain[1], Fr(2, 100))
            err = []
            for r, z in product(radii, heights):
                fresh = float(src.field(r, z))
                fast = record.field(r, z)
                err.append(abs(fast / fresh - 1))
            rows = []
            for r in radii:
                fresh = float(src.height_integral(r, *domain[1]))
                fast = record.height_integral(r, *domain[1])
                rows.append(abs(fast / fresh - 1))
            assert max(err) < 2e-12 and max(rows) < 2e-12, (err, rows)
            print(
                "fixed compiler ms, point/line max relative errors",
                cold,
                max(err),
                max(rows),
            )
            for f, args in (
                (record.field, (radii[-1], heights[-1])),
                (record.height_integral, (radii[-1], *domain[1])),
            ):
                times = []
                for _ in range(51):
                    start = perf_counter_ns()
                    f(*args)
                    times.append((perf_counter_ns() - start) / 1e6)
                tracemalloc.start()
                f(*args)
                _, pk = tracemalloc.get_traced_memory()
                tracemalloc.stop()
                print(
                    "updated coordinates median ms / traced bytes",
                    f.__name__,
                    median(times),
                    pk,
                )


if __name__ == "__main__":
    verify()
