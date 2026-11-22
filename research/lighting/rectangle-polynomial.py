"""Lambertian transfer of a spatial polynomial on a clear rectangular aperture.

Integrate all monomials by two endpoint recurrences. The sole series variable
is a normalized squared distance. Its full remainder bounds the physical value.
"""

from fractions import Fraction as Q
from itertools import product
from math import comb

from flint import arb, ctx, fmpq, fmpq_mpoly_ctx

ring = fmpq_mpoly_ctx.get(("u", "v"))


def fq(x):
    return fmpq(x.numerator, x.denominator)


def ball(x):
    return arb(fq(x))


def interval_moments(a, b, degree, mid, scale, count):
    # Integrate t^degree [(mid-t²)/scale]^k over [a,b] for all required k.
    a, b, mid, scale = map(ball, (a, b, mid, scale))
    low, high = (mid - a * a) / scale, (mid - b * b) / scale
    L, H = a ** (degree + 1), b ** (degree + 1)
    moments = [(H - L) / (degree + 1)]
    for k in range(1, count + 1):
        L *= low
        H *= high
        moments.append(
            (H - L + 2 * k * mid / scale * moments[-1]) / (degree + 1 + 2 * k)
        )
    return moments


class RectanglePolynomial:
    def __init__(self, vertices, center, emission):
        self.bounds = [
            (min(v[k] for v in vertices), max(v[k] for v in vertices)) for k in range(3)
        ]
        if len(set(map(tuple, vertices))) != 4 or set(map(tuple, vertices)) != set(
            product(*(set(x) for x in self.bounds))
        ):
            raise ValueError("Expected a full axial source rectangle")
        self.axis = next(k for k, (a, b) in enumerate(self.bounds) if a == b)
        self.dims = [k for k in range(3) if k != self.axis]
        self.center = list(map(Q, center))
        self.terms = emission

    def __call__(self, p, normal, tolerance):
        p, normal = list(map(Q, p)), list(map(Q, normal))
        if tolerance <= 0 or sum(x * x for x in normal) != 1:
            raise ValueError("Expected a positive tolerance and a unit receiver normal")
        plane = self.bounds[self.axis][0]
        height = abs(plane - p[self.axis])
        if height == 0:
            return [arb(0)] * 3
        uv = ring.gens()
        delta = [ring.constant(fq(plane - p[self.axis])) for _ in range(3)]
        for k, t in zip(self.dims, uv):
            delta[k] = t
        polynomial = [ring.constant(0) for _ in range(3)]
        facing = sum(x * fq(k) for x, k in zip(delta, normal))
        intervals = [
            (self.bounds[k][0] - p[k], self.bounds[k][1] - p[k]) for k in self.dims
        ]
        if min(facing(fq(a), fq(b)) for a, b in product(*intervals)) < 0:
            raise ValueError("Clip the physical receiver horizon first")
        for term in self.terms:
            term_poly = facing
            for k, power in enumerate(term["powers"]):
                term_poly *= (delta[k] + fq(p[k] - self.center[k])) ** power
            for i, c in enumerate(term["rgb"]):
                polynomial[i] += fq(Q(c)) * term_poly
        sq = [
            (0 if a <= 0 <= b else min(a * a, b * b), max(a * a, b * b))
            for a, b in intervals
        ]
        mid = [Q(a + b, 2) for a, b in sq]
        scale = height**2 + sum(mid)
        q = sum(b - a for a, b in sq) / (2 * scale)
        coefficients = [
            {tuple(map(int, key)): v for key, v in poly.to_dict().items()}
            for poly in polynomial
        ]
        powers = set().union(*coefficients)
        if not powers:
            return [arb(0)] * 3
        (a, b), (c, d) = intervals
        size = max(
            sum(
                abs(Q(int(v.p), int(v.q)))
                * max(abs(a), abs(b)) ** i
                * max(abs(c), abs(d)) ** j
                for (i, j), v in poly.items()
            )
            for poly in coefficients
        )
        bound = height * (b - a) * (d - c) * size / scale**2  # pi > 1
        with ctx.workprec(160):
            z = ball(q)
            n = 0
            err = ball(bound) * z * (2 - z) / (1 - z) ** 2
            while err >= ball(tolerance) / 4:
                n += 1
                err = (
                    ball(bound) * z ** (n + 1) * ((n + 2) - (n + 1) * z) / (1 - z) ** 2
                )
        # Max |t1|+max |t2|=q. The sums of absolute binomial terms
        # are bounded too. Increase precision on cancellation in the normal.
        bits = 160
        while True:
            with ctx.workprec(bits):
                tables = [
                    {
                        i: interval_moments(*pair, i, m, scale, n)
                        for i in {e[k] for e in powers}
                    }
                    for k, (pair, m) in enumerate(zip(intervals, mid))
                ]
                vals = {}
                for i, j in powers:
                    u, v = tables[0][i], tables[1][j]
                    vals[i, j] = sum(
                        (k + 1)
                        * sum(comb(k, l) * u[l] * v[k - l] for l in range(k + 1))
                        for k in range(n + 1)
                    )
                result = [
                    sum((arb(c) * vals[key] for key, c in poly.items()), arb(0))
                    * ball(height / scale**2)
                    / arb.pi()
                    + arb(0, err.abs_upper())
                    if poly
                    else arb(0)
                    for poly in coefficients
                ]
                if all(w.is_finite() and w.rad() < ball(tolerance) for w in result):
                    return result
            bits *= 2
