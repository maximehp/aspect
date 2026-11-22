"""Finite log/dilog pair primitive for mutually front-facing polygons in distinct planes."""

from fractions import Fraction
from math import atan2, fsum, pi, sqrt

from flint import acb, arb, ctx

from .planar_gap_exchange import sides


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def real(v):
    if isinstance(v, Fraction):
        return arb(v.numerator) / v.denominator
    return arb(float(v)) if not isinstance(v, int) else arb(v)


def edge_term(e, f):
    x, z = e
    y, w = f
    u, v, r = sub(z, x), sub(w, y), sub(x, y)
    uv = dot(u, v)
    if not uv:
        return 0
    N = cross(u, v)
    nsq = dot(N, N)
    if not nsq:
        L = real(dot(u, u)).sqrt()
        crease = cross(r, u)
        h2 = real(dot(crease, crease)) / real(dot(u, u))
        h = h2.sqrt()

        def primitive(a, b):
            numerator = dot(sub(a, b), u)
            t = real(numerator) / L
            if not any(crease):
                return t * t * (abs(t).log() - arb(3) / 2) if numerator else arb(0)
            return (
                (t * t - h2) * (t * t + h2).log() / 2
                - 3 * t * t / 2
                + 2 * h * t * (t / h).atan()
            )

        return -(
            primitive(z, w) - primitive(x, w) - primitive(z, y) + primitive(x, y)
        ) / (4 * arb.pi())
    C = real(nsq).sqrt()
    nh = dot(r, N)
    h = abs(real(nh)) / C
    pg = (sub(x, w), sub(z, w), sub(z, y), r)
    total = C * (h * h).log() if nh else arb(0)
    for p, q in sides(pg):
        k = sub(q, p)
        off = dot(cross(p, k), N)
        if not off:
            continue
        length = real(dot(k, k)).sqrt()
        t = real(dot(p, k)) / length
        d = real(off) / (C * length)
        D = abs(d)
        a = (D * D + h * h).sqrt()

        def endpoint(t, d=d, D=D, a=a):
            if not nh:
                return t * (t * t + d * d).log() - 3 * t + 2 * D * (t / D).atan()
            theta = (t / D).atan()
            unit = acb(0, 2 * theta).exp()
            eta = (h / (a + D)) ** 2
            extra = (
                2 * theta * ((a + D) / h).log()
                - (-eta * unit).polylog(2).imag
                + (-unit).polylog(2).imag
            ) / D
            return (
                t * ((d * d + t * t) / (h * h)).log1p()
                - 3 * t
                + 2 * a * (t / a).atan()
                + h * h * extra
            )

        total += d * (endpoint(t + length) - endpoint(t)) / 2
    return real(uv) * total / (4 * arb.pi() * C)


def coupling(one, two):
    """Oriented facing polygons. Use guard digits for small and grazing footprints."""
    with ctx.workprec(128):
        return float(sum(edge_term(e, f) for e in sides(one) for f in sides(two)))


def polygon_view(receiver, normal, source):
    """Normalized cosine-weighted solid angle, with oriented source vertices."""
    terms = []
    for p, q in sides(source):
        f = tuple(map(float, sub(p, receiver)))
        g = tuple(map(float, sub(q, receiver)))
        # A short polygon edge can subtend a very small angle on a remote face.
        n = cross(f, tuple(map(float, sub(q, p))))
        h = sqrt(dot(n, n))
        if h:
            terms.append(-dot(n, normal) * atan2(h, dot(f, g)) / h)
    value = fsum(terms)
    if abs(value) * 8192 < sum(map(abs, terms)):
        with ctx.workprec(112):
            result = arb(0)
            n = tuple(map(real, normal))
            for p, q in sides(source):
                f, g = (tuple(map(real, sub(v, receiver))) for v in (p, q))
                area_vector = cross(sub(p, receiver), sub(q, p))
                if any(area_vector):
                    arc = tuple(map(real, area_vector))
                    h = dot(arc, arc).sqrt()
                    result -= dot(arc, n) * arb.atan2(h, dot(f, g)) / h
            return float(result / (2 * arb.pi()))
    return float(value / (2 * pi))
