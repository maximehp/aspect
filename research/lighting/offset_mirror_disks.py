"""Direct complete exchange of two laterally displaced mirror-image circles."""

from functools import cache

import mpmath as mp
import sympy as sp

from .disk_return_moments import val


def circle_exchange(mirror, radius, shift):
    if not shift:
        return mirror.exchange(radius)
    t = sp.symbols("t")
    L, R, s, delta = map(sp.Rational, (mirror.distance, radius, mirror.nx, shift))
    P = 1 - 2 * s * s
    d, u, v = 1 + t * t, 1 - t * t, 2 * t
    a = (4 * L * L + delta**2 + 2 * R * R) * d + 4 * L * s * R * u - 2 * delta * R * v
    b = 2 * R * (2 * L * s * d - P * R * u)
    e = 2 * R * (delta * d - R * v)
    z = b * b + e * e
    q = sp.Poly(a * a - z, t)
    numerator = P * v * e + u * b
    den = sp.Poly(d * d * z, t)
    assert (
        q.degree() == 4
        and q.count_roots(-sp.oo, sp.oo) == 0
        and q.gcd(q.diff()).degree() == 0
    )
    assert sp.Poly(z, t).count_roots(-sp.oo, sp.oo) == 0

    # Algebraic roots define the curve. Numerical precision here executes those constants.
    def numeric(v):
        real, imag = v.as_real_imag()
        return mp.mpc(str(real), str(imag))

    _, bb, cc, dd, ee = q.monic().all_coeffs()
    pq = cc - 3 * bb**2 / 8
    eq = dd - bb * cc / 2 + bb**3 / 8
    rq = ee - bb * dd / 4 + bb**2 * cc / 16 - 3 * bb**4 / 256
    # The three roots of the resolvent cubic are one squared real separation and
    # minus the squares of the sum and difference of the two imaginary heights.
    # The largest root gives the conjugate pairing by real arithmetic.
    vv = sp.symbols("v")
    cub = sp.Poly(vv * (vv + pq) ** 2 - 4 * rq * vv - eq**2, vv)
    _, b3, c3, d3 = cub.all_coeffs()
    px = c3 - b3 * b3 / 3
    qx = d3 - b3 * c3 / 3 + 2 * b3**3 / 27
    vertical = eq == 0 and cub.count_roots(0, sp.oo) == 1 and cub.eval(0) == 0
    if vertical:
        mid = -val(bb) / 4
        vals = sp.solve(vv**2 + pq * vv + rq, vv)
        heights = [-val(v) for v in vals]

        def mapped(p):
            return p - mid
    else:
        m2 = (
            2
            * mp.sqrt(-val(px) / 3)
            * mp.cos(mp.acos(val(3 * qx / (2 * px)) * mp.sqrt(-3 / val(px))) / 3)
            - val(b3) / 3
        )
        m = mp.sqrt(m2)
        n = (val(pq) + m2 - val(eq) / m) / 2
        k = (val(pq) + m2 + val(eq) / m) / 2
        p1 = -val(bb) / 4 - m / 2 + mp.j * mp.sqrt(n - m2 / 4)
        p2 = -val(bb) / 4 + m / 2 + mp.j * mp.sqrt(k - m2 / 4)
        mid = (abs(p1) ** 2 - abs(p2) ** 2) / (2 * (p1.real - p2.real))
        rad = abs(p1 - mid)
        left, right = mid - rad, mid + rad

        def mapped(p):
            return (p - left) / (right - p)

        heights = [mapped(p).imag ** 2 for p in (p1, p2)]
    A, B = heights

    def coefficients(poly):
        return [val(c) for c in sp.Poly(poly, t).all_coeffs()]

    qq = coefficients(q)
    denom = coefficients(den)
    S = coefficients(numerator * q.as_expr())
    T = coefficients(numerator * a)
    zroots = []
    for factor in (b + sp.I * e, b - sp.I * e):
        c2, c1, c0 = [
            numeric(j.evalf(mp.mp.dps + 4)) for j in sp.Poly(factor, t).all_coeffs()
        ]
        square = mp.sqrt(c1**2 - 4 * c2 * c0)
        zroots.extend(((-c1 + square) / (2 * c2), (-c1 - square) / (2 * c2)))
    pts = [(p, 1) for p in zroots] + [(mp.j, 2), (-mp.j, 2)]
    assert len(set(zroots)) == 4

    def parts(ns, p, order):
        # Isolate the pole in the known factored integration weight.
        root_product = denom[0] * mp.fprod((p - r) ** m for r, m in pts if r != p)
        n, der = mp.polyval(ns, p, derivative=True)
        high = n / root_product
        if order == 1:
            return high, 0
        low = der / root_product - high * sum(m / (p - r) for r, m in pts if r != p)
        return low, high

    rational = 2 * mp.pi * mp.j * sum(parts(T, p, m)[0] for p, m in pts if p.imag > 0)
    i0 = 2 * mp.elliprf(0, A, B)

    @cache
    def i1(p):
        return 2 * mp.elliprj(0, A, B, p) / 3

    def i2(p):
        return (i1(p) + sum((p * i1(p) - h * i1(h)) / (p - h) for h in (A, B))) / (
            2 * p
        )

    elliptic = (
        S[0] / denom[0] if vertical else mp.polyval(S, right) / mp.polyval(denom, right)
    ) * i0
    for p, m in pts:
        first, second = parts(S, p, m)
        r = mapped(p)
        if vertical:
            single, double = first, second
        else:
            inv = 1 / (right - p)
            single = (first * inv + 2 * second * inv**2) * (1 + r)
            double = second * (inv * (1 + r)) ** 2
        arg = -r * r
        elliptic += single * r * i1(arg)
        if double:
            elliptic += double * (i1(arg) + 2 * r * r * i2(arg))
    elliptic *= (
        1 / mp.sqrt(qq[0])
        if vertical
        else (right - left) / mp.sqrt(mp.polyval(qq, right))
    )
    return val(R) ** 2 * (elliptic - rational).real
