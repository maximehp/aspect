"""Carlson and dilogarithm endpoints for a bare disk footprint and its square."""

from fractions import Fraction as Fr

import mpmath as mp

from .native_edge_return import number, rational_log
from .native_lamp_edges import height, lamp
from .shuttered_artwork import P, h

centre = (Fr(-597, 1000), Fr(2))
radius = Fr(9, 1000)


def val(q):
    if isinstance(q, Fr):
        return mp.mpf(q.numerator) / q.denominator
    return number(q)


def footprint(point, center=centre, gap=h, rad=radius):
    R, H = val(rad), val(gap)
    u = sum((val(x) - val(c)) ** 2 for x, c in zip(point, center))
    a = u + H * H - R * R
    root = mp.hypot(a, 2 * R * H)
    # Rationalized disk formula is also stable at remote points.
    return 2 * R**2 * H**2 / (root * (root + a))


def flux(d, t, gap=h, rad=radius):
    """Oriented radial flux from tangent zero to t along a straight edge."""
    if d == 0 or t == 0:
        return mp.mpf(0), mp.mpf(0)
    if t < 0:
        first, second = flux(d, -t, gap, rad)
        return -first, -second
    R, H = val(rad), val(gap)
    A, B = H**2 - R**2, 2 * H * R
    c = mp.mpc(d * d + A, B)
    b = 1 / c
    e = 1 / d**2
    T = 1 / t**2
    args = (T, T + b, T + b.conjugate())
    coeff = abs(b) ** 2 / e
    other = 2 * b.real - e - coeff
    radical = (
        abs(c)
        / d**2
        * (
            mp.elliprf(*args)
            + coeff * mp.elliprj(*args, T) / 3
            + other * mp.elliprj(*args, T + e) / 3
        )
    ).real
    rational = mp.atan(t / abs(d)) / abs(d)
    first = d * (t + (H**2 + R**2) * rational - radical) / 4
    # z(1-z)=B^2/[4((u+A)^2+B^2)]. An arctangent difference
    # equals the change in the argument of -u-A+iB with a consistent sign.
    z = mp.sqrt(-c)
    roots = [z, -z]

    def log(t):
        return mp.log(t * t + c)

    # atan((u+A)/B)-atan(A/B)=arg(A+iB)-arg(u+A+iB) for B>0.
    log_term = rational_log([1], {1j * d: 1, -1j * d: 1}, roots, log, mp.mpf(0), t)
    correction = d * B / 8 * (mp.arg(mp.mpc(A, B)) * rational - log_term)
    return first, first - correction


def moments(rect, center=centre, gap=h, rad=radius):
    total = [0, 0]
    for i in (0, 1):
        fixed = [val(q) - val(center[i]) for q in rect[i]]
        ends = [val(q) - val(center[1 - i]) for q in rect[1 - i]]
        for normal, d in zip((-1, 1), fixed):
            # For negative boundary offset the tangent coordinate may point
            # either way; use the physical signed conormal on the flux only.
            lo = flux(d, ends[0], gap, rad)
            hi = flux(d, ends[1], gap, rad)
            for j in (0, 1):
                total[j] += normal * (hi[j] - lo[j])
    return tuple(total)


def disk_mass_on_concentric(rad):
    H, R, u = val(h), val(radius), val(rad) ** 2
    return mp.pi * (u - mp.hypot(u + H * H - R * R, 2 * R * H) + H * H + R * R) / 2


def lamp_angle(center=centre, rad=radius, light=lamp, lamp_height=height):
    b = mp.sqrt(sum((val(c) - val(l)) ** 2 for c, l in zip(center, light)))
    H, R = val(lamp_height), val(rad)
    q = (b + R) ** 2
    k = H * H + q
    m, n = 4 * b * R / k, 4 * b * R / q
    assert b > R
    return 2 * H / mp.sqrt(k) * ((b * b - R * R) / q * mp.ellippi(n, m) - mp.ellipk(m))


def verify():
    import math

    from scipy.integrate import dblquad

    with mp.workdps(40):
        first, second = moments(P)
        R, H = float(radius), float(h)
        ox, oy = map(float, centre)

        def integrand(y, x):
            a = (x - ox) ** 2 + (y - oy) ** 2 + H * H - R * R
            d = math.hypot(a, 2 * R * H)
            return 2 * R**2 * H**2 / (d * (d + a))

        box = list(map(float, (*P[0], *P[1])))
        for i, reference in enumerate((first, second), 1):
            v = dblquad(
                lambda y, x, power=i: integrand(y, x) ** power,
                *box,
                epsabs=1e-14,
                epsrel=1e-11,
            )[0]
            assert abs(float(reference) - v) < 1e-13
            print(
                "native paper integral of disk footprint power",
                i,
                mp.nstr(reference, 22),
                "area difference",
                float(reference) - v,
            )
        omega = lamp_angle()
        lx, ly = map(float, lamp)
        L = float(height)
        independent = dblquad(
            lambda r, theta: (
                r
                * L
                / (
                    L * L
                    + (ox + r * math.cos(theta) - lx) ** 2
                    + (oy + r * math.sin(theta) - ly) ** 2
                )
                ** 1.5
            ),
            0,
            2 * math.pi,
            0,
            R,
        )[0]
        assert abs(float(omega) - independent) < 1e-17
        print("actual lamp solid angle", mp.nstr(omega, 19), "direct area", independent)


if __name__ == "__main__":
    verify()
