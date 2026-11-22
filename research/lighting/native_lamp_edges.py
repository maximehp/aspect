"""Elementary endpoint fields for the actual isolated lamp and moving paper shadow."""

import cmath
import math
from fractions import Fraction as Fr
from statistics import median
from time import perf_counter_ns

import mpmath as mp

from .shuttered_artwork import P, W, h, rho_p, rho_w

lamp = (Fr(-11, 2), Fr(79, 20))
height = Fr(28, 5)
magnification = height / (height - Fr(h))
shadow = tuple(tuple(l + magnification * (Fr(a) - l) for a in bound) for l, bound in zip(lamp, P))
assert all(lo < a < b < hi for (lo, hi), (a, b) in zip(W, shadow))


def scalar(q, high):
    r = Fr(q)
    return mp.mpf(r.numerator) / r.denominator if high else float(r)


def edge(receiver, axis, fixed, interval, normal_speed, high=False):
    """Integral of the native first-transfer density with affine edge velocity.

    The speed is c0+c1*(t-lamp_t). All real segments lie above the finite gap.
    """
    conv = lambda q: scalar(q, high)
    root, log = (mp.sqrt, mp.log) if high else (cmath.sqrt, cmath.log)
    hypot, asinh, exp, pi = (
        (mp.hypot, mp.asinh, mp.exp, mp.pi) if high else (math.hypot, math.asinh, math.exp, math.pi)
    )
    xx, yy = map(conv, (receiver[axis], receiver[1 - axis]))
    lx, ly = map(conv, (lamp[axis], lamp[1 - axis]))
    e = conv(fixed)
    gap, H = conv(h), conv(height)
    A, B = hypot(gap, xx - e), hypot(H, lx - e)
    lo, hi = [exp(asinh((conv(q) - ly) / B)) for q in interval]
    c0, c1 = map(conv, normal_speed)
    # Only one root from each conjugate pair is needed in the real integral.
    d = (yy - ly + 1j * A) / B
    z = d + root(d * d + 1)
    if abs(z) < 1:
        z = d - root(d * d + 1)
    other = -1 / z
    upper = [1j, z, other]
    all_poles = [*upper, *(p.conjugate() for p in upper)]
    if yy == ly:
        raise ValueError("This edge polarization is certified on the native paper chart")

    def numerator(t):
        return c0 * t**5 + c1 * B * (t**6 - t**4) / 2

    def derivative(t):
        return 5 * c0 * t**4 + c1 * B * (6 * t**5 - 4 * t**3) / 2

    total = 0
    for c in upper:
        distinct = [r for r in all_poles if r != c]
        denom = math.prod((c - r) ** 2 for r in distinct)
        double = numerator(c) / denom
        simple = derivative(c) / denom - double * sum(2 / (c - r) for r in distinct)
        total += (
            2 * (simple * (log(hi - c) - log(lo - c)) + double * (1 / (lo - c) - 1 / (hi - c))).real
        )
    return conv(rho_p * rho_w) * 30 * H * gap**2 / pi * 64 * total / B**6


def field(receiver, high=False):
    # Translation of the paper at fixed lamp and receiving world location.
    # A moving material point requires the spatial derivative as well.
    translation = []
    angular = 0
    for axis in (0, 1):
        shift = 0
        for i, n in enumerate((-1, 1)):
            shift -= edge(
                receiver, axis, shadow[axis][i], shadow[1 - axis], (n * magnification, 0), high
            )
            for domain, orientation in ((W, 1), (shadow, -1)):
                angular -= edge(
                    receiver,
                    axis,
                    domain[axis][i],
                    domain[1 - axis],
                    (0, orientation * n * (-1 if axis == 0 else 1)),
                    high,
                )
        translation.append(shift)
    return (*translation, angular)


def angular_area_reference(receiver):
    # Independent positive-area primal and receiver-gradient integrals over the
    # four true illuminated rectangles. SciPy is used only in this reference.
    from scipy.integrate import dblquad

    px, py = map(float, receiver)
    lx, ly = map(float, lamp)
    gap, H = float(h), float(height)
    scale = float(rho_p * rho_w) * 30 * H * gap * gap / math.pi

    def integrand(ww_y, ww_x):
        dx, dy = px - ww_x, py - ww_y
        den = gap**2 + dx * dx + dy * dy
        primal = scale / ((H * H + (ww_x - lx) ** 2 + (ww_y - ly) ** 2) ** 1.5 * den**2)
        return primal * (-4 * ((ly - py) * dx + (px - lx) * dy) / den)

    def area(a, b, c, d):
        return dblquad(
            integrand, float(a), float(b), float(c), float(d), epsabs=3e-12, epsrel=3e-11
        )[0]

    (l, r), (b, t) = W
    (u, v), (j, k) = shadow
    return sum((area(l, u, b, t), area(v, r, b, t), area(u, v, b, j), area(u, v, k, t)))


def check():
    fixtures = [(Fr(1, 4), Fr(97, 50)), (Fr(1), Fr(1)), (Fr(-3, 5), Fr(11, 5))]
    with mp.workdps(48):
        for p in fixtures:
            values = field(p, True)
            ref = angular_area_reference(p)
            assert abs(float(values[2]) - ref) < 3e-11
            baseline = field(p)
            print(
                "receiver",
                p,
                "paper shift and angular derivative",
                *[mp.nstr(v, 16) for v in values],
                "area check",
                ref,
                "binary64 error",
                max(abs(float(v) - b) for v, b in zip(values, baseline)),
                flush=True,
            )
            # Check the two shadow translation derivatives independently by
            # direct line integration at the physical endpoint speeds.
            for ax in (0, 1):
                a, b = (scalar(q, True) for q in shadow[1 - ax])

                def lamp_line(e, t, axis=ax, point=p):
                    w = (e, t) if axis == 0 else (t, e)
                    L = (
                        sum((p0 - scalar(q, True)) ** 2 for p0, q in zip(w, lamp))
                        + scalar(height, True) ** 2
                    )
                    D = (
                        sum((p0 - scalar(q, True)) ** 2 for p0, q in zip(w, point))
                        + scalar(h, True) ** 2
                    )
                    return (
                        scalar(rho_p * rho_w * h * h, True)
                        * 30
                        * scalar(height, True)
                        / (mp.pi * L ** mp.mpf("1.5") * D**2)
                    )

                edges = [scalar(q, True) for q in shadow[ax]]
                ref = scalar(magnification, True) * mp.quad(
                    lambda t, edges=edges, line=lamp_line: line(edges[0], t) - line(edges[1], t),
                    [a, scalar(p[1 - ax], True), b],
                )
                assert abs(ref - values[ax]) < mp.mpf("1e-38")
    times = []
    for _ in range(31):
        start = perf_counter_ns()
        field(fixtures[0])
        times.append((perf_counter_ns() - start) / 1e6)
    print("12 endpoint edge evaluations, three outputs, median ms", median(times))


if __name__ == "__main__":
    check()
