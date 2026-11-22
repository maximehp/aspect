"""Thirty-six exact geometric endpoints for an entire rectangular tent and a rectangle."""

from math import prod

import numpy as np
from scipy.special import spence


def coupling(center, radii, box, gap):
    """The tent's whole support is present. Coordinates are physical chart positions."""
    h = float(gap)
    if h <= 0 or min(radii) <= 0:
        raise ValueError("Gap and tent radii must be positive")
    if any(a >= b for a, b in box):
        raise ValueError("Expected two positive rectangle spans")
    endpoints = []
    weights = []
    for c, k, (a, b) in zip(center, radii, box):
        endpoints.append(
            np.array([float(z - w) for w in (b, a) for z in (c - k, c, c + k)])
        )
        weights.append(np.array([1, -2, 1, -1, 2, -1]) / float(k))
    u, v = endpoints[0][:, None], endpoints[1][None, :]
    G = corner33(u, v, h, np, np.arctan, np.arcsinh, lambda x: spence(1 - 1j * x).imag)
    return float(weights[0] @ G @ weights[1])


def corner33(u, v, h, ops, atan, asinh, ti2):
    A, B = ops.hypot(h, u), ops.hypot(h, v)
    av, au = atan(v / A), atan(u / B)
    ev0, eu0 = av / A, au / B
    ev1 = ops.log1p((v / A) ** 2) / 2
    ev2, eu2 = v - A * av, u - B * au
    z = ops.exp(asinh(v / h))
    q = ops.exp(-asinh(u / h))

    S = ti2(z) - ti2(z * q) - ti2(1 / z) + ti2(q / z)
    M00 = (u * ev0 + v * eu0) / (2 * ops.pi)
    c = h * h / (2 * ops.pi)
    M10 = c * (atan(v / h) / h - ev0)
    M01 = c * (atan(u / h) / h - eu0)
    M11 = c * (ops.log1p((v / h) ** 2) / 2 - ev1)
    M20, M02 = c * (S - u * ev0), c * (S - v * eu0)
    M12 = c * (v - h * atan(v / h) - ev2)
    M21 = c * (u - h * atan(u / h) - eu2)
    M22 = c * (u * v - h * h * S - u * ev2 - v * eu2) / 2
    # Expansion of (u-x)^2 (v-y)^2 with no spatial sampling.
    G = (
        u * u * (v * v * M00 - 2 * v * M01 + M02)
        - 2 * u * (v * v * M10 - 2 * v * M11 + M12)
        + v * v * M20
        - 2 * v * M21
        + M22
    ) / 4
    return G


def precise_coupling(center, radii, box, gap):
    import mpmath as mp

    from .disk_return_moments import val

    nodes = [
        [
            (val(z - b), v * s / val(r))
            for b, s in ((a, -1), (e, 1))
            for z, v in ((c - r, 1), (c, -2), (c + r, 1))
        ]
        for c, r, (a, e) in zip(center, radii, box)
    ]
    from functools import cache

    @cache
    def ti2(x):
        return mp.polylog(2, 1j * x).imag

    return mp.fsum(
        p * q * corner33(u, v, val(gap), mp, mp.atan, mp.asinh, ti2)
        for u, p in nodes[0]
        for v, q in nodes[1]
    )


def tent_field(center, radii, gap, p):
    """Nine mixed second-antiderivative endpoints, evaluated at current precision."""
    import mpmath as mp

    from .disk_return_moments import val

    h = val(gap)

    def corner(u, v):
        a, b = mp.hypot(h, u), mp.hypot(h, v)
        return (
            v * a * mp.atan(v / a)
            + u * b * mp.atan(u / b)
            - h**2 * mp.log(h**2 + u**2 + v**2) / 2
        ) / (2 * mp.pi)

    nodes = [
        [(val(c + k * r) - val(x), s / val(r)) for k, s in ((-1, 1), (0, -2), (1, 1))]
        for c, r, x in zip(center, radii, p)
    ]
    return mp.fsum(s * t * corner(x, y) for x, s in nodes[0] for y, t in nodes[1])


def verify():
    from fractions import Fraction as F
    from statistics import median
    from time import perf_counter_ns

    import sympy as sp
    from scipy.integrate import dblquad

    from .native_wall_quadratic import Pair, rectangle_field
    from .studio_lamp_certificate import scene
    from .window_weighted_exchange import weighted_exchange

    g = Pair.compile(scene())
    center = (F(-1, 5), F(11, 5))
    radii = (F(3, 10), F(1, 4))
    clip = tuple((v - k, v + k) for v, k in zip(center, radii))
    for box in (
        g.W,
        ((F(7, 10), F(33, 10)), (F(31, 20), F(57, 20))),
        ((F(-2, 5), F(-1, 10)), (F(21, 10), F(5, 2))),
    ):
        exact = float(
            weighted_exchange(
                tuple(map(sp.Rational, center)),
                tuple(map(sp.Rational, radii)),
                tuple(tuple(map(sp.Rational, b)) for b in clip),
                tuple(tuple(map(sp.Rational, b)) for b in box),
                sp.Rational(g.gap),
            ).evalf(25)
        )
        known = rectangle_field(box, g.gap)

        def density(y, x, known=known):
            return known(x, y) * prod(
                max(0.0, 1 - abs(v - float(c)) / float(r))
                for v, c, r in zip((x, y), center, radii)
            )

        ref = sum(
            dblquad(density, *x, *y, epsabs=2e-13)[0]
            for x in (
                (float(clip[0][0]), float(center[0])),
                (float(center[0]), float(clip[0][1])),
            )
            for y in (
                (float(clip[1][0]), float(center[1])),
                (float(center[1]), float(clip[1][1])),
            )
        )
        value = coupling(center, radii, box, g.gap)
        print(
            "36 corners, symbolic independent recurrence, physical-area check",
            value,
            exact,
            ref,
            flush=True,
        )
        assert abs(value - exact) < 5e-13 and abs(exact - ref) < 2e-12
    times = []
    for _ in range(301):
        start = perf_counter_ns()
        coupling(center, radii, g.W, g.gap)
        times.append(perf_counter_ns() - start)
    print("complete 36-endpoint evaluation us", median(times) / 1000)


if __name__ == "__main__":
    verify()
