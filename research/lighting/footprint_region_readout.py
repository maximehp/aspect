"""Direct rectangular readout of the analytic tent footprint using 36 paired endpoints."""

from fractions import Fraction
from time import perf_counter_ns

import numpy as np
from scipy.special import spence

from .patterned_artwork import center, h, radii
from .shuttered_artwork import W


def jumps(center, radius, interval):
    # A tent's cumulative is a second difference of positive-part quadratics.
    return [
        (knot - bound, sign * coef / (2 * radius))
        for bound, sign in zip(interval, (-1, 1))
        for knot, coef in zip((center - radius, center, center + radius), (1, -2, 1))
    ]


def read(bounds, gap=h):
    # Integers and rationals determine the exact nodes before arithmetic conversion.
    nodes = [
        jumps(Fraction(c), Fraction(a), tuple(map(Fraction, bb)))
        for c, a, bb in zip(center, radii, bounds)
    ]
    (u, du), (v, dv) = [np.array(table, dtype=np.float64).T for table in nodes]
    u, du = u[:, None], du[:, None]
    gap = float(gap)
    ru, rv = np.hypot(gap, u), np.hypot(gap, v)
    # h*exp(-asinh(u/h)) and exp(asinh(v/h)) avoid subtracting nearby roots.
    q = np.exp(-np.arcsinh(u / gap))
    logz = np.arcsinh(v / gap)
    z = np.exp(logz)

    def ti(value):
        # spence(1-z) is Li_2(z); the imaginary axis avoids its branch cut.
        return spence(1 - 1j * value).imag

    j00 = np.pi / 2 * logz - ti(q * z) + ti(q / z)

    def edges(a, b):
        return (np.arctan2(b, a) / a, np.log1p((b / a) ** 2) / 2, b - a * np.arctan2(b, a))

    ev, eu = edges(ru, v), edges(rv, u)
    ev0, eu0 = edges(gap, v), edges(gap, u)
    factor = gap**2 / (2 * np.pi)
    # J_01 and J_02 follow from the planar divergence identity. Every
    # squared-denominator moment below is one integration by parts from J.
    j01 = u * ev[1] + v**2 * eu[0] + gap**2 * (eu[0] - eu0[0])
    j02 = (u * ev[2] + v**3 * eu[0] + gap**2 * (v * eu[0] - j00)) / 2
    kernels = [
        [
            (u * ev[0] + v * eu[0]) / (2 * np.pi),
            -factor * (eu[0] - eu0[0]),
            factor * (j00 - v * eu[0]),
        ],
        [-factor * (ev[j] - ev0[j]) for j in range(3)],
        [factor * (lower - u * ev[j]) for j, lower in enumerate((j00, j01, j02))],
    ]
    cx = (u * u, -2 * u, 1)
    cy = (v * v, -2 * v, 1)
    primitive = sum(cx[i] * cy[j] * kernels[i][j] for i in range(3) for j in range(3))
    return float(np.sum(du * dv * primitive))


if __name__ == "__main__":
    cases = [
        (W, 0.8425402852236231402127),
        (
            ((Fraction(-61, 100), Fraction(-53, 100)), (Fraction(204, 100), Fraction(212, 100))),
            0.0003065306790768114678815,
        ),
    ]
    for bounds, reference in cases:
        t = perf_counter_ns()
        result = read(bounds)
        first = (perf_counter_ns() - t) / 1e6
        readings = []
        for _ in range(101):
            t = perf_counter_ns()
            read(bounds)
            readings.append((perf_counter_ns() - t) / 1e6)
        assert abs(result - reference) < 1e-13
        print(
            "Integral",
            result,
            "absolute rounding difference",
            abs(result - reference),
            "first / median ms",
            first,
            float(np.median(readings)),
        )
