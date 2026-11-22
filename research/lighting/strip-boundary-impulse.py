"""Verify the R20 endpoint, with the wall analytically eliminated at the studio gap.

uv run --with scipy --with numpy research/lighting/strip-boundary-impulse.py
Only the independent physical reference uses a spatial quadrature or a solve.
"""

from itertools import combinations

import numpy as np
from scipy.linalg import solve
from scipy.special import kv, roots_legendre

GAIN = 0.7544
WIDTH = 43.0
PROBES = np.array([0.0, 0.504, 21.5, WIDTH])


def optical_rates(mu, step=0.04):
    def ray(low, high, angle):
        return np.exp(
            step * np.arange(np.floor(low / step), np.ceil(high / step) + 1)
            + 1j * angle
        )

    def multiplier(k):
        radius = np.sqrt(mu**2 + k**2)
        value = np.zeros_like(radius)
        active = radius.real < 700
        value[active] = radius[active] * kv(1, radius[active])
        return value**2

    outer = ray(-32, 4.4, 0.19)
    inner = ray(-36, 19, 0.40)
    m0 = (mu * kv(1, mu)) ** 2 if mu else 1.0
    log0 = np.log1p(-GAIN * m0)

    def factor(s):
        log_factor = log0 / (2 * (1 + s))
        for direction, sign in [(inner, 1), (-inner.conj(), -1)]:
            difference = np.log1p(-GAIN * multiplier(direction)) - log0 / (
                1 + direction**2
            )
            measure = sign * step * direction * difference / (2 * np.pi)
            log_factor += np.array([np.sum(measure / (v - 1j * direction)) for v in s])
        return np.exp(log_factor)

    def conjugate_pair(v):
        return np.r_[v, v.conj()]

    rates = conjugate_pair(-1j * outer)
    m = multiplier(outer)
    wp, wm = factor(1j * outer), factor(-1j * outer)
    weight = step * outer / (2 * np.pi)
    beta = conjugate_pair(weight * GAIN * m / wp)
    eta = conjugate_pair(weight * GAIN * (m * wm / wp - m0 / (1 - 1j * outer) ** 2))
    bulk = conjugate_pair(weight * GAIN * m / (1 - GAIN * m))
    return rates, beta, eta * np.exp(-WIDTH * rates), bulk


def strip_impulse(mu, degree=4):
    a, beta, eta, bulk = optical_rates(mu)
    cauchy = 1 / (a[:, None] + a)
    root = np.sqrt(eta)
    exchange = root[:, None] * cauchy * root
    # The displacement rule computes traces without dense matrix powers.
    vectors = [root]
    for _ in range(degree - 1):
        vectors.append(exchange @ vectors[-1])
    traces, coefficients = [0.0], [1.0]
    for n in range(1, degree + 1):
        if n % 2:
            trace = sum(
                (-1) ** l * np.sum(vectors[l] * vectors[n - 1 - l] / (2 * a))
                for l in range(n)
            )
        else:
            trace = sum(
                (-1) ** l
                * (root * vectors[l])
                @ (cauchy**2 @ (root * vectors[n - 2 - l]))
                for l in range(n - 1)
            )
        traces.append(trace)
        coefficients.append(
            sum(
                (-1) ** (j - 1) * traces[j] * coefficients[n - j]
                for j in range(1, n + 1)
            )
            / n
        )
    left = np.exp(-a[:, None] * PROBES)
    right = np.exp(-a[:, None] * (WIDTH - PROBES))
    response = bulk @ left
    for sign in (-1, 1):
        receiver = beta[:, None] * (left + sign * right)
        endpoint = receiver[:, 0]
        raw = cauchy @ endpoint
        rhs = root * raw
        current = rhs.copy()
        numerator = rhs.copy()
        for j in range(1, degree):
            current = coefficients[j] * rhs - exchange @ current
            numerator += sign**j * current
        denominator = sum(sign**j * value for j, value in enumerate(coefficients))
        response -= 0.5 * (
            receiver.T @ raw
            - sign * (cauchy @ receiver).T @ (root * numerator) / denominator
        )
    return response.real


def physical_reference(mu):
    node, weight = roots_legendre(350)
    x, wx = (node + 1) * WIDTH / 2, weight * WIDTH / 2
    theta, wt = roots_legendre(160)
    a = np.sin((theta + 1) * np.pi / 2) ** 2 / 4
    wt *= np.pi / 2

    def two_leg(p, y):
        squared = np.subtract.outer(np.atleast_1d(p), np.atleast_1d(y)) ** 2
        out = np.zeros_like(squared, dtype=float)
        for t, w in zip(a, wt):
            s = mu * np.sqrt(1 / t + squared)
            out += (
                w * t / 4 * np.exp(-s) * (3 + 3 * s + s * s) / (1 + t * squared) ** 2.5
            )
        return GAIN * out

    values = solve(np.eye(len(x)) - two_leg(x, x) * wx, two_leg(x, 0))
    return (two_leg(PROBES, 0) + two_leg(PROBES, x) @ (wx[:, None] * values)).ravel()


def check_bordered_product():
    rates = np.array([0.3 + 0.2j, 0.3 - 0.2j, 1.2 + 0.6j, 1.2 - 0.6j])
    measure = np.array([0.1 + 0.02j, 0.1 - 0.02j, -0.07 + 0.04j, -0.07 - 0.04j])
    a, c = 0.8 + 0.32j, 0.55 - 0.19j
    root = np.sqrt(measure)
    matrix = root[:, None] * root / (rates[:, None] + rates)
    for sign in (-1, 1):
        denominator, numerator = 0j, 0j
        for degree in range(len(rates) + 1):
            for subset in combinations(range(len(rates)), degree):
                z = rates[list(subset)]
                term = np.prod(sign * measure[list(subset)] / (2 * z))
                for u, v in combinations(z, 2):
                    term *= ((u - v) / (u + v)) ** 2
                denominator += term
                numerator += term * np.prod((a - z) * (c - z) / ((a + z) * (c + z)))
        explicit = numerator / ((a + c) * denominator)
        # Independent finite matrix identity only for this synthetic check.
        reference = 1 / (a + c) - sign * (root / (a + rates)) @ solve(
            np.eye(len(rates)) + sign * matrix, root / (c + rates)
        )
        assert abs(explicit - reference) < 2e-14


if __name__ == "__main__":
    check_bordered_product()
    for tangential_frequency in (0.0, 0.45):
        value = strip_impulse(tangential_frequency)
        oracle = physical_reference(tangential_frequency)
        error = np.max(abs(value - oracle))
        print(tangential_frequency, value, "maximum absolute error", error)
        assert error < 2e-12
