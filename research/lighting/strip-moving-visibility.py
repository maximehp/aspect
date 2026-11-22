"""Infinite-strip moving visibility test with a hard edge, using known optical columns.

The candidate integrates exponentials by endpoint moments and never solves for
spatial light samples. The physical oracle solves the original clipped legs.
"""

import itertools

import numpy as np
from scipy.interpolate import BarycentricInterpolator
from scipy.linalg import solve
from scipy.special import kv, roots_legendre

PAPER = (0.0, 1.2)
WALL = (-0.35, 0.9)
RP, RW = 0.65, 0.72
Q = RP * RW
LIGHT = (np.array([0.0, 2.0, -2.0]), np.array([1.0, 0.09, 0.09]))
POINTS = np.array([0.09, 0.57, 1.14])
WALL_POINTS = np.array([-0.22, 0.33, 0.84])


def gauss(a, b, n):
    v, w = roots_legendre(n)
    return (a + b + (b - a) * v) / 2, (b - a) * w / 2


def phases(freq, lo, hi):
    return (
        (hi - lo)
        * np.exp(0.5j * (hi + lo) * freq)
        * np.sinc((hi - lo) * freq / (2 * np.pi))
    )


def chambers(target, source, c):
    cuts = sorted(
        {
            target[0],
            target[1],
            *(c - y for y in source if target[0] < c - y < target[1]),
        }
    )
    return list(itertools.pairwise(cuts))


def scalar_optics():
    spectrum = []
    for a, b in itertools.pairwise([0.0, 0.4, 1.7, 4.0, 9.0, 18.0, 36.0]):
        k, w = gauss(a, b, 9)
        v = w * k * kv(1, k) / (2 * np.pi)
        spectrum.extend(zip(k, v))
        spectrum.extend(zip(-k, v))
    return np.array(spectrum).T


def optical_columns(c, bandwidth, k, optical_weight):
    lo, hi = WALL
    beta = 2 * np.pi * np.arange(-bandwidth, bandwidth + 1) / (hi - lo)
    blocks = []
    for a, b in chambers(PAPER, WALL, c):
        limit = c - (a + b) / 2
        row = []
        for freq in beta:
            if limit <= lo:
                row.append((np.zeros(1), np.zeros(1, dtype=complex)))
                continue
            difference = freq - k
            base = optical_weight / np.sqrt(hi - lo)
            if limit >= hi:
                row.append((k, base * phases(difference, lo, hi)))
            else:
                # The true bound c-x makes the second output frequency 2k-freq.
                base = base / (1j * difference)
                row.append(
                    (
                        np.r_[k, 2 * k - freq],
                        np.r_[
                            -base * np.exp(1j * difference * lo),
                            base * np.exp(1j * difference * c),
                        ],
                    )
                )
        blocks.append((a, b, row))
    return blocks


def exact_trace(c):
    # Change to v=x-y. The length in x has affine endpoints and
    # K_0(v)^2 = 1/[4(1+v^2)^3]. Split at every possible endpoint crossing.
    lines = [
        (0.0, PAPER[0]),
        (0.0, PAPER[1]),
        (1.0, WALL[0]),
        (1.0, WALL[1]),
        (0.5, c / 2),
    ]
    v0, v1 = PAPER[0] - WALL[1], PAPER[1] - WALL[0]
    breaks = {v0, v1}
    for (a, b), (s, t) in itertools.combinations(lines, 2):
        if a != s:
            v = (t - b) / (a - s)
            if v0 < v < v1:
                breaks.add(v)
    total = 0.0

    def base(v):
        return v / (4 * (1 + v * v) ** 2) + 3 / 8 * (v / (1 + v * v) + np.arctan(v))

    for l, r in itertools.pairwise(sorted(breaks)):
        m = (l + r) / 2
        low = max((lines[0], lines[2]), key=lambda p: p[0] * m + p[1])
        high = min((lines[1], lines[3], lines[4]), key=lambda p: p[0] * m + p[1])
        slope, intercept = np.subtract(high, low)
        if slope * m + intercept > 0:
            total += (
                slope * ((1 + l * l) ** -2 - (1 + r * r) ** -2) / 4
                + intercept * (base(r) - base(l))
            ) / 4
    return Q * total


def candidate(c, bandwidth=16):
    k, weight = scalar_optics()
    blocks = optical_columns(c, bandwidth, k, weight)
    n = 2 * bandwidth + 1
    gram = np.zeros((n, n), complex)
    drive = np.zeros(n, complex)
    for lo, hi, columns in blocks:
        for i, (fi, wi) in enumerate(columns):
            drive[i] += (
                wi.conj() @ phases(LIGHT[0][None, :] - fi[:, None], lo, hi) @ LIGHT[1]
            )
            for j in range(i, n):
                fj, wj = columns[j]
                gram[i, j] += wi.conj() @ phases(fj[None, :] - fi[:, None], lo, hi) @ wj
    gram = np.triu(gram) + np.triu(gram, 1).conj().T
    kernel = Q * gram
    traces, ds = [0.0], [1.0]
    power = kernel.copy()
    rhs = Q * drive
    term, total = rhs.copy(), rhs.copy()
    for j in range(1, 6):
        traces.append(np.trace(power))
        ds.append(
            sum((-1) ** (l - 1) * traces[l] * ds[j - l] for l in range(1, j + 1)) / j
        )
        term = ds[j] * rhs - kernel @ term
        total += (-1) ** j * term
        power = power @ kernel
    column_weights = total / sum((-1) ** j * d for j, d in enumerate(ds))
    paper = np.zeros(len(POINTS))
    wall = np.zeros(len(WALL_POINTS))
    area = 0.0
    for lo, hi, cols in blocks:
        f = np.r_[LIGHT[0], np.concatenate([v[0] for v in cols])]
        w = np.r_[
            LIGHT[1],
            np.concatenate([z * v[1] for z, v in zip(column_weights, cols)]),
        ]
        mask = (POINTS >= lo) & (POINTS < hi)
        paper[mask] = (np.exp(1j * POINTS[mask, None] * f) @ w).real
        area += (w @ phases(f, lo, hi)).real
        for i, y in enumerate(WALL_POINTS):
            upper = min(hi, c - y)
            if upper > lo:
                wall[i] += RW * np.real(
                    (weight * np.exp(1j * k * y))
                    @ phases(f - k[:, None], lo, upper)
                    @ w
                )
    return np.r_[paper, wall, area], exact_trace(c) - np.trace(kernel).real


def reference(c):
    def elements(rect, other):
        nodes = []
        pieces = []
        for lo, hi in chambers(rect, other, c):
            x, _ = gauss(lo, hi, 28)
            pieces.append(
                (lo, hi, BarycentricInterpolator(x, np.eye(len(x))), len(nodes))
            )
            nodes.extend(x)
        return np.array(nodes), pieces

    x, pr = elements(PAPER, WALL)
    y, wa = elements(WALL, PAPER)

    def leg(points, pieces, n):
        output = np.zeros((len(points), n))
        for i, z in enumerate(points):
            for lo, hi, card, offset in pieces:
                up = min(hi, c - z)
                if up > lo:
                    v, w = gauss(lo, up, 36)
                    output[i, offset : offset + 28] = (
                        w / (2 * (1 + (v - z) ** 2) ** 1.5)
                    ) @ card(v)
        return output

    forward, back = leg(x, wa, len(y)), leg(y, pr, len(x))
    supply = lambda x: 1 + 0.18 * np.cos(2 * x)
    p = solve(np.eye(len(x)) - Q * forward @ back, supply(x))
    w = RW * back @ p
    integral = 0.0
    for lo, hi, card, offset in pr:
        v, weights = gauss(lo, hi, 32)
        integral += weights @ card(v) @ p[offset : offset + 28]
    return np.r_[
        supply(POINTS) + RP * leg(POINTS, wa, len(y)) @ w,
        RW * leg(WALL_POINTS, pr, len(x)) @ p,
        integral,
    ]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bandwidth", type=int, default=16)
    args = parser.parse_args()
    for c in (1.05, 0.75):
        candidate_value, lost = candidate(c, args.bandwidth)
        oracle = reference(c)
        print(
            "cut",
            c,
            "paper,wall,area",
            candidate_value,
            "physical",
            oracle,
            "maximum absolute difference",
            np.max(abs(candidate_value - oracle)),
            "known trace loss",
            lost,
        )
