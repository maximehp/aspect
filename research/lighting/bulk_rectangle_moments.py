"""Whole rectangular exchange of two independently bilinear surface fields."""

from functools import cache
from itertools import product
from math import comb, factorial

import numpy as np
import sympy as sp
from scipy.special import spence

from .gap_moments import GapMoments

BASIS = ((0, 0), (1, 0), (0, 1), (1, 1))


@cache
def difference_primitives():
    """Nine repeated antiderivatives, lowered to the established exact gap moments."""
    u, v = sp.symbols("u v", real=True)
    h = sp.Symbol("h", positive=True)
    moments = GapMoments(h)
    values = []
    for m, n in product(range(1, 4), repeat=2):
        values.append(
            sum(
                (-1) ** (i + j)
                * comb(m, i)
                * comb(n, j)
                * u ** (m - i)
                * v ** (n - j)
                * moments.kernel(i, j, u, v)
                for i in range(m + 1)
                for j in range(n + 1)
            )
            / (factorial(m) * factorial(n))
        )
    return sp.lambdify(
        (u, v, h),
        values,
        modules=[{"Ti2": lambda z: spence(1 - 1j * z).imag}, "numpy"],
        cse=True,
    )


def axis_endpoints(old, new, left, right):
    """Endpoint coefficients for the two physical affine surface factors."""
    pairs = list(product(enumerate(left), enumerate(right)))
    delta = np.array([float(x - y) for (_, x), (_, y) in pairs])
    rows = np.empty((2, 2, 3, 4))
    for i, j in product(range(2), repeat=2):
        for k, ((ix, x), (iy, y)) in enumerate(pairs):
            f, df = (
                ((2 * x - sum(old)) / (old[1] - old[0]), 2 / (old[1] - old[0]))
                if i
                else (1, 0)
            )
            g, dg = (
                ((2 * y - sum(new)) / (new[1] - new[0]), 2 / (new[1] - new[0]))
                if j
                else (1, 0)
            )
            rows[i, j, :, k] = (-1) ** (ix + iy) * np.array(
                [-f * g, df * g - f * dg, df * dg], dtype=float
            )
    return delta, rows


def gram(old, new, left, right, h):
    """Return the 4 x 4 area Gram on left x right in the original face coordinates."""
    x, rx = axis_endpoints(old[0], new[0], left[0], right[0])
    y, ry = axis_endpoints(old[1], new[1], left[1], right[1])
    values = np.array(
        difference_primitives()(x[:, None], y[None, :], float(h))
    ).reshape(3, 3, 4, 4)
    parts = np.einsum("abmi,cdnj,mnij->acbd", rx, ry, values, optimize=True)
    return np.array([[parts[i, j, k, l] for k, l in BASIS] for i, j in BASIS])


def bulk_gram(old, new, hole, h):
    return (
        gram(old, new, old, new, h)
        - gram(old, new, hole, new, h)
        - gram(old, new, old, hole, h)
        + gram(old, new, hole, hole, h)
    )
