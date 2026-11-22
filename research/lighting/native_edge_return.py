"""Direct edge derivative of the native wall--paper--wall uniform-drive return.

The weight-two iterated logarithm below is evaluated by ordinary dilogarithms.
All loops are bounded by the number and multiplicity of optical corner poles.
"""

from itertools import pairwise
from math import comb

import mpmath as mp

from .shuttered_artwork import P, W, h, rho_p, rho_w


def pole_moment(c, degree, a, b):
    if degree == 1:
        return mp.log(b - c) - mp.log(a - c)
    return ((b - c) ** (1 - degree) - (a - c) ** (1 - degree)) / (1 - degree)


def two_logs(c, r, a, b):
    """Integral of the normalized log(t-r) against dt/(t-c), with real endpoints."""
    if c == r:
        return pole_moment(c, 1, a, b) ** 2 / 2
    d = r - c
    cut = None
    if d.imag:
        zcut = -c.imag / d.imag
        if zcut > 1:
            cut = c.real + zcut * d.real
    breaks = [a, cut, b] if cut is not None and a < cut < b else [a, b]
    total = 0
    for lo, hi in pairwise(breaks):
        side = mp.sign((((lo + hi) / 2 - c) / d).imag)

        def endpoint(t, side=side):
            if cut is not None and t == cut:
                z = -c.imag / d.imag
                l = mp.log(z - 1) - side * mp.j * mp.pi
                li = (
                    mp.pi**2 / 6
                    - mp.log(z) * mp.log(z - 1)
                    - mp.polylog(2, 1 - z)
                    + side * mp.j * mp.pi * mp.log(z)
                )
                return l, li
            z = (t - c) / d
            return mp.log(1 - z), mp.polylog(2, z)

        log_start, li_start = endpoint(lo)
        _, li_end = endpoint(hi)
        increment = pole_moment(c, 1, lo, hi)
        total += li_start - li_end + (mp.log(lo - r) - mp.log(a - r) - log_start) * increment
    return total


def log_pole(c, j, roots, log_a, log_b, a, b):
    if j == 1:
        return log_a * pole_moment(c, 1, a, b) + sum(two_logs(c, r, a, b) for r in roots)
    edge = ((b - c) ** (1 - j) * log_b - (a - c) ** (1 - j) * log_a) / (1 - j)
    for r in roots:
        if c == r:
            value = pole_moment(c, j, a, b)
        else:
            value = pole_moment(r, 1, a, b)
            for n in range(1, j):
                value = (pole_moment(c, n, a, b) - value) / (c - r)
        edge -= value / (1 - j)
    return edge


def rational_log(numerator, poles, roots, logarithm, a, b):
    """Proper rational weight times a specified continuous logarithm."""
    total = 0
    la, lb = logarithm(a), logarithm(b)
    for c, m in poles.items():
        # Finite derivatives at the pole give its partial-fraction coefficients.
        jet = [
            sum(coef * comb(i, k) * c ** (i - k) for i, coef in enumerate(numerator) if i >= k)
            for k in range(m)
        ]
        for d, n in poles.items():
            if d == c:
                continue
            coeffs = [(-1) ** k * comb(n + k - 1, k) / (c - d) ** (n + k) for k in range(m)]
            jet = [sum(jet[k - l] * coeffs[l] for l in range(k + 1)) for k in range(m)]
        total += sum(co * log_pole(c, m - k, roots, la, lb, a, b) for k, co in enumerate(jet) if co)
    return mp.im(total)


def number(q):
    n, d = q.as_numer_denom() if hasattr(q, "as_numer_denom") else (q, 1)
    return mp.mpf(n) / mp.mpf(d)


def wall_return_edge(receiver, edge=P[0][1]):
    """Outward right-edge displacement, full paper height, receiving wall coordinates."""
    xx, yy = map(number, receiver)
    edge, gap = number(edge), number(h)
    lo, hi = map(number, P[1])
    height = mp.hypot(gap, xx - edge)
    poles = (mp.mpc(yy, height), mp.mpc(yy, -height))
    total = 0
    for i, sx in enumerate(W[0]):
        dx = number(sx) - edge
        rx = mp.hypot(dx, gap)
        for j, sy in enumerate(W[1]):
            by = number(sy)
            # First arctangent of the uniform wall footprint at (edge,t).
            if not dx:
                continue
            r = mp.mpc(by, -rx)
            first = (
                dx
                / rx
                * rational_log(
                    [1],
                    dict.fromkeys(poles, 2),
                    [r],
                    lambda t, rx=rx, by=by: mp.log(mp.mpc(rx, by - t)),
                    lo,
                    hi,
                )
            )

            # The second arctangent has one quadratic root. One hyperbolic
            # substitution turns it and the final kernel into rational data.
            def transformed(t, by=by):
                return mp.exp(mp.asinh((t - by) / gap))

            low, high = transformed(lo), transformed(hi)
            transformed_poles = {}
            coincident = yy == by and abs(xx - edge) == abs(dx)
            shared_roots = []
            for c in poles:
                d = (c - by) / gap
                root = mp.j * abs(dx) / gap if coincident else mp.sqrt(1 + d * d)
                for point in (d + root, d - root):
                    transformed_poles[point] = transformed_poles.get(point, 0) + 2
                if coincident:
                    shared_roots.append(d - mp.j * dx / gap)
            slope = dx / gap
            # r^2+1+2i*slope*r factors into two nonreal linear terms.
            z = mp.j * (mp.hypot(1, slope) - slope)
            roots = shared_roots if coincident else [z, 1 / z]
            second = rational_log(
                [0, 0, 8 / gap**3, 0, -8 / gap**3],
                transformed_poles,
                roots,
                lambda r, slope=slope: mp.log(mp.mpc(1 + r * r, 2 * slope * r)),
                low,
                high,
            )
            total += (-1) ** (i + j) * (first + second)
    return number(rho_p * rho_w) * gap**2 * total / (2 * mp.pi**2)


if __name__ == "__main__":
    from time import perf_counter

    with mp.workdps(35):
        for point in [(0, 1), (P[0][1], W[1][0]), (P[0][1], P[1][1])]:
            before = perf_counter()
            value = wall_return_edge(point)
            print(
                "Native right-edge first-return derivative at",
                point,
                mp.nstr(value, 20),
                "seconds",
                round(perf_counter() - before, 3),
                flush=True,
            )
