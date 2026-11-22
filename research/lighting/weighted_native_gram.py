"""Exact quadratic material moments of one and two ordinary gap kernels on a polygon."""

from fractions import Fraction as Fr
from math import prod

import numpy as np
from flint import acb, arb, ctx

from .frozen_radial_endpoints import real
from .planar_gap_exchange import cross, difference, sides
from .projected_polygon_exchange import slope_moments
from .tilted_polygon_exchange import dot
from .two_pole_height_derivatives import height_jet


def chart(poly):
    return tuple((Fr(min(axis)) + Fr(max(axis))) / 2 for axis in zip(*poly)), tuple(
        (Fr(max(axis)) - Fr(min(axis))) / 2 for axis in zip(*poly)
    )


def transform(moments, origin, axes, frame):
    """Express local moments in the physical material chart before rounding."""
    c, scale = frame
    rows = [(1, 0, 0)] + [
        (
            real(origin[k] - c[k]) / real(scale[k]),
            *(v[k] / real(scale[k]) for v in axes),
        )
        for k in range(2)
    ]
    g, x, y, xy, xx, yy = moments
    matrix = ((g, x, y), (x, xx, xy), (y, xy, yy))
    return np.array(
        [
            float(
                sum(
                    rows[i][s] * matrix[s][t] * rows[j][t]
                    for s in range(3)
                    for t in range(3)
                )
            )
            for i, j in ((0, 0), (0, 1), (0, 2), (1, 2), (1, 1), (2, 2))
        ]
    )


def area_polynomial(poly, frame):
    c, scales = frame
    coords = [tuple((x - o) / s for x, o, s in zip(p, c, scales)) for p in poly]
    total = [0] * 6
    for (x, y), (u, v) in sides(coords):
        a = (x * v - y * u) * scales[0] * scales[1] / 2
        for i, value in enumerate(
            (
                1,
                (x + u) / 3,
                (y + v) / 3,
                (2 * x * y + x * v + u * y + 2 * u * v) / 12,
                (x * x + x * u + u * u) / 6,
                (y * y + y * v + v * v) / 6,
            )
        ):
            total[i] += a * value
    return tuple(total)


def area_moments(poly, frame):
    return np.array(area_polynomial(poly, frame), dtype=float)


def one_pole(a, poly, h, frame):
    with ctx.workprec(max(ctx.prec, 240)):
        slope = [tuple((v - o) / h for v, o in zip(p, a)) for p in poly]
        m = slope_moments(slope)
        local = [
            m(i, j) / arb.pi()
            for i, j in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2))
        ]
        return transform(local, a, ((real(h), 0), (0, real(h))), frame)


def root(offset, edge, length2, h):
    d = cross(offset, edge)
    return acb(-real(dot(offset, edge)), real(h * h * length2 + d * d).sqrt()) / real(
        length2
    )


def edge_moments(roots, length2, powers, degree):
    """Definite rational integrals with numerators 1,t,... up to degree two."""
    poles = [(s, k) for r, k in zip(roots, powers) if k for s in (r, r.conjugate())]
    scale = real(length2) ** (-sum(powers))
    total = [arb(0) for _ in range(degree + 1)]
    for i in range(0, len(poles), 2):
        p, order = poles[i]
        rest = [(p - s, k) for j, (s, k) in enumerate(poles) if j != i]
        multiplier = scale / prod(d**k for d, k in rest)
        I = [((1 - p) / (-p)).log()]
        I.extend(
            ((-p) ** (1 - k) - (1 - p) ** (1 - k)) / (k - 1)
            for k in range(2, order + 1)
        )
        s1 = sum(k / d for d, k in rest) if order >= 2 else 0
        s2 = sum(k / d**2 for d, k in rest) if order >= 3 else 0
        for k in range(degree + 1):
            v = p**k
            first = k * p ** (k - 1) if k else 0
            second = 2 if k == 2 else 0
            result = v * I[order - 1]
            if order >= 2:
                result += (first - v * s1) * I[order - 2]
            if order >= 3:
                result += (
                    (second - 2 * first * s1 + v * (s1 * s1 + s2)) * I[order - 3] / 2
                )
            total[k] += 2 * (multiplier * result).real
    return total


def equal_centers(a, poly, h):
    H2 = real(h * h)
    volume3 = volume4 = x = y = xx = yy = xy = 0
    for start, end in sides(poly):
        off, edge = difference(start, a), difference(end, start)
        length2 = dot(edge, edge)
        r = root(off, edge, length2, h)
        (t1,) = edge_moments([r], length2, [1], 0)
        (t2,) = edge_moments([r], length2, [2], 0)
        t3, t31 = edge_moments([r], length2, [3], 1)
        flux = real(cross(off, edge))
        volume3 += flux * (t1 / H2**2 + t2 / H2) / 4
        volume4 += flux * (t1 / H2**3 + t2 / H2**2 + t3 / H2) / 6
        dx, dy = map(real, edge)
        X, Y = (real(u) * t3 + z * t31 for u, z in zip(off, (dx, dy)))
        x -= dy * t3 / 6
        y += dx * t3 / 6
        xx -= X * dy / 6
        yy += Y * dx / 6
        xy += X * dx / 6
    return (volume4, x, y, xy, xx + volume3 / 6, yy + volume3 / 6)


def two_poles(a, b, poly, h, frame):
    d = difference(b, a)
    d2 = dot(d, d)
    ratio = Fr(h * h, d2) if d2 else 1
    guard = max(0, ratio.numerator.bit_length() - ratio.denominator.bit_length())
    with ctx.workprec(max(ctx.prec, 240 + 4 * guard)):
        if not d2:
            m = equal_centers(a, poly, h)
            axes = ((1, 0), (0, 1))
        else:
            D, H2 = real(d2).sqrt(), real(h * h)
            e = tuple(real(z) / D for z in d)
            axes = e, (-e[1], e[0])
            J = height_jet(a, b, poly, h, d2)
            f11, f21, f12, g = (acb(t).real for t in (J.v, -J.a, -J.b, J.ab))
            single = odd = xodd = correction = 0
            for start, end in sides(poly):
                edge = difference(end, start)
                length2 = dot(edge, edge)
                oa, ob = difference(start, a), difference(start, b)
                roots = [root(o, edge, length2, h) for o in (oa, ob)]
                same = dot(oa, oa) == dot(ob, ob) and dot(d, edge) == 0
                for o, r in zip((oa, ob), roots):
                    (term,) = edge_moments([r], length2, [1], 0)
                    single += real(cross(o, edge)) * term / (2 * H2)
                den = roots[:1] if same else roots
                t, u, v = edge_moments(den, length2, [3] if same else [1, 2], 2)
                t0, u0 = edge_moments(den, length2, [2] if same else [1, 1], 1)
                l, z = real(length2), real(dot(ob, edge))
                E = -z * t - l * u
                odd += E
                xodd += real(dot(oa, d)) / D * E - real(dot(edge, d)) / D * (
                    z * u + l * v
                )
                correction -= real(dot(oa, edge)) * t0 + l * u0
            x = (f12 - f21 + real(d2) * g) / (2 * D)
            xx = (single - 2 * f11 + 2 * real(d2) * (f12 - f21) + real(d2) ** 2 * g) / (
                4 * real(d2)
            )
            m = (
                g,
                x,
                odd / (2 * D),
                (xodd - correction / (2 * D)) / (2 * D),
                xx,
                f12 - H2 * g - xx,
            )
        return transform([t * real(h) ** 4 / arb.pi() ** 2 for t in m], a, axes, frame)


def verify():
    from time import perf_counter_ns

    from scipy.special import roots_legendre

    def pt(x, y):
        return Fr(x), Fr(y)

    a, b, h = pt(0, 0), pt(3, 0), Fr(2)
    regular = (pt("-1.5", "-.8"), pt(".17", "-1.4"), pt("2.8", 1), pt("1.4", "2.3"))

    def box(lo, hi, bottom, top):
        return pt(lo, bottom), pt(hi, bottom), pt(hi, top), pt(lo, top)

    cases = [
        (a, b, regular, h),
        (b, a, regular, h),
        (a, a, regular, h),
        (a, b, box(4, 5, -2, 2), h),
        (a, b, box(4, 5, 0, 2), h),
        (a, b, box("1.5", 2, -2, 2), h),
        (a, pt("0.00000000001", "-.00000000001"), regular, h),
        (
            pt("-.597", "1.86"),
            pt(1, ".57"),
            (pt("-2.172", "1.34"), pt("-2.166", "1.341"), pt("-2.170", "1.345")),
            Fr(".04"),
        ),
    ]
    grid, weights = roots_legendre(48)
    u, v = np.meshgrid((1 + grid) / 2, (1 + grid) / 2, indexing="ij")
    weight = np.outer(weights, weights) / 4 * (1 - u)
    for a, b, poly, h in cases:
        frame = chart(poly)
        center, scale = np.array(frame, dtype=float)

        def numeric(poly, center, scale, a, b, h):
            out = np.zeros((3, 6))
            p = np.array(poly, dtype=float)
            for i in range(1, len(p) - 1):
                d, e = p[i] - p[0], p[i + 1] - p[0]
                xy = p[0] + u[:, :, None] * d + ((1 - u) * v)[:, :, None] * e
                x, y = ((xy - center) / scale).T
                terms = np.array([np.ones_like(x), x, y, x * y, x * x, y * y]).T

                def K(o, xy=xy):
                    return float(h) ** 2 / (
                        np.pi
                        * (
                            np.sum((xy - np.array(o, dtype=float)) ** 2, axis=2)
                            + float(h) ** 2
                        )
                        ** 2
                    )

                for j, f in enumerate((1, K(a), K(a) * K(b))):
                    out[j] += np.einsum("ijk,ij->k", terms, weight * f) * np.linalg.det(
                        [d, e]
                    )
            return out

        begin = perf_counter_ns()
        m = two_poles(a, b, poly, h, frame)
        ms = (perf_counter_ns() - begin) / 1e6
        exact = np.array([area_moments(poly, frame), one_pole(a, poly, h, frame), m])
        ref = numeric(poly, center, scale, a, b, h)
        err = np.max(abs(exact - ref) / np.max(abs(ref), axis=1)[:, None], axis=1)
        print(a, b, "quadratic table ms, scaled differences", ms, err, flush=True)
        assert np.all(err < 2e-12), (exact, ref)
    print("peak process RSS", __import__("resource").getrusage(0).ru_maxrss)


if __name__ == "__main__":
    verify()
