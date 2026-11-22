"""Continuous finite-aperture equilibrium bounds and independent checks.

Run from the repository root with NumPy, SciPy and mpmath. Only the reference
solver uses area quadrature. Coordinates are metres and light is pi-scaled.
"""

import json
import math
import runpy
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import cho_factor, cho_solve

cavity = runpy.run_path(Path(__file__).with_name("check-finite-cavity.py"))


def face(rect):
    a, b, c, d = rect
    return np.array([(a + b) / 2, (c + d) / 2]), np.array([(b - a) / 2, (d - c) / 2])


def aperture(paper, wall, gap, lamp):
    center, half = face(paper)
    light = np.asarray(lamp[:2])
    scale = lamp[2] / (lamp[2] - gap)
    if scale <= 0:
        raise ValueError("lamp must be beyond the paper")
    center = light + scale * (center - light)
    lo = np.maximum(center - scale * half, wall[::2])
    hi = np.minimum(center + scale * half, wall[1::2])
    return None if np.any(hi <= lo) else (lo[0], hi[0], lo[1], hi[1])


def max_displacements(paper, wall):
    pc, ph = face(paper)
    wc, wh = face(wall)
    return abs(pc - wc) + ph + wh


def sech(x):
    e = np.exp(-x)
    return 2 * e / (1 + e * e)


def relative_residual(n, mu):
    """A pair of Chebyshev modes with R(0)=1 and R'(0)=0 in squared distance."""
    k = np.arange(1, n)
    alpha = (k / n) * np.tanh(k * mu) / np.tanh(n * mu)
    bounds = (sech(k * mu) + alpha * sech(n * mu)) / (1 - alpha)
    i = int(np.argmin(bounds))
    return float(bounds[i]), int(k[i]), float(alpha[i])


def kernel_order(paper, wall, gap, relative):
    span = np.linalg.norm(max_displacements(paper, wall))
    mu = 2 * math.asinh(gap / span)
    # The one-point Chebyshev extremal bound applies even without R'(0)=0.
    lower = max(0, math.ceil(math.acosh(1 / relative) / mu) - 2)
    n = max(lower + 2, 2)
    while relative_residual(n, mu)[0] > relative:
        n += 1
    defect, k, _ = relative_residual(n, mu)
    return {
        "degree": n - 2,
        "necessary_degree": lower,
        "residual_modes": [k, n],
        "uniform_relative_defect": defect,
        "target": relative,
    }


def radial_coefficients(span, gap, n):
    """Chebyshev coefficients of the optical polynomial. No function values fitted."""
    # The double root at zero is imposed before conversion to machine precision.
    with mp.workdps(55):
        w = mp.mpf(float(span)) ** 2 / 2
        pole = 1 + mp.mpf(float(gap)) ** 2 / w
        mu = mp.acosh(pole)
        defect, k, _ = relative_residual(n, float(mu))
        alpha = k * mp.tanh(k * mu) / (n * mp.tanh(n * mu))
        coeff = [mp.mpf(0)] * (n + 1)
        coeff[0] = 1
        coeff[k] = -1 / ((1 - alpha) * mp.cosh(k * mu))
        coeff[n] = alpha / ((1 - alpha) * mp.cosh(n * mu))
        # Divide twice by (pole-t), using t*T_j=(T_{j+1}+T_{j-1})/2 for j>0.
        for _ in range(2):
            quotient = [mp.mpf(0)] * (len(coeff) - 1)
            for j in range(len(quotient) - 1, -1, -1):
                quotient[j] = -coeff[j + 1] * (2 if j else 1)
                coeff[j] -= pole * quotient[j]
                if j:
                    coeff[j - 1] += quotient[j] / 2
            assert abs(coeff[0]) < mp.mpf("1e-40")
            coeff = quotient
        scale = mp.mpf(float(gap)) ** 2 / (mp.pi * w * w)
        return np.array([float(c * scale) for c in coeff]), defect


def times_t2(coeff, axis):
    # T_2*T_i=(T_{i+2}+T_{|i-2|})/2. Only leading, structural zeros are truncated.
    c = np.moveaxis(coeff, axis, 0)
    out = np.zeros_like(c)
    out[2:] += c[:-2] / 2
    out[:-2] += c[2:] / 2
    out[2] += c[0] / 2
    out[1] += c[1] / 2
    return np.moveaxis(out, 0, axis)


def displacement_modes(radial, extents):
    size = 2 * len(radial) - 1
    one = np.zeros((size, size))
    one[0, 0] = 1
    if size == 1:
        return radial[0] * one
    ax, ay = extents**2 / (extents @ extents)

    def multiply(c):
        return -ax * times_t2(c, 0) - ay * times_t2(c, 1)

    past, current = one, multiply(one)
    result = radial[0] * one + radial[1] * current
    for c in radial[2:]:
        past, current = current, 2 * multiply(current) - past
        result += c * current
    return result


def legendre_coordinate(coeff, axis):
    c = np.moveaxis(coeff, axis, 0)
    j = np.arange(1, len(c))
    w = (j / np.sqrt(4 * j * j - 1))[:, None]
    out = np.zeros_like(c)
    out[1:] += w * c[:-1]
    out[:-1] += w * c[1:]
    return np.moveaxis(out, 0, axis)


def legendre_differences(size, center, paper_half, wall_half, limit):
    """Expand each T_n((paper-wall)/limit) in orthonormal face polynomials."""
    stack = np.zeros((size, size, size))
    stack[0, 0, 0] = 1

    def coordinate(c):
        return (
            center * c
            + paper_half * legendre_coordinate(c, 0)
            - wall_half * legendre_coordinate(c, 1)
        ) / limit

    if size > 1:
        stack[1] = coordinate(stack[0])
    for n in range(2, size):
        stack[n] = 2 * coordinate(stack[n - 1]) - stack[n - 2]
    return stack.reshape(size, -1)


def optical_matrix(paper, wall, h, degree):
    extent = max_displacements(paper, wall)
    kernel, defect = radial_coefficients(np.linalg.norm(extent), h, degree + 2)
    displacement = displacement_modes(kernel, extent)
    size = len(displacement)
    pc, ph = face(paper)
    wc, wh = face(wall)
    x, y = [legendre_differences(size, *args) for args in zip(pc - wc, ph, wh, extent)]
    B = ((x.T @ displacement) @ y).reshape([size] * 4).transpose(0, 2, 1, 3)
    # A term of total degree 2d cannot contain a higher face mode.
    modes = np.tri(size, dtype=bool)[::-1]
    return B[modes][:, modes], modes, defect


def edge_powers(lo, hi, distance, n):
    """Integrals of t^k/sqrt(distance^2+t^2) from the two endpoints."""
    left, right = mp.sqrt(distance**2 + lo**2), mp.sqrt(distance**2 + hi**2)
    edge = [mp.asinh(hi / distance) - mp.asinh(lo / distance)]
    if n:
        edge.append(right - left)
    for k in range(2, n + 1):
        edge.append(
            (
                hi ** (k - 1) * right
                - lo ** (k - 1) * left
                - (k - 1) * distance**2 * edge[k - 2]
            )
            / k
        )
    return edge


def lamp_monomials(rect, lamp, degree):
    """Integrate (x-lx)^i(y-ly)^j against H/(H^2+r^2)^(3/2) over a rectangle."""
    lx, ly, h = lamp
    a, b, c, d = [mp.mpf(float(v)) - s for v, s in zip(rect, [lx, lx, ly, ly])]
    xedges = [edge_powers(c, d, mp.sqrt(h * h + x * x), degree) for x in (a, b)]
    yedges = [edge_powers(a, b, mp.sqrt(h * h + y * y), degree) for y in (c, d)]

    def bx(i, j):
        return b**i * xedges[1][j] - a**i * xedges[0][j]

    def by(i, j):
        return d**j * yedges[1][i] - c**j * yedges[0][i]

    def angle(x, y):
        return mp.atan2(x * y, h * mp.sqrt(h * h + x * x + y * y))

    I, J = {}, {}
    I[0, 0] = (angle(b, d) - angle(a, d) - angle(b, c) + angle(a, c)) / h
    for n in range(degree + 1):
        for i in range(n + 1):
            j = n - i
            if i:
                I[i, j] = (i - 1) * J.get((i - 2, j), 0) - bx(i - 1, j)
            elif j:
                I[i, j] = (j - 1) * J.get((i, j - 2), 0) - by(i, j - 1)
            J[i, j] = (bx(i + 1, j) + by(i, j + 1) - h * h * I[i, j]) / (n + 1)
    return {ij: h * v for ij, v in I.items()}


def lamp_modes(wall, shadow, lamp, modes):
    """Clipped lamp moments in wall coordinates, with no samples of illumination."""
    degree = len(modes) - 1
    wc, wh = face(wall)
    with mp.workdps(max(55, 35 + 3 * degree)):
        light = [mp.mpf(float(v)) for v in lamp]
        moments = lamp_monomials(wall, light, degree)
        if shadow is not None:
            removed = lamp_monomials(shadow, light, degree)
            moments = {ij: v - removed[ij] for ij, v in moments.items()}

        def polynomials(axis):
            shift = (light[axis] - wc[axis]) / wh[axis]
            scale = 1 / mp.mpf(float(wh[axis]))
            rows = [[mp.mpf(1)]]
            if degree:
                rows.append([shift, scale])
            for n in range(2, degree + 1):
                p = rows[-1]
                t = [shift * x for x in [*p, 0]]
                for j, v in enumerate(p):
                    t[j + 1] += scale * v
                for j, v in enumerate(rows[-2]):
                    t[j] -= mp.mpf(n - 1) / (2 * n - 1) * v
                rows.append([mp.mpf(2 * n - 1) / n * v for v in t])
            return [[v * mp.sqrt(2 * j + 1) for v in p] for j, p in enumerate(rows)]

        x, y = polynomials(0), polynomials(1)
        # Contract once per x mode, then use the remaining y-polynomials.
        xm = {
            (i, b): sum(v * moments[a, b] for a, v in enumerate(x[i]))
            for i in range(degree + 1)
            for b in range(degree - i + 1)
        }
        area = 4 * wh.prod()
        return np.array(
            [
                float(sum(w * xm[i, b] for b, w in enumerate(y[j])) / area)
                for i, j in zip(*np.where(modes))
            ]
        )


def values(rect, points, modes):
    c, h = face(rect)
    p = (np.asarray(points) - c) / h
    degree = len(modes) - 1
    norm = np.sqrt(2 * np.arange(degree + 1) + 1)
    x, y = [np.polynomial.legendre.legvander(t, degree) * norm for t in p.T]
    return (x[:, :, None] * y[:, None, :])[:, modes]


def bounded_field(paper, wall, gap, lamp, q, power, degree, points, wall_points):
    B, modes, delta = optical_matrix(paper, wall, gap, degree)
    wp, ww = [4 * face(rect)[1].prod() for rect in (paper, wall)]
    shadow = aperture(paper, wall, gap, lamp)
    lamp_coeff = lamp_modes(wall, shadow, lamp, modes)
    paper_values = values(paper, points, modes)
    wall_values = values(wall, wall_points, modes)
    gram = (wp * ww) * (B @ B.T)
    rhs = q * power * ww * (B @ lamp_coeff)
    answer = {}
    if delta >= 1 or q * ((1 + delta) / (1 - delta)) ** 2 >= 1:
        raise ArithmeticError("upper comparison has no contraction certificate")
    for side, scale in (("lower", 1 / (1 + delta)), ("upper", 1 / (1 - delta))):
        factor = cho_factor(np.eye(len(B)) - q * scale**2 * gram)
        u = cho_solve(factor, scale * rhs)
        answer[side] = {
            "paper": (paper_values @ u).tolist(),
            "wall_return_before_reflectance": (
                wall_values @ (scale * wp * (B.T @ u))
            ).tolist(),
        }
    return dict(
        degree=degree,
        uniform_kernel_relative_defect=delta,
        coefficients_per_face=len(B),
        **answer,
    )


def gauss_rectangle(rect, order):
    c, h = face(rect)
    t, w = np.polynomial.legendre.leggauss(order)
    x, y = np.meshgrid(c[0] + h[0] * t, c[1] + h[1] * t, indexing="ij")
    return np.column_stack((x.ravel(), y.ravel())), (h.prod() * np.outer(w, w)).ravel()


def lit_parts(wall, shadow):
    if shadow is None:
        return [wall]
    a, b, c, d = wall
    e, f, g, k = shadow
    parts = [(a, e, c, d), (f, b, c, d), (e, f, c, g), (e, f, k, d)]
    return [r for r in parts if r[0] < r[1] and r[2] < r[3]]


def lamp_density(lamp, pts):
    return lamp[2] * (lamp[2] ** 2 + np.sum((pts - lamp[:2]) ** 2, axis=1)) ** -1.5


def kernel(x, y, h):
    dx = x[:, None, 0] - y[None, :, 0]
    dy = x[:, None, 1] - y[None, :, 1]
    return (h * h / np.pi) / (h * h + dx * dx + dy * dy) ** 2


def reference(paper, wall, gap, lamp, q, power, points, wall_points, order):
    # Numerical oracle with unrelated point locations, exact optical kernel and fresh solve.
    x, wx = gauss_rectangle(paper, order)
    y, wy = gauss_rectangle(wall, order)
    shadow = aperture(paper, wall, gap, lamp)
    lit = [gauss_rectangle(r, order) for r in lit_parts(wall, shadow)]

    def forcing(z):
        return (
            sum(
                (kernel(z, s, gap) @ (ws * lamp_density(lamp, s)) for s, ws in lit),
                start=np.zeros(len(z)),
            )
            * q
            * power
        )

    A = kernel(x, y, gap) * np.sqrt(wy)
    M = np.sqrt(wx)[:, None] * A
    factor = cho_factor(np.eye(len(x)) - q * (M @ M.T))
    u = cho_solve(factor, np.sqrt(wx) * forcing(x))
    v = M.T @ u
    direct = forcing(points)
    return {
        "paper": (direct + q * ((kernel(points, y, gap) * np.sqrt(wy)) @ v)).tolist(),
        "paper_first": direct.tolist(),
        "wall_return_before_reflectance": (
            kernel(wall_points, x, gap) @ (np.sqrt(wx) * u)
        ).tolist(),
    }


def geometry_check(paper, wall, gap, lamp, q, power, degrees):
    pc, ph = face(paper)
    wc, wh = face(wall)
    points = pc + ph * np.array([[0, 0], [1, 0], [1, 1], [-0.72, 0.83], [0.19, -0.53]])
    wall_points = wc + wh * np.array([[0, 0], [-1, 1], [0.31, -0.57]])
    refs = [
        reference(paper, wall, gap, lamp, q, power, points, wall_points, o)
        for o in (24, 30)
    ]
    fields = [
        bounded_field(paper, wall, gap, lamp, q, power, d, points, wall_points)
        for d in degrees
    ]
    for field in fields:
        for key in ("paper", "wall_return_before_reflectance"):
            exact = np.array(refs[-1][key])
            assert np.max(abs(exact - refs[0][key])) < 1e-10
            assert np.all(exact >= np.array(field["lower"][key]) - 1e-12)
            assert np.all(exact <= np.array(field["upper"][key]) + 1e-12)
    return {
        "paper": list(paper),
        "wall": list(wall),
        "gap": gap,
        "lamp": list(lamp),
        "gain": q,
        "power": power,
        "shadow": aperture(paper, wall, gap, lamp),
        "paper_probes": points.tolist(),
        "wall_probes": wall_points.tolist(),
        "reference_orders": [24, 30],
        "reference": refs,
        "fields": fields,
    }


def main():
    p, w, h, rp, rw, lamp, power = cavity["room"]()
    paper, wall = map(cavity["bbox"], (p, w))
    gains = np.array(rp) * rw
    q = gains[0]
    limits = []
    for e in [0.05, 0.001, 1e-6]:
        order = kernel_order(paper, wall, h, e)
        d = order["degree"]
        count = (2 * d + 1) * (d + 1)
        order.update(
            face_modes_in_implementation=count, bytes_for_one_dense_matrix=8 * count**2
        )
        limits.append(order)
    # Same apertures, new gap. The second pose changes the actual shadow and the lamp.
    fixtures = [
        geometry_check(paper, wall, 2.0, lamp, q, power[0], [8, 13]),
        geometry_check(
            paper, (-2.7, 3.8, -0.2, 3.5), 2.4, [-0.8, 3.4, 7.1], q, power[0], [7, 12]
        ),
    ]
    shadow = aperture(paper, wall, h, lamp)
    mask = np.tri(9, dtype=bool)[::-1]
    actual_moments = lamp_modes(wall, shadow, lamp, mask)
    ref = np.zeros_like(actual_moments)
    for rect in lit_parts(wall, shadow):
        pts, weights = gauss_rectangle(rect, 32)
        ref += values(wall, pts, mask).T @ (weights * lamp_density(lamp, pts))
    ref /= 4 * face(wall)[1].prod()
    moment_error = float(max(abs(ref - actual_moments)))
    assert moment_error < 1e-13
    print(
        json.dumps(
            {
                "actual_cavity": {
                    "gap": h,
                    "paper": paper,
                    "wall": wall,
                    "lamp": lamp,
                    "shadow": shadow,
                    "wall_lamp_moments_checked": len(ref),
                    "maximum_absolute_moment_difference": moment_error,
                    "order_costs": limits,
                },
                "wider_gap_fixtures": fixtures,
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
