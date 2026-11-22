"""Continuous Schur kernel for the isolated finite parallel diffuse cavity.

Run from the repository root with Python, NumPy, SciPy, mpmath and Node.
The contour formula contains no area quadrature. Independent checks below use
ordinary area integration and stochastic diffuse transport.
"""

import json
import math
import subprocess
from collections import Counter
from itertools import pairwise

import mpmath as mp
import numpy as np


def simple_integral(pole, order):
    if order == 1:
        return mp.log1p(-1 / pole)
    return ((1 - pole) ** (1 - order) - (-pole) ** (1 - order)) / (1 - order)


def residues(zeros, poles, scale=1):
    """Principal parts of a proper rational function from its linear factors."""
    poles = Counter(poles)
    for root, order in poles.items():
        coeff = [scale] + [0] * (order - 1)

        def multiply(left, right):
            return [sum(left[i - j] * right[j] for j in range(i + 1)) for i in range(len(left))]

        for zero in zeros:
            coeff = multiply(coeff, ([root - zero, 1] + [0] * order)[:order])
        for other, power in poles.items():
            if other == root:
                continue
            offset = root - other
            coeff = multiply(
                coeff,
                [
                    (-1) ** j * math.comb(power + j - 1, j) / offset ** (power + j)
                    for j in range(order)
                ],
            )
        for i, c in enumerate(coeff):
            yield root, order - i, c


def integrate_rational(zeros, poles, scale=1):
    return sum(c * simple_integral(p, k) for p, k, c in residues(zeros, poles, scale))


def log_pair(a, b):
    """Integrate log((t-b)/(-b))/(t-a) along [0,1] using endpoint dilogarithms."""
    if a == b:
        return simple_integral(a, 1) ** 2 / 2

    def u(t):
        return (t - a) / (b - a)

    slope = mp.im(1 / (b - a))
    knots = [mp.mpf(0), mp.mpf(1)]
    if slope:
        t = -mp.im(u(0)) / slope
        if 0 < t < 1 and mp.re(u(t)) >= 1:
            knots.insert(1, t)
    result = 0
    for p, q in pairwise(knots):
        side = mp.sign(mp.im(u((p + q) / 2)))

        def primitive(v, side):
            x = mp.re(v)
            if x > 1 and abs(mp.im(v)) < mp.eps * 32 * max(1, abs(v)):
                log = mp.log(x - 1) - 1j * side * mp.pi
                return log, mp.pi**2 / 6 - mp.log(x) * log - mp.polylog(2, 1 - x)
            return mp.log1p(-v), mp.polylog(2, v)

        log, first = primitive(u(p), side)
        _, last = primitive(u(q), side)
        result += (mp.log1p(-p / b) - log) * mp.log1p((q - p) / (p - a)) + first - last
    return result


def planar_kernel(radius, gap):
    """Infinite-wall kernel, with both paper positions at the same gap."""
    d = radius / 2
    if not d:
        return 1 / (3 * mp.pi * gap**2)
    s = mp.sqrt(gap**2 + d**2)
    i1 = mp.asinh(d / gap) / (d * s)
    i2 = (1 / gap**2 + i1) / (2 * s**2)
    i3 = (1 / gap**4 + 3 * i2) / (4 * s**2)
    return gap**4 * (i2 - gap**2 * i3) / (2 * mp.pi * d**2)


def coincident_kernel(aperture, h):
    total = 0
    for p, q in zip(aperture, aperture[1:] + aperture[:1]):
        e = q - p
        axis = e / abs(e)
        along = mp.re(p * axis.conjugate())
        offset = -mp.im(p * axis.conjugate())
        v = h**2 + offset**2

        def primitive(u, v=v):
            j1 = mp.atan(u / mp.sqrt(v)) / mp.sqrt(v)
            j2 = (u / (v + u * u) + j1) / (2 * v)
            j3 = (u / (v + u * u) ** 2 + 3 * j2) / (4 * v)
            return j3 + j2 / h**2 + j1 / h**4

        total += offset * (primitive(along + abs(e)) - primitive(along))
    return h**2 * total / (6 * mp.pi**2)


def edge_terms(start, end, d, h, s):
    e = end - start
    length2 = abs(e) ** 2
    critical = [(r - start) / e for r in (-s, s)]
    k = -2 * d * e**2
    sites = [(-d - start) / e, (d - start) / e]
    factors = []
    rational = []
    for a, zero, sign in zip((-d, d), sites, (1, -1)):
        perpendicular = mp.im((start - a) * e.conjugate()) / abs(e)
        projection = -mp.re((start - a) * e.conjugate()) / length2
        width = mp.sqrt(h * h + perpendicular**2) / abs(e)
        roots = [projection + 1j * width, projection - 1j * width]
        factors.extend((v, sign) for v in roots)
        rational.extend(residues([zero], roots + critical * 2, -(e**2) / (length2 * k**2)))

    def log_value(t):
        z = start + e * t
        return mp.log((abs(z + d) ** 2 + h * h) / (abs(z - d) ** 2 + h * h))

    return (
        critical,
        rational,
        list(residues(sites, critical * 3, -2 * e**3 / k**3)),
        factors,
        log_value,
    )


def on_segment(p):
    return (
        abs(mp.im(p)) <= mp.eps * 64 * max(1, abs(p))
        and -64 * mp.eps <= mp.re(p) <= 1 + 64 * mp.eps
    )


def log_jet(p, n, factors, log_value):
    if n == 0:
        return log_value(mp.re(p))
    return (-1) ** (n - 1) * sum(sign / (p - b) ** n for b, sign in factors) / n


def pole_parts(data, e):
    """Coefficients of the holomorphic principal part at an on-contour root."""
    critical, rational, logs, factors, log_value = data
    parts = {}
    for i, p in enumerate(critical):
        if on_segment(p):
            coefficients = Counter()
            for root, k, c in rational:
                if root == p:
                    coefficients[k] += c
            for root, k, c in logs:
                if root == p:
                    for j in range(k):
                        coefficients[k - j] += c * log_jet(p, j, factors, log_value)
            parts[i] = {k: c * e ** (k - 1) for k, c in coefficients.items()}
    return parts


def regular_log_integral(p, k, factors, log_value):
    """Remove the first k Taylor terms before integrating through the pole."""
    p = mp.re(p)
    if k == 1:
        return sum(
            sign * (mp.polylog(2, -p / (b - p)) - mp.polylog(2, (1 - p) / (b - p)))
            for b, sign in factors
        )

    def boundary(t):
        if abs(t - p) <= mp.eps * 64:
            return 0
        remainder = log_value(t) - sum(
            log_jet(p, j, factors, log_value) * (t - p) ** j for j in range(k)
        )
        return remainder * (t - p) ** (1 - k)

    derivative = sum(
        sign * (-1) ** (k - 1) * simple_integral(b, 1) / (p - b) ** (k - 1) for b, sign in factors
    )
    return (boundary(1) - boundary(0) - derivative) / (1 - k)


def edge_integral(data, e, removed):
    critical, rational, logs, factors, log_value = data
    l0, l1 = log_value(0), log_value(1)
    result = sum(c * simple_integral(p, k) for p, k, c in rational if not on_segment(p))
    for p, order, weight in logs:
        if on_segment(p):
            term = regular_log_integral(p, order, factors, log_value)
        elif order == 1:
            term = l0 * simple_integral(p, 1) + sum(sign * log_pair(p, b) for b, sign in factors)
        else:
            term = (
                l1 * (1 - p) ** (1 - order)
                - l0 * (-p) ** (1 - order)
                - sum(sign * integrate_rational([], [p] * (order - 1) + [b]) for b, sign in factors)
            ) / (1 - order)
        result += weight * term
    for i, parts in removed.items():
        p = critical[i]
        if not on_segment(p):
            result -= sum(c * e ** (1 - k) * simple_integral(p, k) for k, c in parts.items())
    return result


def wall_eliminated_core(a, b, wall, gap):
    """Entry of A* A evaluated directly for a convex counterclockwise wall."""
    a, b = mp.mpc(a), mp.mpc(b)
    h = mp.mpf(gap)
    if not h > 0:
        raise ValueError("parallel faces require positive separation")
    if a == b:
        return coincident_kernel([mp.mpc(z) - a for z in wall], h)
    mid = (a + b) / 2
    rotate = (b - a).conjugate() / abs(b - a)
    vertices = [(mp.mpc(z) - mid) * rotate for z in wall]
    d = abs(b - a) / 2
    s = mp.sqrt(d * d + h * h)
    edges = list(zip(vertices, vertices[1:] + vertices[:1]))
    terms = [edge_terms(p, q, d, h, s) for p, q in edges]
    removed = {}
    for data, (p, q) in zip(terms, edges):
        removed.update(pole_parts(data, q - p))
    enclosed = sum(
        i not in removed and all(mp.im((q - p).conjugate() * (point - p)) > 0 for p, q in edges)
        for i, point in enumerate((-s, s))
    )
    boundary = sum(edge_integral(data, q - p, removed) for data, (p, q) in zip(terms, edges))
    return mp.im(boundary) * h**4 / (2 * mp.pi**2) + enclosed * planar_kernel(2 * d, h) / 2


def wall_eliminated(a, b, wall, gap):
    """Keep the same contour identity when current-pose endpoints nearly coalesce."""
    a, b = mp.mpc(a), mp.mpc(b)
    h = mp.mpf(gap)
    if h <= 0:
        raise ValueError("parallel faces require positive separation")
    scale = max(h, abs(b - a), *(abs(mp.mpc(z) - a) for z in wall))
    smallest = min(h, abs(b - a)) if a != b else h
    extra = 8 + max(0, 4 * int(mp.ceil(mp.log10(scale / smallest))))
    with mp.extradps(extra):
        return wall_eliminated_core(a, b, wall, h)


def area_check(a, b, wall, h, order):
    """Independent tensor Gauss integration on the physical wall."""
    x0, x1 = min(z.real for z in wall), max(z.real for z in wall)
    y0, y1 = min(z.imag for z in wall), max(z.imag for z in wall)
    nodes, weights = np.polynomial.legendre.leggauss(order)

    def axis(lo, hi, p, q):
        points = sorted(
            {lo, hi}
            | {v + k * h for v in (p, q) for k in (-16, -4, -1, 0, 1, 4, 16) if lo < v + k * h < hi}
        )
        pos, wt = [], []
        for l, r in pairwise(points):
            pos.extend((r + l) / 2 + (r - l) * nodes / 2)
            wt.extend((r - l) * weights / 2)
        return np.array(pos), np.array(wt)

    x, wx = axis(x0, x1, a.real, b.real)
    y, wy = axis(y0, y1, a.imag, b.imag)
    z = x[:, None] + 1j * y[None, :]
    f = (h * h / np.pi) ** 2 / ((abs(z - a) ** 2 + h * h) * (abs(z - b) ** 2 + h * h)) ** 2
    return np.sum(f * wx[:, None] * wy[None, :])


def room():
    script = (
        """import {buildRoom} from './src/room.js'; console.log(JSON.stringify(buildRoom()));"""
    )
    scene = json.loads(
        subprocess.check_output(["node", "--input-type=module", "-e", script], text=True)
    )
    by_name = {r["id"]: r for r in scene["rectangles"]}
    paper, wall = (by_name[k] for k in ("print-paper", "north-wall"))

    def polygon(rect):
        center = complex(*rect["center"][:2])
        u, v = (complex(*rect[k][:2]) for k in ("axisU", "axisV"))
        return [center - u - v, center + u - v, center + u + v, center - u + v]

    return (
        polygon(paper),
        polygon(wall),
        paper["center"][2] - wall["center"][2],
        paper["color"],
        wall["color"],
        [*scene["lightPosition"][:2], scene["lightPosition"][2] - wall["center"][2]],
        scene["lampRGB"],
    )


def bbox(vertices):
    return (
        min(z.real for z in vertices),
        max(z.real for z in vertices),
        min(z.imag for z in vertices),
        max(z.imag for z in vertices),
    )


def tail_bound(paper, wall, h, gains):
    a, b, c, d = bbox(paper)
    w, x, y, z = bbox(wall)
    margins = np.array([a - w, x - b, c - y, z - d])
    if min(margins) < 0:
        raise ValueError("the positive-margin bound needs nested planar footprints")
    lens = np.hypot(margins, h)
    one_side = h * h / (2 * lens * (lens + margins))
    lost_norm = float(one_side @ one_side)
    return {
        "margins": margins.tolist(),
        "kernel_norm_bound": lost_norm,
        "settled_bound_per_unit_forcing": (gains * lost_norm / (1 - gains) ** 2).tolist(),
    }


def bulk_values(r, h):
    d = r / 2
    s = np.hypot(d, h)
    x = (r / h) ** 2
    small = x < 0.1
    # Local evaluation of the analytic bulk formula at its removable singularity.
    coeff = [
        2 * (-1) ** i * math.comb(i + 2, 2) * math.factorial(i + 1) ** 2 / math.factorial(2 * i + 3)
        for i in range(12)
    ]
    result = np.empty_like(r)
    result[small] = np.polynomial.polynomial.polyval(x[small], coeff) / (np.pi * h * h)
    v = d[~small]
    w = s[~small]
    i1 = np.arcsinh(v / h) / (v * w)
    i2 = (1 / h**2 + i1) / (2 * w**2)
    i3 = (1 / h**4 + 3 * i2) / (4 * w**2)
    result[~small] = h**4 * (i2 - h * h * i3) / (2 * np.pi * v * v)
    return result


def rectangle_gain(rect, x, y, h):
    """Mass of the parallel Lambertian kernel over a rectangle."""
    total = np.zeros((len(x), len(y)))
    for p, q in zip(rect, rect[1:] + rect[:1]):
        axis = (q - p) / abs(q - p)
        relative = (p.real - x)[:, None] + 1j * (p.imag - y)
        local = relative * axis.conjugate()
        normal = -local.imag
        v = np.hypot(h, normal)
        total += normal / v * (np.arctan((local.real + abs(q - p)) / v) - np.arctan(local.real / v))
    return total / (2 * np.pi)


def solid_angle(rect, light):
    x0, x1, y0, y1 = bbox(rect)
    lx, ly, height = light

    def corner(x, y):
        x -= lx
        y -= ly
        return np.arctan2(x * y, height * np.sqrt(height**2 + x * x + y * y))

    return corner(x1, y1) - corner(x0, y1) - corner(x1, y0) + corner(x0, y0)


def lamp_projection(paper, wall, h, lamp, x, y, probes, sx, sy):
    """Independent reference forcing on the paper by FFT cell integration."""
    from scipy.fft import irfft2, next_fast_len, rfft2

    xmin, xmax, ymin, ymax = bbox(wall)
    wx = xmin + (np.arange(round((xmax - xmin) / sx)) + 0.5) * sx
    wy = ymin + (np.arange(round((ymax - ymin) / sy)) + 0.5) * sy
    lx, ly, height = lamp
    shadow = [complex(lx, ly) + (z - complex(lx, ly)) * height / (height - h) for z in paper]
    u, v, l, r = bbox(shadow)

    def overlap(pos, step, a, b):
        return np.clip((np.minimum(pos + step / 2, b) - np.maximum(pos - step / 2, a)) / step, 0, 1)

    visible = 1 - np.outer(overlap(wx, sx, u, v), overlap(wy, sy, l, r))
    flux = visible * height / ((wx[:, None] - lx) ** 2 + (wy - ly) ** 2 + height * height) ** 1.5
    shape = tuple(next_fast_len(2 * n) for n in flux.shape)
    dx, dy = (np.minimum(np.arange(m), m - np.arange(m)) * step for m, step in zip(shape, (sx, sy)))

    def link(x, y):
        return (sx * sy * h * h / np.pi) / (h * h + x[:, None] ** 2 + y * y) ** 2

    transform = rfft2(link(dx, dy))
    field = irfft2(rfft2(flux, s=shape) * transform, s=shape)
    ix = np.rint((x - wx[0]) / sx).astype(int)
    iy = np.rint((y - wy[0]) / sy).astype(int)
    assert np.allclose(wx[ix], x) and np.allclose(wy[iy], y)
    at_probes = np.array([np.sum(flux * link(wx - z.real, wy - z.imag)) for z in probes])
    p_view = rectangle_gain(wall, x, y, h)
    w_view = rectangle_gain(paper, wx, wy, h)
    # Clip the projected paper before integrating the exposed lamp solid angle.
    A, B, C, D = max(xmin, u), min(xmax, v), max(ymin, l), min(ymax, r)
    cut = [complex(A, C), complex(B, C), complex(B, D), complex(A, D)]
    sky = solid_angle(wall, lamp) - (solid_angle(cut, lamp) if A < B and C < D else 0)

    def balance(outgoing, rho_p, rho_w, intensity):
        body = np.zeros_like(flux)
        body[np.ix_(ix, iy)] = outgoing
        indirect = irfft2(rfft2(body, s=shape) * transform, s=shape)[: len(wx), : len(wy)]
        wall_out = rho_w * (intensity * flux + indirect)
        loss = (
            sx
            * sy
            * (np.sum(outgoing * (1 - rho_w * p_view)) + np.sum(wall_out * (1 - rho_p * w_view)))
        )
        incident = sky * rho_w * intensity
        return {
            "analytic_input": float(incident),
            "measured_absorption_and_escape": float(loss),
            "relative_discrepancy": float(loss / incident - 1),
        }

    return field[np.ix_(ix, iy)].ravel(), at_probes, balance


def continuum_reference(paper, wall, h, paper_rgb, wall_rgb, probes, step, lamp, power):
    """Numerical check only. Matrix-free CG for the radial bulk on the finite paper."""
    from scipy.fft import irfft2, next_fast_len, rfft2
    from scipy.sparse.linalg import LinearOperator, cg

    x0, x1, y0, y1 = bbox(paper)
    nx, ny = round((x1 - x0) / step), round((y1 - y0) / step)
    sx, sy = (x1 - x0) / nx, (y1 - y0) / ny
    x = x0 + (np.arange(nx) + 0.5) * sx
    y = y0 + (np.arange(ny) + 0.5) * sy
    shape = tuple(next_fast_len(2 * n) for n in (nx, ny))
    dx, dy = (np.minimum(np.arange(m), m - np.arange(m)) * s for m, s in zip(shape, (sx, sy)))
    kernel = rfft2(bulk_values(np.hypot(dx[:, None], dy), h) * sx * sy)

    def apply(v):
        v = v.reshape(nx, ny)
        return irfft2(kernel * rfft2(v, s=shape), s=shape)[:nx, :ny].ravel()

    projections = [
        bulk_values(np.hypot(x[:, None] - z.real, y - z.imag), h) * sx * sy for z in probes
    ]
    energy = []
    forcing, observed, balance = lamp_projection(paper, wall, h, lamp, x, y, probes, sx, sy)
    columns = []
    lamp_columns = []
    residual = []
    for rho_p, rho_w, intensity in zip(paper_rgb, wall_rgb, power):
        gain = rho_p * rho_w
        system = LinearOperator(
            (nx * ny, nx * ny), matvec=lambda v, q=gain: v - q * apply(v), dtype=float
        )
        rhs = np.ones(nx * ny)
        solution, info = cg(system, rhs, rtol=1e-12)
        if info:
            raise ArithmeticError(f"reference solve failed, CG status {info}")
        residual.append(float(max(abs(system @ solution - rhs))))
        columns.append(
            [float(1 + gain * np.sum(row * solution.reshape(nx, ny))) for row in projections]
        )
        lamp_solution, info = cg(system, forcing, rtol=1e-12)
        if info:
            raise ArithmeticError("lamp reference solve failed")
        energy.append(
            balance(lamp_solution.reshape(nx, ny) * gain * intensity, rho_p, rho_w, intensity)
        )
        lamp_columns.append(
            (
                observed
                + gain
                * np.array([np.sum(row * lamp_solution.reshape(nx, ny)) for row in projections])
            )
            * gain
            * intensity
        )
    return {
        "lamp_energy": energy,
        "lamp_paper_rgb": np.array(lamp_columns).T.tolist(),
        "paper_cells": [nx, ny],
        "paper_rgb": np.array(columns).T.tolist(),
        "max_residual": residual,
    }


def path_reference(paper, wall, h, gains, probes, samples, seed, lamp, power):
    """Independent finite two-solid verifier. Geometric stopping gives an unbiased
    estimate of the settled response with no maximum path length.
    """
    engine = np.random.default_rng(seed)
    results = []
    for p in probes:
        uniform = engine.random(samples)
        lengths = np.floor(np.log1p(-uniform[:, None]) / np.log(gains)).astype(int)
        target = lengths.max(axis=1)
        live = np.arange(samples)
        x = np.full(samples, p.real)
        y = np.full(samples, p.imag)
        survived = np.zeros(samples, dtype=int)
        completed = 0
        lamp_estimates = np.zeros((samples, 3))
        lx, ly, height = lamp
        px0, px1, py0, py1 = bbox(paper)
        while len(live):
            for rect in (wall, paper):
                u, phi = engine.random((2, len(live)))
                radius = h * np.sqrt(u / (1 - u))
                x[live] += radius * np.cos(2 * np.pi * phi)
                y[live] += radius * np.sin(2 * np.pi * phi)
                x0, x1, y0, y1 = bbox(rect)
                live = live[(x[live] >= x0) & (x[live] <= x1) & (y[live] >= y0) & (y[live] <= y1)]
                if rect is wall:
                    indices = live[np.any(lengths[live] == completed, axis=1)]
                    # Intersect the actual segment to the lamp with the paper.
                    xx = x[indices] + (lx - x[indices]) * h / height
                    yy = y[indices] + (ly - y[indices]) * h / height
                    lit = (xx < px0) | (xx > px1) | (yy < py0) | (yy > py1)
                    density = (
                        height
                        / ((x[indices] - lx) ** 2 + (y[indices] - ly) ** 2 + height**2) ** 1.5
                    )
                    lamp_estimates[indices] += (
                        (lengths[indices] == completed)
                        * (lit * density)[:, None]
                        * gains
                        * power
                        / (1 - gains)
                    )
                    live = live[target[live] > completed]
            completed += 1
            survived[live] = completed
        estimates = (survived[:, None] >= lengths) / (1 - gains)
        results.append(
            {
                "lamp_paper_rgb": lamp_estimates.mean(axis=0).tolist(),
                "lamp_std_error": (lamp_estimates.std(axis=0, ddof=1) / np.sqrt(samples)).tolist(),
                "paper_rgb": estimates.mean(axis=0).tolist(),
                "std_error": (estimates.std(axis=0, ddof=1) / np.sqrt(samples)).tolist(),
            }
        )
    return {"samples_per_probe": samples, "seed": seed, "probes": results}


def commutation_certificate(paper, wall, h):
    """Exact nonzero minor of necessary polynomial intertwining equations.

    Work in centimetres over a prime field. Zero normal flux on every edge
    factors the two diagonal principal coefficients and the off-diagonal one.
    """
    import random

    prime = 1000003

    def centimetres(x):
        n = round(100 * x)
        if abs(n - 100 * x) > 1e-9:
            raise ValueError("the exact certificate uses this room's centimetre dimensions")
        return n

    bounds = [tuple(map(centimetres, bbox(v))) for v in (paper, wall)]
    gap = centimetres(h)

    def coefficients(x, y, rx, ry, box, sign):
        l, r, b, t = box
        ux = (x - l) * (x - r)
        uy = (y - b) * (y - t)
        du = 2 * x - l - r
        dv = 2 * y - b - t
        Q = gap**2 + rx * rx + ry * ry
        out = []
        for axis in (0, 1):
            radius, base, derivative = (rx, ux, du) if axis == 0 else (ry, uy, dv)
            for i in range(3):
                for j in range(3 - i):
                    term = x**i * y**j
                    dm = (
                        (i * x ** (i - 1) * y**j if i else 0)
                        if axis == 0
                        else (j * x**i * y ** (j - 1) if j else 0)
                    )
                    out.append(
                        4 * base * term * (Q - 6 * radius**2)
                        + sign * 4 * radius * Q * (derivative * term + base * dm)
                    )
        out.append(-48 * rx * ry * ux * uy + sign * 4 * Q * (rx * ux * dv + ry * du * uy))
        out.extend(Q * Q * x**i * y**j for i in range(5) for j in range(5 - i))
        return out

    # Drop the common scalar-potential gauge by fixing the wall potential's
    # constant coefficient. A full column rank minor then proves triviality.
    rng = random.Random(47257)
    pivots = {}
    pivots_used = []
    determinant = 1
    for _ in range(350):
        x, y, a, b = [rng.randrange(-400, 401) for _ in range(4)]
        left = coefficients(x, y, x - a, y - b, bounds[0], 1)
        right = coefficients(a, b, x - a, y - b, bounds[1], -1)
        del right[13]
        row = [v % prime for v in left + [-n for n in right]]
        for k in sorted(pivots):
            c = row[k]
            if c:
                row = [(u - c * v) % prime for u, v in zip(row, pivots[k])]
        k = next((i for i, v in enumerate(row) if v), None)
        if k is None:
            continue
        inversions = sum(k < j for j in pivots)
        determinant = (determinant * row[k] * (-1) ** inversions) % prime
        inverse = pow(row[k], -1, prime)
        pivots[k] = [(c * inverse) % prime for c in row]
        pivots_used.append([x, y, a, b])
        if len(pivots) == len(row):
            break
    assert len(pivots) == 55 and determinant != 0
    return {
        "prime": prime,
        "unknown_coefficients": 56,
        "common_scalar_gauge": 1,
        "certified_rank": len(pivots),
        "minor_mod_prime": determinant,
        "integer_centimetre_evaluation_rows": pivots_used,
    }


def moving_side_derivative(a, b, x, lo, hi, h):
    """Uniform in-plane normal translation of one vertical wall edge."""
    poles = []
    for z in (a, b):
        width = mp.sqrt((x - z.real) ** 2 + h * h)
        poles += [
            (z.imag + 1j * width - lo) / (hi - lo),
            (z.imag - 1j * width - lo) / (hi - lo),
        ] * 2
    return mp.re(integrate_rational([], poles, h**4 / (mp.pi**2 * (hi - lo) ** 7)))


def edge_equilibrium(gains, h, samples, seed):
    """Two independent checks on replacing a finite aperture with straight edges."""
    rng = np.random.default_rng(seed)
    u = rng.random(samples)
    lengths = np.floor(np.log1p(-u[:, None]) / np.log(gains)).astype(int)
    targets = np.max(lengths, axis=1)
    live = np.arange(samples)
    x = np.zeros(samples)
    survived = np.zeros(samples, dtype=int)
    n = 0
    while len(live):
        live = live[targets[live] > n]
        for _ in range(2):
            r, theta = rng.random((2, len(live)))
            x[live] += h * np.sqrt(r / (1 - r)) * np.cos(2 * np.pi * theta)
        live = live[x[live] >= 0]
        n += 1
        survived[live] = n
    values = (survived[:, None] >= lengths) / (1 - gains)
    mean = values.mean(axis=0)
    stderr = values.std(axis=0, ddof=1) / np.sqrt(samples)
    exact = 1 / np.sqrt(1 - gains)
    assert np.all(abs(mean - exact) < 5 * stderr)
    # A Lambertian displacement is a Gaussian whose variance is h^2/(2E)
    # for E exponential of mean one. Both transverse coordinates share E.
    e = rng.exponential(size=(4, samples))
    v1, v2 = 1 / e[0] + 1 / e[1], 1 / e[2] + 1 / e[3]
    p = 0.25 + np.arcsin(np.sqrt(v1 / (v1 + v2))) / (2 * np.pi)
    return {
        "half_plane_edge": exact.tolist(),
        "independent_mean": mean.tolist(),
        "std_error": stderr.tolist(),
        "samples": samples,
        "seed": seed,
        "quadrant_joint_coefficient": float(np.mean(p * p)),
        "independent_edges_coefficient": (3 / 8) ** 2,
        "variance_of_conditional_survival": float(np.var(p)),
    }


def convex_area_check(a, b, polygon, h, order):
    """Independent area integral on a skew wall via a triangle change of variables."""
    n, w = np.polynomial.legendre.leggauss(order)
    u = (n[:, None] + 1) / 2
    v = (n + 1) / 2
    center = sum(polygon) / len(polygon)
    value = 0
    for c, d in zip(polygon, polygon[1:] + polygon[:1]):
        z = center + u * ((1 - v) * (c - center) + v * (d - center))
        jac = abs(((c - center).conjugate() * (d - center)).imag)
        kernel = (h * h / np.pi) ** 2 / ((abs(z - a) ** 2 + h * h) * (abs(z - b) ** 2 + h * h)) ** 2
        value += np.sum(kernel * jac * u * w[:, None] * w / 4)
    return float(value)


def pose_checks(a, b, wall, h):
    rotation = complex(0.6, 0.8)
    scale = 1.7
    offset = 2.1 - 0.85j

    def move(z):
        return offset + scale * rotation * z

    original = float(wall_eliminated(a, b, wall, h))
    transformed = float(wall_eliminated(move(a), move(b), list(map(move, wall)), scale * h))
    assert abs(scale**2 * transformed / original - 1) < 1e-12
    changed = []
    for t in (-0.2, 0.45):
        vertices = [-1.7 - 1j, 1.3 - 1.1j, 1.5 + 0.8j, -1.2 + 1.3j]
        vertices[1] += (0.3 - 0.2j) * t
        vertices[2] += (0.8 + 0.1j) * t
        gap = 0.27 + 0.08 * t
        p = complex(-0.3, 0.24 + 0.25 * t)
        q = complex(0.6 - 0.15 * t, -0.11)
        value = float(wall_eliminated(p, q, vertices, gap))
        independent = convex_area_check(p, q, vertices, gap, 90)
        assert abs(value / independent - 1) < 2e-12
        changed.append({"parameter": t, "gap": gap, "value": value, "reference": independent})
    return {
        "rotated_scaled_relative_error": abs(scale**2 * transformed / original - 1),
        "deformed": changed,
    }


def existing_path_check(paper, probes, references, h, wall_error):
    """Use the project's independent tracer on the pair and the unmodified room."""
    import tempfile

    script = """import {buildRoom} from './src/room.js';
    const s=buildRoom(); s.rectangles=s.rectangles.filter(x=>['north-wall','print-paper'].includes(x.id));
    s.roundedBoxes=[]; console.log(JSON.stringify(s));"""
    scene = subprocess.check_output(["node", "--input-type=module", "-e", script], text=True)
    xmin, xmax, ymin, ymax = bbox(paper)

    def trace(p, paths, scene_path=None):
        u, v = (p.real - xmin) / (xmax - xmin), (p.imag - ymin) / (ymax - ymin)
        request = {
            "region": [max(0, u - 1e-6), min(1, u + 1e-6), max(0, v - 1e-6), min(1, v + 1e-6)]
        }
        if scene_path:
            request["sceneFile"] = scene_path
        output = json.loads(
            subprocess.check_output(
                [
                    "node",
                    "scripts/probe-light.mjs",
                    "print-paper",
                    "0",
                    "0",
                    "back",
                    "24",
                    str(paths),
                    "{}",
                    json.dumps(request),
                ],
                text=True,
            )
        )
        return {k: output[k] for k in ("paths", "region", "reference", "standardError")}

    with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as fixture:
        fixture.write(scene)
        fixture.flush()
        pair = [trace(p, 131072, fixture.name) for p in probes]
    fine = np.asarray(references[-1]["lamp_paper_rgb"])
    refinement = abs(fine - np.asarray(references[0]["lamp_paper_rgb"]))
    # On this unlit paper side |grad K|/K <= 2/h. The ray tracer observes
    # a tiny patch whereas the deterministic reference reads the named point.
    patch_variation = np.expm1(2 * np.hypot(xmax - xmin, ymax - ymin) * 1e-6 / h)
    for rgb, change, measurement in zip(fine, refinement, pair):
        allowance = (
            5 * np.asarray(measurement["standardError"])
            + change
            + wall_error
            + rgb * patch_variation
        )
        assert np.all(abs(np.array(measurement["reference"]) - rgb) < allowance)
    return {"isolated_pair": pair, "full_room_centre_at_24_degrees": trace(probes[0], 65536)}


def main():
    paper, wall, h, paper_rgb, wall_rgb, lamp, power = room()
    a = sum(paper) / 4
    checks = []
    for p, q, aperture in [
        (a, a, wall),
        (a, a + 0.01 + 0.02j, wall),
        (paper[0], paper[2], wall),
        (a, a + 0.45 - 0.29j, wall),
        (a, a + 0.4, wall),
        (a, a + 0.32 - 0.45j, [v + 3.75 for v in wall]),
        (a, a + 0.32 - 0.45j, [v + 4.5 for v in wall]),
    ]:
        direct = float(wall_eliminated(p, q, aperture, h))
        reference = area_check(p, q, aperture, h, 28)
        assert np.isclose(direct, reference, rtol=2e-10, atol=1e-16), (p, q, direct, reference)
        checks.append(
            {
                "source": [p.real, p.imag],
                "receiver": [q.real, q.imag],
                "value": direct,
                "reference": reference,
                "relative_error": abs(direct / reference - 1),
            }
        )
    with mp.workdps(58):
        close_a = mp.mpc(".25", "1.94")
        close_b = close_a + mp.mpf("1e-18") * (1 + 1j)
        close = float(wall_eliminated(close_a, close_b, wall, h))
        diagonal = float(wall_eliminated(close_a, close_a, wall, h))
        assert abs(close / diagonal - 1) < 1e-14
    boundary_checks = []
    for xmin, xmax, ymin, ymax in (
        (-1.25, 1.25, -1.0, 1.0),
        (-1.0, 1.25, 0.0, 1.0),
        (-1.0, 1.25, -0.3, 2.5),
        (-1.0, 1.25 + 0.00001, -0.3, 2.5),
        (-1.0, 1.25 - 0.00001, -0.3, 2.5),
    ):
        w = [complex(xmin, ymin), complex(xmax, ymin), complex(xmax, ymax), complex(xmin, ymax)]
        direct = float(wall_eliminated(-0.75, 0.75, w, 1.0))
        other = area_check(-0.75, 0.75, w, 1.0, 28)
        assert abs(direct - other) < 2e-13, (direct, other, w)
        boundary_checks.append(
            {
                "bounds": [xmin, xmax, ymin, ymax],
                "value": direct,
                "absolute_error": abs(direct - other),
            }
        )
    gains = np.asarray(paper_rgb) * np.asarray(wall_rgb)
    probes = [a, paper[0] + 0.03 + 0.03j, (paper[1] + paper[2]) / 2, paper[2]]
    references = [
        continuum_reference(paper, wall, h, paper_rgb, wall_rgb, probes, step, lamp, power)
        for step in (0.01, 0.005)
    ]
    paths = path_reference(paper, wall, h, gains, probes, 262144, 713200, lamp, power)
    bound = tail_bound(paper, wall, h, gains)
    limits = np.asarray(bound["settled_bound_per_unit_forcing"])
    fine = np.asarray(references[-1]["paper_rgb"])
    difference = abs(np.asarray(references[0]["paper_rgb"]) - fine)
    for i, entry in enumerate(paths["probes"]):
        discrepancy = abs(fine[i] - entry["paper_rgb"])
        assert np.all(discrepancy < 5 * np.asarray(entry["std_error"]) + difference[i] + limits)
        lamp_fine = np.asarray(references[-1]["lamp_paper_rgb"])[i]
        lamp_change = abs(lamp_fine - np.asarray(references[0]["lamp_paper_rgb"])[i])
        assert np.all(
            abs(lamp_fine - entry["lamp_paper_rgb"])
            < 5 * np.asarray(entry["lamp_std_error"])
            + lamp_change
            + limits * gains * power / lamp[2] ** 2
        )
    l, r, B, T = bbox(wall)
    endpoint = a + 0.4 - 0.2j
    derivative = moving_side_derivative(a, endpoint, r, B, T, h)

    def at(width):
        points = [complex(l, B), complex(width, B), complex(width, T), complex(l, T)]
        return wall_eliminated(a, endpoint, points, h)

    step = mp.mpf(".0005")
    derivative_check = (at(r + step) - at(r - step)) / (2 * step)
    assert abs(derivative_check / derivative - 1) < mp.mpf(".000001")
    assert all(abs(e["relative_discrepancy"]) < 2e-5 for e in references[-1]["lamp_energy"])
    nodes, weights = np.polynomial.legendre.leggauss(32)
    z = r + 1j * ((B + T) / 2 + nodes * (T - B) / 2)
    edge_reference = (
        (T - B)
        / 2
        * np.sum(
            weights
            * (h * h / np.pi) ** 2
            / ((abs(z - a) ** 2 + h * h) * (abs(z - endpoint) ** 2 + h * h)) ** 2
        )
    )
    assert abs(float(derivative) / edge_reference - 1) < 1e-12
    reciprocal = float(
        wall_eliminated(a, endpoint, wall, h) - wall_eliminated(endpoint, a, wall, h)
    )
    assert abs(reciprocal) < 1e-19
    certificate = commutation_certificate(paper, wall, h)
    result = {
        "scope": "Isolated clear, finite parallel pair. Unit paper forcing and the room point lamp with the paper's actual shadow tested separately. Other room surfaces omitted.",
        "gap_m": h,
        "gains": gains.tolist(),
        "finite_schur": checks,
        "near_coincident_relative_difference": abs(close / diagonal - 1),
        "current_pose_checks": pose_checks(a, a + 0.45 - 0.29j, wall, h),
        "contour_crossings": boundary_checks,
        "wall_tail": bound,
        "edge_derivative": {
            "value": float(derivative),
            "analytic_kernel_central_difference": float(derivative_check),
            "independent_edge_integral": float(edge_reference),
        },
        "reciprocity_difference": reciprocal,
        "commutation": certificate,
        "reference_points": [[p.real, p.imag] for p in probes],
        "infinite_paper_and_wall": (1 / (1 - gains)).tolist(),
        "finite_paper_infinite_wall_references": references,
        "finite_pair_path_reference": paths,
        "repository_path_tracer": existing_path_check(
            paper, probes, references, h, limits * gains * power / lamp[2] ** 2
        ),
        "straight_edge": edge_equilibrium(gains, h, 262144, 970245),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    mp.mp.dps = 42
    main()
