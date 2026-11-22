"""Continuous four-edge Fourier-moment fixture for TRANSPORT.md, outside the renderer.

Run from the project root with single-thread BLAS and
    uv run --with scipy --with numpy research/lighting/cavity-fourier-minors.py
Only physical_reference samples an illumination field or uses a linear solve.
"""

import itertools
from math import ceil, factorial
from time import perf_counter

import numpy as np
from scipy.linalg import solve
from scipy.special import kv, roots_genlaguerre, roots_legendre

PAPER = (0.0, 2.4, -0.7, 0.9)
WALL = (-0.45, 2.77, -1.1, 1.45)
PAPER_RED, WALL_RED = 0.92, 0.82
GAIN = PAPER_RED * WALL_RED
PROBES = np.array([[0.19, -0.64], [1.35, 0.38], [2.38, 0.88]])
WALL_PROBES = np.array([[0.15, -0.66], [2.62, 1.24]])
# A real, strictly positive, spatially varying supplied wall radiance.
SOURCE = [
    (1.0, (0, 0)),
    (0.125, (1, -2)),
    (0.125, (-1, 2)),
    (-0.0625j, (2, 1)),
    (0.0625j, (-2, -1)),
]


def gauss(lo, hi, count):
    node, weight = roots_legendre(count)
    return (lo + hi + (hi - lo) * node) / 2, (hi - lo) * weight / 2


def rectangle_moment(rect, kx, ky):
    """Integral of exp(i k dot x), with the limit at zero included."""
    x0, x1, y0, y1 = rect
    return (
        (x1 - x0)
        * (y1 - y0)
        * np.exp(0.5j * ((x0 + x1) * kx + (y0 + y1) * ky))
        * np.sinc((x1 - x0) * kx / (2 * np.pi))
        * np.sinc((y1 - y0) * ky / (2 * np.pi))
    )


UNIT = [(1.0, (0, 0))]


def authored_values(points, terms):
    return sum(c * np.exp(1j * (points @ k)) for c, k in terms).real


def material_laws(varying):
    if not varying:
        return (PAPER, UNIT), (WALL, UNIT), 0.0
    # The paper still emits on the black portion x < .6.
    paper = (
        (0.6, *PAPER[1:]),
        [(0.68, (0, 0)), (0.11, (0.8, -0.35)), (0.11, (-0.8, 0.35))],
    )
    wall = (WALL, [(0.72, (0, 0)), (-0.09j, (0.5, 1.1)), (0.09j, (-0.5, -1.1))])
    return paper, wall, 0.08


def weighted_moment(law, kx, ky):
    rect, terms = law
    return sum(c * rectangle_moment(rect, kx + v[0], ky + v[1]) for c, v in terms)


def albedo(law, points):
    (x0, x1, y0, y1), terms = law
    x, y = points.T
    return authored_values(points, terms) * (
        (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)
    )


def optical_frequencies(order):
    bands = [0.0, 0.6, 2.0, 5.0, 10.0, 17.0, 26.0]
    frequencies, weights = [], []
    for lo, hi in itertools.pairwise(bands):
        radii, radial_weights = gauss(lo, hi, order)
        for r, dr in zip(radii, radial_weights):
            count = 2 * ceil((3.9 * r + 2 * order + 4) / 2)
            angle = 2 * np.pi * np.arange(count) / count
            frequencies.extend(r * np.c_[np.cos(angle), np.sin(angle)])
            weights.extend([dr * r * (r * kv(1, r)) / (2 * np.pi * count)] * count)
    return np.array(frequencies), np.sqrt(weights)


def gram(law, frequency, weight):
    # Build one row at a time to avoid repeated temporary N-by-N complex arrays.
    result = np.empty((len(weight), len(weight)), complex)
    for i, (kx, ky) in enumerate(frequency):
        result[i] = (
            weight[i]
            * weight
            * weighted_moment(law, frequency[:, 0] - kx, frequency[:, 1] - ky)
        )
    return result


def tilted_transfer(k, weight, density, paper_law, emission):
    """Prepare a third tilted collector from the paper's true clipped Fourier moment."""
    slope, intercept = 0.3, -0.18
    x0, x1, y0, y1 = 2.7, 3.5, -0.2, 0.7
    clip = (0.6, PAPER[1], *PAPER[2:])
    clipped_material = ((max(0.6, paper_law[0][0]), *paper_law[0][1:]), paper_law[1])
    # This paper subregion is the exact horizon cut for every collector point.
    source_moment = emission * rectangle_moment(clip, -k[:, 0], -k[:, 1])
    weighted_density = weight * density
    for i, (kx, ky) in enumerate(k):
        source_moment[i] += (
            weighted_moment(clipped_material, k[:, 0] - kx, k[:, 1] - ky)
            @ weighted_density
        )
    r = np.linalg.norm(k, axis=1)
    fourier_weight = weight**2 / (r * kv(1, r))
    outgoing = fourier_weight * source_moment
    normal_scale = np.sqrt(1 + slope**2)
    nx, nz = slope / normal_scale, -1 / normal_scale
    h0 = intercept + slope * x0
    source_point = np.array([3.14, 0.21])
    height = intercept + slope * source_point[0]
    point_phase = np.exp(1j * (k @ source_point))

    def interval_factors(z):
        value, first = np.ones_like(z), np.full_like(z, 0.5)
        safe = abs(z) > 0.015
        value[safe] = np.expm1(z[safe]) / z[safe]
        first[safe] = (np.exp(z[safe]) * (z[safe] - 1) + 1) / z[safe] ** 2
        small = z[~safe]
        for n in range(1, 7):
            value[~safe] += small**n / (factorial(n) * (n + 1))
            first[~safe] += small**n / (factorial(n) * (n + 2))
        return value, first

    point, area = 0j, 0j
    tangent = (y1 - y0) * interval_factors(1j * (y1 - y0) * k[:, 1])[0]
    start_phase = np.exp(1j * (k[:, 0] * x0 + k[:, 1] * y0))
    for lo, hi in itertools.pairwise([0.0, 0.025, 0.2, 1.0, 4.0, 12.0, 28.0, 60.0]):
        sv, sw = gauss(lo, hi, 12)
        for sigma, quadrature in zip(sv, sw):
            omega = np.hypot(r, sigma)
            optical = 0.65 * quadrature * outgoing * (-nz + 1j * nx * k[:, 0] / omega)
            point += optical @ (height * point_phase * np.exp(-height * omega))
            z = (1j * k[:, 0] - slope * omega) * (x1 - x0)
            value, first = interval_factors(z)
            moment = (h0 * value + slope * (x1 - x0) * first) * (x1 - x0) * tangent
            area += optical @ (
                normal_scale * start_phase * np.exp(-h0 * omega) * moment
            )
    return [point.real, area.real]


def third_feedback(
    k, weight, coefficients, bulk, paper_gram, wall_gram, action, initial
):
    """Settle a third physical face by a second, source-independent scalar determinant."""
    q3 = PAPER_RED * 0.65
    clip = (0.6, PAPER[1], *PAPER[2:])
    clipped = gram((clip, UNIT), k, weight)
    # G_pair = I + U H U*. Construct H from the already prepared first determinant.
    rhs = GAIN * wall_gram
    term = rhs.copy()
    total = rhs.copy()
    for dj in coefficients[1:]:
        term = dj * rhs - action @ term
        total += term
    total /= sum(coefficients)
    response = total + bulk[:, None] * (paper_gram @ total)
    lift = response @ clipped
    port = clipped + clipped @ lift
    slope, intercept = 0.3, -0.18
    x0, x1, y0, y1 = 2.7, 3.5, -0.2, 0.7
    scale = np.hypot(1.0, slope)
    length = np.linalg.norm(k, axis=1)
    multiplier = length * kv(1, length)

    def normal_profiles(x):
        height = intercept + slope * x[:, None]
        radius = height * length
        amplitude = (
            radius * kv(1, radius) + 1j * height * slope * k[:, 0] * kv(0, radius)
        ) / scale
        return np.exp(1j * x[:, None] * k[:, 0]) * amplitude * (weight / multiplier)

    # Known mode products integrated in scalar height only; the tangent integral
    # is an exact end-point difference. No third-face radiance samples occur.
    x, wx = gauss(x0, x1, 32)
    profiles = normal_profiles(x)
    gram3 = profiles.conj().T @ ((wx * scale)[:, None] * profiles)
    for j, ky in enumerate(k[:, 1]):
        diff = k[:, 1] - ky
        gram3[j] *= (
            (y1 - y0)
            * np.exp(0.5j * (y0 + y1) * diff)
            * np.sinc((y1 - y0) * diff / (2 * np.pi))
        )
    feedback = q3 * (port @ gram3)
    drive = 0.65 * (clipped @ initial)
    term, total = drive.copy(), drive.copy()
    powers = feedback.copy()
    traces, d = [0.0], [1.0]
    for n in range(1, 5):
        traces.append(np.trace(powers))
        d.append(
            sum((-1) ** (j - 1) * traces[j] * d[n - j] for j in range(1, n + 1)) / n
        )
        term = d[n] * drive - feedback @ term
        total += (-1) ** n * term
        if n < 4:
            powers = powers @ feedback
    third = total / sum((-1) ** j * val for j, val in enumerate(d))
    restricted = PAPER_RED * (gram3 @ third)
    paper = initial + lift @ restricted
    wall = WALL_RED * (paper_gram @ paper + clipped @ restricted)
    point = normal_profiles(np.array([3.14]))[0] * np.exp(1j * 0.21 * k[:, 1])
    region = (
        (wx @ profiles)
        * scale
        * (y1 - y0)
        * np.exp(0.5j * (y1 + y0) * k[:, 1])
        * np.sinc((y1 - y0) * k[:, 1] / (2 * np.pi))
    )
    third_values = np.real([point @ third, region @ third])
    print(
        "tilted feedback first coefficient",
        d[1].real,
        "return change at third probes",
        third_values - np.real([point @ drive, region @ drive]),
    )
    return paper, restricted, wall, third_values


def spectral_field(order=5, degree=6, varying=False, tilted=False, feedback=False):
    start = perf_counter()
    k, weight = optical_frequencies(order)
    radius = np.linalg.norm(k, axis=1)
    m = radius * kv(1, radius)
    bulk = GAIN * m / (1 - GAIN * m**2)
    paper_law, wall_law, emission = material_laws(varying)
    paper_gram = gram(paper_law, k, weight)
    wall_gram = gram(wall_law, k, weight)
    finite = GAIN * wall_gram
    # E = U [D - F - F G_P D] U*, F here is the coefficient matrix.
    discrepancy = -finite - (finite @ paper_gram) * bulk
    discrepancy[np.diag_indices_from(discrepancy)] += bulk
    action = discrepancy @ paper_gram
    drive = (
        PAPER_RED
        * weight
        * sum(
            c * rectangle_moment(WALL, freq[0] - k[:, 0], freq[1] - k[:, 1])
            for c, freq in SOURCE
        )
    )
    paper_emission = emission * weight * rectangle_moment(PAPER, -k[:, 0], -k[:, 1])
    drive += GAIN * (wall_gram @ paper_emission)
    power = action.copy()
    traces, coefficients = [0.0], [1.0]
    term = drive.copy()
    numerator = drive.copy()
    for j in range(1, degree + 1):
        traces.append(np.trace(power))
        coefficients.append(
            sum(
                (-1) ** (l - 1) * traces[l] * coefficients[j - l]
                for l in range(1, j + 1)
            )
            / j
        )
        term = coefficients[j] * drive - action @ term
        numerator += term
        if j < degree:
            power = power @ action
    incident = numerator / sum(coefficients)
    outgoing = incident + bulk * (paper_gram @ incident)
    wall_density = WALL_RED * (paper_emission + paper_gram @ outgoing)

    restricted = np.zeros_like(outgoing)
    restricted_law = ((0.6, PAPER[1], *PAPER[2:]), UNIT)
    if feedback:
        if varying:
            raise ValueError("This three-face fixture uses constant materials.")
        outgoing, restricted, wall_density, third_values = third_feedback(
            k, weight, coefficients, bulk, paper_gram, wall_gram, action, outgoing
        )

    # The *same* prepared density supplies another surface and the camera.
    def synthesis(points, density):
        return ((np.exp(1j * (points @ k.T)) * weight) @ density).real

    camera_node, camera_weight = roots_genlaguerre(24, 2)

    # Integral over the whole tilted image, Jacobian 1/(1 + .15*x)^3.
    def image_moment(law, kx, ky):
        return sum(
            0.5 * a * weighted_moment(law, kx + 0.15j * t, ky)
            for t, a in zip(camera_node, camera_weight)
        )

    area = rectangle_moment(PAPER, 0.0, 0.0)
    values = np.r_[
        emission + albedo(paper_law, PROBES) * synthesis(PROBES, outgoing),
        authored_values(WALL_PROBES, SOURCE)
        + albedo(wall_law, WALL_PROBES) * synthesis(WALL_PROBES, wall_density),
        emission * area
        + (weight * weighted_moment(paper_law, k[:, 0], k[:, 1])) @ outgoing,
        emission * image_moment((PAPER, UNIT), 0.0, 0.0)
        + (weight * image_moment(paper_law, k[:, 0], k[:, 1])) @ outgoing,
    ].real
    if feedback:
        values[:3] += albedo(restricted_law, PROBES) * synthesis(PROBES, restricted)
        values[5] += np.real(
            (weight * weighted_moment(restricted_law, k[:, 0], k[:, 1])) @ restricted
        )
        values[6] += np.real(
            (weight * image_moment(restricted_law, k[:, 0], k[:, 1])) @ restricted
        )
        values = np.r_[values, third_values]
    elif tilted:
        values = np.r_[
            values, tilted_transfer(k, weight, outgoing, paper_law, emission)
        ]
    return values, coefficients[1].real, len(k), perf_counter() - start


def physical_reference(n=26, varying=False, tilted=False, feedback=False):
    def surface(rect, count):
        x, wx = gauss(*rect[:2], count)
        y, wy = gauss(*rect[2:], count)
        X, Y = np.meshgrid(x, y, indexing="ij")
        return np.c_[X.ravel(), Y.ravel()], np.outer(wx, wy).ravel()

    def transfer(x, y):
        diff = x[:, None, :] - y[None, :, :]
        return 1 / (np.pi * (1 + np.sum(diff**2, axis=2)) ** 2)

    paper_law, wall_law, emission = material_laws(varying)
    if varying or tilted or feedback:
        left, wl = surface((PAPER[0], 0.6, *PAPER[2:]), n)
        right, wr = surface((0.6, *PAPER[1:]), n)
        p, wp = np.concatenate([left, right]), np.r_[wl, wr]
    else:
        p, wp = surface(PAPER, n)
    w, ww = surface(WALL, n + 4)
    paper_gain, wall_gain = albedo(paper_law, p), albedo(wall_law, w)
    kernel = transfer(p, w)
    exchange = kernel * np.sqrt((wp * paper_gain)[:, None] * (ww * wall_gain)[None, :])
    lamp = authored_values(w, SOURCE)
    wall_from_emission = WALL_RED * wall_gain * (kernel.T @ (wp * emission))
    source = PAPER_RED * (kernel @ (ww * (lamp + wall_from_emission)))
    root = np.sqrt(wp * paper_gain)
    system = np.eye(len(p)) - GAIN * exchange @ exchange.T

    def tilted_kernel(probes, paper_points):
        radial = probes[:, None, :] - paper_points[None, :, :]
        height = -0.18 + 0.3 * probes[:, 0, None]
        facing = np.maximum(height - 0.3 * radial[:, :, 0], 0) / np.sqrt(1 + 0.3**2)
        return (height * facing) / (np.pi * (height**2 + (radial**2).sum(axis=2)) ** 2)

    if feedback:
        region, weights = surface((2.7, 3.5, -0.2, 0.7), n)
        weights *= np.sqrt(1 + 0.3**2)
        link = tilted_kernel(region, p) * np.sqrt(weights[:, None] * wp[None, :])
        system -= PAPER_RED * 0.65 * (link.T @ link)
    diffuse = solve(system, root * source, assume_a="pos")
    radiance = emission + diffuse * np.sqrt(paper_gain / wp)
    wall = lamp + WALL_RED * wall_gain * (kernel.T @ (wp * radiance))
    values = np.r_[
        emission
        + PAPER_RED * albedo(paper_law, PROBES) * (transfer(PROBES, w) @ (ww * wall)),
        authored_values(WALL_PROBES, SOURCE)
        + WALL_RED
        * albedo(wall_law, WALL_PROBES)
        * (transfer(WALL_PROBES, p) @ (wp * radiance)),
        wp @ radiance,
        (wp / (1 + 0.15 * p[:, 0]) ** 3) @ radiance,
    ]
    if feedback:
        third_values = 0.65 * tilted_kernel(region, p) @ (wp * radiance)
        values[:3] += (
            PAPER_RED * tilted_kernel(region, PROBES).T @ (weights * third_values)
        )
        values = np.r_[
            values,
            0.65 * tilted_kernel(np.array([[3.14, 0.21]]), p) @ (wp * radiance),
            weights @ third_values,
        ]
    elif tilted:

        def original_leg(probes):
            radial = probes[:, None, :] - p[None, :, :]
            height = -0.18 + 0.3 * probes[:, 0, None]
            facing = np.maximum(height - 0.3 * radial[:, :, 0], 0) / np.sqrt(1 + 0.3**2)
            return (
                0.65
                / np.pi
                * (height * facing / (height**2 + (radial**2).sum(axis=2)) ** 2)
                @ (wp * radiance)
            )

        region, weights = surface((2.7, 3.5, -0.2, 0.7), n)
        values = np.r_[
            values,
            original_leg(np.array([[3.14, 0.21]])),
            np.sqrt(1 + 0.3**2) * weights @ original_leg(region),
        ]
    return values


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, default=5)
    parser.add_argument("--varying-material", action="store_true")
    parser.add_argument("--tilted-receiver", action="store_true")
    parser.add_argument("--third-feedback", action="store_true")
    args = parser.parse_args()
    values, first, count, elapsed = spectral_field(
        args.order,
        varying=args.varying_material,
        tilted=args.tilted_receiver,
        feedback=args.third_feedback,
    )
    oracle = physical_reference(
        varying=args.varying_material,
        tilted=args.tilted_receiver,
        feedback=args.third_feedback,
    )
    np.set_printoptions(precision=10)
    print("frequencies", count, "first exterior coefficient", first, "seconds", elapsed)
    print("spectral paper, wall, area, tilted camera", values)
    print("physical reference", oracle)
    print("maximum absolute difference", np.max(np.abs(values - oracle)))
