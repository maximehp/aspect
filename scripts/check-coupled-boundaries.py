"""Finite paper boundary identities and independent equilibrium checks, outside play.

Run from the repository root with NumPy, SciPy and mpmath. JSON goes to stdout.
Only the verification routines sample paths or discretize a surface.
"""

import json
import runpy
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.fft import irfft2, next_fast_len, rfft2
from scipy.sparse.linalg import LinearOperator, cg
from scipy.special import ellipk, k1, ndtr

previous = runpy.run_path(Path(__file__).with_name("check-finite-cavity.py"))
bbox = previous["bbox"]
bulk_values = previous["bulk_values"]


def multiplier(s):
    return 1.0 if s == 0 else s * k1(s)


def corner_bounds(widths, gap, gain, wall_error):
    # Conditional independence given the same flight variances in both axes.
    quadrant_lower = 2 / np.pi * ellipk(gain)
    quadrant_upper = (1 + 1 / np.sqrt(1 - gain)) / 2
    remote_sides = 0.0
    for width in widths:
        hyp = np.hypot(width, gap)
        tail = gap**2 / (hyp * (hyp + width))
        truncated_variance = gap**2 * (np.arcsinh(width / gap) - width / hyp)
        remote_sides += tail + truncated_variance / width**2
    remote_sides *= gain / (2 * (1 - gain) ** 2)
    return {
        "quadrant_lower": quadrant_lower,
        "upper": quadrant_upper,
        "remote_side_allowance": remote_sides,
        "finite_wall_allowance": wall_error,
        "finite_lower": max(1.0, quadrant_lower - remote_sides - wall_error),
    }


def measurements(values):
    return {
        "mean": float(np.mean(values)),
        "se": float(np.std(values, ddof=1) / np.sqrt(len(values))),
    }


def verification_paths(point, rect, wall, gap, gain, seed, count, half_plane=False):
    # Geometric stopping verifies the complete equilibrium, including the identity.
    rng = np.random.default_rng(seed)
    remaining = rng.geometric(1 - gain, count) - 1
    x = np.full(count, point.real)
    y = np.full(count, point.imag)
    wall_ok = np.ones(count, dtype=bool)
    violations = np.zeros(count, dtype=np.uint8)
    a, b, c, d = rect
    for step in range(remaining.max()):
        live = np.flatnonzero(remaining > step)
        for leg in range(2):
            uniform = rng.random(len(live))
            length = gap * np.sqrt(uniform / (1 - uniform))
            angle = rng.uniform(0, 2 * np.pi, len(live))
            x[live] += length * np.cos(angle)
            y[live] += length * np.sin(angle)
            xx, yy = x[live], y[live]
            if leg == 0 and not half_plane:
                wall_ok[live] &= (
                    (wall[0] <= xx)
                    & (xx <= wall[1])
                    & (wall[2] <= yy)
                    & (yy <= wall[3])
                )
            if leg == 1:
                violations[live] |= (xx > b).astype(np.uint8) << 1
                if not half_plane:
                    violations[live] |= (
                        (xx < a).astype(np.uint8)
                        | ((yy < c).astype(np.uint8) << 2)
                        | ((yy > d).astype(np.uint8) << 3)
                    )
    hits = np.array([i.bit_count() for i in range(16)])[violations]
    opposite = (violations == 3) | (violations == 12)
    scale = wall_ok / (1 - gain)
    fields = {
        "constant": np.ones(count),
        "tangent_cos": np.cos((y - point.imag) / gap),
        "normal_cos": np.cos((x - point.real) / gap),
        "pattern": pattern(x, y, rect, gap),
    }
    result = {}
    for name, f in fields.items():
        weights = scale * f
        actual = measurements(weights * (hits == 0))
        correction = weights * np.maximum(hits - 1, 0)
        result[name] = {
            "actual": actual,
            "independent_side_prediction": measurements(weights * (1 - hits)),
            "missing_joint_term": measurements(correction),
            "exactly_two_adjacent": measurements(
                correction * ((hits == 2) & ~opposite)
            ),
            "exactly_two_opposite": measurements(correction * opposite),
            "three_or_four": measurements(correction * (hits >= 3)),
        }
    return result


def pattern(x, y, rect, gap):
    # The same nonnegative source on the whole plane for every subset of sides.
    return 1 + 0.8 * np.cos((0.6 * (x - rect[1]) + 0.8 * (y - rect[3])) / gap + 0.4)


def finite_reference(rect, gap, gain, positions, step):
    """Independent finite-paper quadrature. The infinite-wall error is bounded separately."""
    a, b, c, d = rect
    nx, ny = round((b - a) / step), round((d - c) / step)
    sx, sy = (b - a) / nx, (d - c) / ny
    x = a + (np.arange(nx)[:, None] + 0.5) * sx
    y = c + (np.arange(ny) + 0.5) * sy
    shape = (next_fast_len(2 * nx), next_fast_len(2 * ny))
    dx, dy = (
        np.minimum(np.arange(n), n - np.arange(n)) * ds
        for n, ds in zip(shape, (sx, sy))
    )
    kernel = rfft2(bulk_values(np.hypot(dx[:, None], dy), gap) * sx * sy)

    def system(v):
        conv = irfft2(kernel * rfft2(v.reshape(nx, ny), s=shape), s=shape)
        return v - gain * conv[:nx, :ny].ravel()

    op = LinearOperator((nx * ny, nx * ny), matvec=system, dtype=float)
    edge = positions["right_edge"]
    inputs = {
        "constant": (1.0, lambda p: 1.0),
        "pattern": (
            pattern(x, y, rect, gap),
            lambda p: pattern(p.real, p.imag, rect, gap),
        ),
        "tangent_cos": (
            np.cos((y - edge.imag) / gap),
            lambda p: np.cos((p.imag - edge.imag) / gap),
        ),
        "normal_cos": (
            np.cos((x - edge.real) / gap),
            lambda p: np.cos((p.real - edge.real) / gap),
        ),
    }
    answer = {name: {} for name in positions}
    for field, (f, at) in inputs.items():
        rhs = np.broadcast_to(f, (nx, ny)).ravel()
        sol, info = cg(op, rhs, rtol=1e-12)
        if info:
            raise ArithmeticError(f"CG status {info} for {field}")
        for name, p in positions.items():
            if field.endswith("cos") and name != "right_edge":
                continue
            row = bulk_values(np.hypot(x - p.real, y - p.imag), gap) * sx * sy
            answer[name][field] = at(p) + gain * (row.ravel() @ sol)
    return answer


def logarithm_check(q, count, seed):
    # Positive normalized kernel of -log(I-qB), sampled solely to check its symbol.
    rng = np.random.default_rng(seed)
    n = rng.logseries(q, count)
    tau = np.zeros(count)
    for i in range(n.max()):
        idx = np.flatnonzero(n > i)
        tau[idx] += np.sum(0.5 / rng.exponential(size=(2, len(idx))), axis=0)
    xy = rng.normal(size=(2, count)) * np.sqrt(tau)
    mixed = measurements(np.signbit(xy[0]) != np.signbit(xy[1]))
    freq = np.array([0.5, 0.75])
    spectral = measurements(np.cos(freq @ xy))
    mass = -np.log1p(-q)
    exact = -np.log1p(-q * multiplier(np.linalg.norm(freq)) ** 2) / mass
    for obs, target in ((mixed, 0.5), (spectral, exact)):
        assert abs(obs["mean"] - target) < 5 * obs["se"]
    return {
        "total_log_mass": mass,
        "mixed_quadrant_log_mass": mass / 2,
        "mixed_fraction_check": mixed,
        "characteristic_check": spectral,
        "characteristic_exact": exact,
        "dimensionless_frequency": freq.tolist(),
    }


def bridge_check():
    # On a finite interval a single intermediate Gaussian landing can be integrated.
    from scipy.integrate import quad
    from scipy.stats import norm

    a, b, x, y = 0.0, 1.0, 0.05, 0.7

    def product(s, t):
        var = s * t / (s + t)
        mean = (t * x + s * y) / (s + t)
        endpoint = norm.pdf(y - x, scale=np.sqrt(s + t)) * (
            ndtr((b - mean) / np.sqrt(var)) - ndtr((a - mean) / np.sqrt(var))
        )
        area = quad(
            lambda z: (
                norm.pdf(z - x, scale=np.sqrt(s)) * norm.pdf(y - z, scale=np.sqrt(t))
            ),
            a,
            b,
        )[0]
        assert abs(area - endpoint) < 1e-13
        return {
            "first_variance": s,
            "second_variance": t,
            "endpoint": endpoint,
            "quadrature": area,
        }

    st, ts = product(0.01, 0.25), product(0.25, 0.01)
    defect = st["endpoint"] - ts["endpoint"]
    assert abs(defect) > 0.02
    return {
        "interval": [a, b],
        "x": x,
        "y": y,
        "forward": st,
        "reverse": ts,
        "commutator": defect,
    }


def finite_green_singularity(point, paper, wall, h, rp, rw):
    """Certified optical branch of the full finite-pair reflected point response.

    The bulk here is explicit. The exterior correction is bounded uniformly,
    without forming the finite inverse. Complex coordinates are an analytic test.
    """
    q = rp * rw

    def margin(rect):
        a, b, c, d = rect
        return min(point.real - a, b - point.real, point.imag - c, d - point.imag)

    dp, dw = margin(paper), margin(wall)
    if min(dp, dw) <= 2 * h:
        raise ValueError("the continuation requires an interior probe")
    alpha = 0.85

    def smooth_bound(j):
        # m(s) <= exp(-alpha*s)/(1-alpha^2), by completing the square.
        return 1 / (
            (1 - alpha**2) ** j * (j * alpha - 2) ** 2 * 2 * np.pi * h * h * (1 - q)
        )

    c4 = q**2 * smooth_bound(4)
    c3 = q * smooth_bound(3)
    exterior_bulk = float(previous["planar_kernel"](mp.sqrt(dp * dp - 4 * h * h), h))
    exterior_one_leg = h * h / (np.pi * (dw * dw - 3 * h * h) ** 2)
    # Whole-space resolvent tails and the two exterior forcing masses.
    bound = (
        c4
        + q / (1 - q) * (q * exterior_bulk + c4)
        + rw / (1 - q) * rp * (exterior_one_leg + c3)
    )
    with mp.workdps(55):
        hh = mp.mpf(h)
        limit = q * 3 * hh**3 / 32
        values = []
        for distance in ("1.95", "1.995", "1.9995", "1.99995"):
            b = mp.mpf(distance) * hh
            delta = hh**2 - b * b / 4
            bulk = previous["planar_kernel"](1j * b, hh).real
            # t = 1/2 + sqrt(delta)/b * tan(theta) in the Feynman integral.
            endpoint = mp.atan(b / (2 * mp.sqrt(delta)))

            scale = mp.sqrt(delta) / b

            def density(theta, scale=scale):
                offset = scale * mp.tan(theta)
                return (mp.mpf(1) / 4 - offset**2) * mp.cos(theta) ** 4

            reference = 4 * hh**4 / (mp.pi * b) * mp.quad(density, [0, endpoint])
            assert abs(reference / (delta ** mp.mpf("2.5") * bulk) - 1) < mp.mpf(
                "1e-45"
            )
            ratio = delta ** mp.mpf("2.5") * q * bulk / limit
            radius = delta ** mp.mpf("2.5") * bound / limit
            values.append(
                {
                    "imaginary_displacement_over_gap": float(b / hh),
                    "bulk_scaled_ratio": float(ratio),
                    "finite_settled_ratio_error_from_bulk_bound": float(radius),
                }
            )
        assert abs(float(ratio) - 1) + float(radius) < 0.0001
    return {
        "paper_margin_m": dp,
        "wall_margin_m": dw,
        "leading_coefficient": float(limit),
        "uniform_unscaled_remainder_bound": bound,
        "continuation_checks": values,
    }


def exterior_return_check(paper, wall, h, q, count, seed):
    """Test the compression of the plane inverse on three finite, disjoint emitters."""
    from scipy.integrate import quad
    from scipy.special import j0, j1

    a, b, c, d = paper
    radius = 2 * h
    centers = b - radius + 1j * ((c + d) / 2 + radius * np.array([-2.2, 0, 2.2]))
    assert (
        centers.real.min() - radius >= a
        and centers.imag.min() - radius >= c
        and centers.imag.max() + radius <= d
    )
    plane, finite, defect, errors = (np.zeros((3, 3)) for _ in range(4))
    for row, center in enumerate(centers):
        rng = np.random.default_rng(seed + row)
        x = center + radius * np.sqrt(rng.random(count)) * np.exp(
            2j * np.pi * rng.random(count)
        )
        n = rng.geometric(1 - q, count) - 1
        survived = np.ones(count, dtype=bool)
        for step in range(n.max()):
            live = np.flatnonzero(n > step)
            for rect in (wall, paper):
                r = rng.random(len(live))
                x[live] += (
                    h
                    * np.sqrt(r / (1 - r))
                    * np.exp(2j * np.pi * rng.random(len(live)))
                )
                z = x[live]
                survived[live] &= (
                    (z.real >= rect[0])
                    & (z.real <= rect[1])
                    & (z.imag >= rect[2])
                    & (z.imag <= rect[3])
                )
        for col, target in enumerate(centers):
            distance = abs(center - target)

            def integrand(s, separation=distance / radius):
                m = multiplier(h / radius * s)
                return (
                    2 * j1(s) ** 2 / s * j0(s * separation) * q * m**2 / (1 - q * m**2)
                    if s
                    else 0.0
                )

            # The identity is exact for these disjoint disc indicators.
            plane[row, col] = (
                int(row == col) + quad(integrand, 0, np.inf, epsabs=2e-11, limit=300)[0]
            )
            terminal = (abs(x - target) <= radius) / (1 - q)
            finite[row, col] = (terminal * survived).mean()
            lost = measurements(terminal * ~survived)
            defect[row, col], errors[row, col] = lost["mean"], lost["se"]
            assert (
                abs(terminal.mean() - plane[row, col])
                < 5 * measurements(terminal)["se"]
            )
    symmetric = (defect + defect.T) / 2
    eig = np.linalg.eigvalsh(symmetric)
    assert eig.min() > 5 * np.linalg.norm(errors)
    return {
        "centers_xy": [[z.real, z.imag] for z in centers],
        "radius_m": radius,
        "path_count_per_row": count,
        "first_seed": seed,
        "normalization": "Matrix elements divided by one disk area.",
        "plane_resolvent_gram_fourier": plane.tolist(),
        "finite_resolvent_gram_paths": finite.tolist(),
        "paired_exterior_return_gram_paths": defect.tolist(),
        "paired_standard_errors": errors.tolist(),
        "symmetric_paired_gram_eigenvalues": eig.tolist(),
    }


def tangential_operators(width_over_gap):
    """Commutator of the actual transformed round-trip kernels on a finite strip."""
    from scipy.integrate import quad

    nodes, w = np.polynomial.legendre.leggauss(64)
    angle = np.pi * (1 + nodes) / 2
    alpha = np.sin(angle) ** 2 / 4
    weights = w * np.pi * np.sin(angle) / 16 / alpha**2

    def kernel(y, k):
        a = np.sqrt(y * y + 1 / alpha)
        v = k * a
        return weights @ (np.exp(-v) * (3 + 3 * v + v * v) / a**5)

    def determinant(s, t):
        return kernel(s, 0) * kernel(t, 1) - kernel(s, 1) * kernel(t, 0)

    s, t, H = 0.3, 1.6, width_over_gap

    def commutator(s, t):
        return quad(
            lambda z: determinant(z - s, z - t), 0, H, points=[s, t], epsabs=2e-12
        )[0]

    delta = 0.0001
    slope = (commutator(s + delta, t + delta) - commutator(s - delta, t - delta)) / (
        2 * delta
    )
    endpoints = determinant(s, t) - determinant(s - H, t - H)
    assert abs(slope - endpoints) < 1e-9 and abs(endpoints) > 0.001
    # Independent Fourier transform of the radial symbol at the same points.
    for k in (0, 1):
        for y in (s, t):
            check = (
                quad(
                    lambda eta, k=k: multiplier(np.hypot(k, eta)) ** 2,
                    0,
                    np.inf,
                    weight="cos",
                    wvar=y,
                    epsabs=2e-11,
                )[0]
                / np.pi
            )
            assert abs(check - kernel(y, k)) < 1e-10
    return {
        "width_over_gap": H,
        "positions_over_gap": [s, t],
        "dimensionless_frequencies": [0, 1],
        "commutator_kernel": commutator(s, t),
        "translation_derivative_quadrature": slope,
        "translation_derivative_endpoints": endpoints,
    }


def moving_boundary_check(rect, q, h, order):
    """Test exact mixed shape identities against freshly solved finite optical poses."""
    from scipy.linalg import cho_factor, cho_solve

    nodes, weights = np.polynomial.legendre.leggauss(order)
    a, b, c, d = rect
    probe = b - 0.24 + 1j * (d - 0.27)

    def rule(lo, hi):
        return (lo + hi) / 2 + (hi - lo) / 2 * nodes, (hi - lo) / 2 * weights

    def surface(bounds):
        x, wx = rule(*bounds[:2])
        y, wy = rule(*bounds[2:])
        return (x[:, None] + 1j * y).ravel(), (wx[:, None] * wy).ravel()

    # This fixture changes the gap and the wall shape independently of the paper.
    wall, ww = surface((a - 0.18, b + 0.23, c - 0.15, d + 0.26))
    shear = 0.12
    wall += shear * (wall.imag - (c + d) / 2)

    def feature(z):
        return (
            np.sqrt(ww[:, None])
            * (h * h / np.pi)
            / (h * h + abs(wall[:, None] - np.atleast_1d(z)) ** 2) ** 2
        )

    def forcing(z):
        return 1 + 0.6 * np.cos(2 * z.real + z.imag + 0.25)

    def reference(bounds, derivatives=False):
        z, w = surface(bounds)
        B = feature(z)
        # Independent, finite two-face Gauss verifier of the shape law.
        M = cho_factor(np.eye(len(wall)) - q * (B * w) @ B.T, check_finite=False)
        v = cho_solve(M, B @ (w * forcing(z)), check_finite=False)

        def field(z):
            return forcing(z) + q * feature(z).T @ v

        if not derivatives:
            return float(field(probe).item())

        def response(x, y):
            return q * feature(x).T @ cho_solve(M, feature(y), check_finite=False)

        ys, wy = rule(c, d)
        xs, wx = rule(a, b)
        right = b + 1j * ys
        answer = {}
        for name, (other, wo, corner) in {
            "right_top": (xs + 1j * d, wx, b + 1j * d),
            "right_left": (a + 1j * ys, wy, None),
        }.items():
            mixed = response(right, other)
            first = ((response(probe, right) * wy) @ mixed @ (wo * field(other))).item()
            second = (
                (response(probe, other) * wo) @ mixed.T @ (wy * field(right))
            ).item()
            local = (
                0.0
                if corner is None
                else (response(probe, corner) @ field(corner)).item()
            )
            answer[name] = {
                "corner": local,
                "via_right_then_other": first,
                "via_other_then_right": second,
                "mixed_derivative": local + first + second,
            }
        return answer

    result = reference(rect, True)
    for name, terms in result.items():
        steps = []
        for eps in (0.005, 0.0025):
            value = 0.0
            for sx in (-1, 1):
                for sy in (-1, 1):
                    bounds = (
                        a - sy * eps if name == "right_left" else a,
                        b + sx * eps,
                        c,
                        d + sy * eps if name == "right_top" else d,
                    )
                    value += sx * sy * reference(bounds)
            steps.append(value / (4 * eps**2))
        terms["fresh_pose_mixed_differences"] = steps
        terms["richardson"] = steps[1] + (steps[1] - steps[0]) / 3
        assert abs(terms["richardson"] - terms["mixed_derivative"]) < 2e-5
        assert min(terms["via_right_then_other"], terms["via_other_then_right"]) > 0
    return {
        "paper": rect,
        "gap_m": h,
        "wall_bounds_before_shear": [a - 0.18, b + 0.23, c - 0.15, d + 0.26],
        "wall_x_shear_about_paper_midheight": shear,
        "probe": [probe.real, probe.imag],
        "source": "1+0.6*cos(2*x+y+0.25)",
        "order_per_axis": order,
        "difference_steps_m": [0.005, 0.0025],
        "derivatives": result,
    }


def arbitrary_profile_check(paper, wall, gap, q):
    """A finite-cavity input whose linear-in-q response is any prescribed integral."""
    from fractions import Fraction

    a, b, c, d = bbox(paper)
    x = complex((a + b) / 2, (c + d) / 2)
    area = (b - a) * (d - c)
    nodes = [Fraction(i, 4) for i in range(5)]
    coeff = [Fraction(1)]
    for u in nodes:
        for _ in range(2):
            coeff = [left - u * right for left, right in zip([0, *coeff], [*coeff, 0])]
    integral = sum(v / (i + 1) for i, v in enumerate(coeff))
    for u in nodes:
        assert sum(v * u**i for i, v in enumerate(coeff)) == 0
        assert sum(i * v * u ** (i - 1) for i, v in enumerate(coeff) if i) == 0
    gauss, wx = np.polynomial.legendre.leggauss(6)
    vert, wy = np.polynomial.legendre.leggauss(2)
    total = 0.0
    for g, weight in zip(gauss, wx / 2):
        t = (1 + g) / 2
        source_profile = np.prod([(t - float(z)) ** 2 for z in nodes]) / float(integral)
        for v, w in zip(vert, wy / 2):
            z = complex(a + (b - a) * t, c + (d - c) * (v + 1) / 2)
            feature = float(previous["wall_eliminated"](x, z, wall, gap))
            forcing = source_profile / (area * feature)
            observed = previous["area_check"](x, z, wall, gap, 24)
            total += weight * w * area * observed * forcing
    assert abs(total - 1) < 2e-8
    return {
        "probe": [x.real, x.imag],
        "zero_profile_and_gradient_at_x_fractions": list(map(float, nodes)),
        "unnormalized_profile_integral": str(integral),
        "exact_gain_derivative_at_zero": 1,
        "finite_wall_area_check": float(total),
        "exact_settled_lower_bound_at_room_red_gain": q,
    }


def spectral_counts(widths, gap, q):
    # Min-max lower bounds for the actual finite wall, using nested footprints.
    from scipy.optimize import brentq

    result = []
    for gain in (1.0, 0.5, 0.1):
        s = brentq(
            lambda t, threshold=gain / (1 + gain): q * multiplier(t) ** 2 - threshold,
            0,
            20,
        )
        limits = [int(s * w / (np.pi * gap)) for w in widths]
        count = sum(
            np.pi * gap * np.hypot(i / widths[0], j / widths[1]) <= s
            for i in range(1, limits[0] + 1)
            for j in range(1, limits[1] + 1)
        )
        result.append(
            {"minimum_reflected_L2_gain": gain, "guaranteed_modes": int(count)}
        )
    return result


def main():
    paper, wall, h, rp, rw, _, _ = previous["room"]()
    rect, outer = bbox(paper), bbox(wall)
    a, b, c, d = rect
    widths = (b - a, d - c)
    gains = np.array(rp) * rw
    q = gains[0]
    count, seed = 2**19, 78051
    positions = {
        "centre": complex((a + b) / 2, (c + d) / 2),
        "right_edge": complex(b, (c + d) / 2),
        "corner": complex(b, d),
        "inside_corner": complex(b - h / 2, d - h / 2),
    }
    tail = previous["tail_bound"](paper, wall, h, gains)[
        "settled_bound_per_unit_forcing"
    ]
    bounds = [corner_bounds(widths, h, g, e) for g, e in zip(gains, tail)]
    coarse, fine = [
        finite_reference(rect, h, q, positions, step) for step in (0.01, 0.005)
    ]
    paths = {
        name: verification_paths(p, rect, outer, h, q, seed + i, count)
        for i, (name, p) in enumerate(positions.items())
    }
    for probe, results in fine.items():
        for field, value in results.items():
            test = paths[probe][field]["actual"]
            assert (
                abs(test["mean"] - value)
                <= 5 * test["se"] + abs(value - coarse[probe][field]) + 1.8 * tail[0]
            )
    patterned_corner = paths["corner"]["pattern"]
    correction = patterned_corner["missing_joint_term"]
    assert correction["mean"] > 5 * correction["se"]
    assert patterned_corner["exactly_two_adjacent"]["mean"] > 0.95 * correction["mean"]
    older = json.loads(Path("benchmarks/finite-cavity-equilibrium.json").read_text())
    refs = older["finite_paper_infinite_wall_references"][-1]["paper_rgb"]
    # Match physical positions rather than assuming the old probe ordering.
    old_positions = older["reference_points"]
    idx = next(
        i
        for i, p in enumerate(old_positions)
        if abs(complex(*p) - positions["corner"]) < 1e-10
    )
    for channel, (bound, ref) in enumerate(zip(bounds, refs[idx])):
        assert (
            bound["finite_lower"]
            <= ref - tail[channel]
            <= ref + tail[channel]
            <= bound["upper"]
        )
    bulk_mode = 1 / (1 - q * multiplier(1) ** 2)
    edge_mode = np.sqrt(bulk_mode)
    half = verification_paths(
        positions["right_edge"], rect, outer, h, q, seed + 5, count, True
    )
    for field, exact in (("constant", 1 / np.sqrt(1 - q)), ("tangent_cos", edge_mode)):
        test = half[field]["actual"]
        assert abs(test["mean"] - exact) < 5 * test["se"]
    scalar_prediction = (1 - q) * fine["right_edge"]["constant"] * bulk_mode
    print(
        json.dumps(
            {
                "scope": "Isolated parallel cavity. All sampled paths, quadratures and FFT solves are independent verifiers. Finite-reference spatial steps are in metres. No playable timing or whole-room field is inferred.",
                "pattern": "1 + 0.8*cos((0.6*(x-right) + 0.8*(y-top))/gap + 0.4)",
                "geometry": {
                    "paper": rect,
                    "wall": outer,
                    "gap": h,
                    "gains": gains.tolist(),
                },
                "probes": {k: [v.real, v.imag] for k, v in positions.items()},
                "path_verification": {
                    "paths_per_probe": count,
                    "first_seed": seed,
                    "red": paths,
                },
                "finite_paper_infinite_wall_verification": {
                    "step_0_01": coarse,
                    "step_0_005": fine,
                    "finite_wall_error_per_unit_forcing": tail,
                },
                "constant_forcing_corner_bounds": bounds,
                "finite_corner_reference_rgb": refs[idx],
                "straight_edge": {
                    "tangent_wavenumber": 1 / h,
                    "tangent_exact": edge_mode,
                    "half_plane_path_check": half["tangent_cos"]["actual"],
                    "half_plane_dc_path_check": half["constant"]["actual"],
                    "finite_edge_tangent_verification": fine["right_edge"][
                        "tangent_cos"
                    ],
                    "finite_edge_dc_calibrated_scalar_prediction": scalar_prediction,
                },
                "quadrant_log_factor": logarithm_check(q, count, seed + 6),
                "conditional_heat_product": bridge_check(),
                "arbitrary_profile_integration": arbitrary_profile_check(
                    paper, wall, h, q
                ),
                "transformed_optical_strip": tangential_operators(widths[1] / h),
                "mixed_finite_boundary_motion": [
                    moving_boundary_check(rect, q, 10 * h, n) for n in (18, 26)
                ],
                "exterior_return_test": exterior_return_check(
                    rect, outer, h, q, count, seed + 10
                ),
                "finite_settled_green_branch": finite_green_singularity(
                    positions["centre"], rect, outer, h, rp[0], rw[0]
                ),
                "finite_cavity_reflected_mode_lower_bounds": spectral_counts(
                    widths, h, q
                ),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
