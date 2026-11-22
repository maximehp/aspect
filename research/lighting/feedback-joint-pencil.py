"""Offline matrix-pencil and aperture-correction checks, using NumPy and SciPy."""

import json
from math import atan, exp, gamma, hypot, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import i0e, kve


def endpoint_matrix(point):
    x, y = point
    return np.array([[y, x], [x, -y]])


def matrix_law(x, y, h):
    """Two noncommuting real endpoint matrices in a complex pencil."""
    unit = np.eye(2)
    a = h * unit + 1j * endpoint_matrix(x)
    b = 1j * endpoint_matrix(y)
    inverse = np.linalg.inv(a - b)
    optical = h**2 / pi * (inverse.trace().real / (2 * h)) ** 2
    return optical, a @ inverse - inverse @ b - unit


def uniform_first_leg(receiver, wall, h):
    """Compare the finite rectangle primitive against polar integration of the pencil."""
    xmin, xmax, ymin, ymax = wall
    x, y = receiver

    def corner(a, b):
        ma, mb = hypot(h, a), hypot(h, b)
        return (a / ma * atan(b / ma) + b / mb * atan(a / mb)) / (2 * pi)

    mass, direct = 0.0, 0.0
    for dx in (xmin - x, xmax - x):
        for dy in (ymin - y, ymax - y):
            ax, ay = abs(dx), abs(dy)
            mass += corner(ax, ay)
            turn = atan(ay / ax)

            def ray(theta):
                cx, cy = np.cos(theta), np.sin(theta)
                limit = ax / cx if theta < turn else ay / cy
                # r=h*tan(u) resolves the peak at the 4 cm gap.
                def density(u):
                    r = h * np.tan(u)
                    source = receiver + r * np.array([np.sign(dx) * cx, np.sign(dy) * cy])
                    return r * h / np.cos(u) ** 2 * matrix_law(receiver, source, h)[0]

                return quad(density, 0, atan(limit / h), epsabs=1e-12)[0]

            direct += quad(ray, 0, pi / 2, points=[turn], epsabs=1e-12)[0]
    assert abs(mass - direct) < 2e-12
    return mass, direct


def scaled_bulk(n, delta):
    """Integrate the nth whole-plane return, divided by its asymptotic leading term."""
    s = 2 * n - delta
    normalization = (pi / 2) ** n * gamma(n + 1.5) / sqrt(4 * pi * n)

    def density(v):
        if v == 0.0:
            return 0.0
        u = v / delta
        # The scaled Bessels remove e^(s*u) and e^(-2*n*u) before multiplication.
        log_value = (
            (n + 0.5) * log(delta) + log(u) + log(i0e(s * u))
            + 2 * n * log(u * kve(1, u)) - v - log(normalization)
        )
        return exp(log_value)

    return quad(density, 0, np.inf, epsrel=5e-12, epsabs=1e-12)[0]


def finite_allowance(n, delta, q, h):
    """Bound all later homogeneous returns and the complete finite-aperture correction."""
    alpha = (2 * n + 1) / (2 * n + 2)
    upper = q ** (n + 1) / (
        2 * pi * h**2 * (1 - q) * (1 - alpha**2) ** (2 * n + 2)
        * (2 * (n + 1) * alpha - 2 * n) ** 2
    )
    gain = sqrt(q)
    upper += gain**2 / ((1 - gain) ** 2 * pi * h**2)
    leading = q**n * (pi / 2) ** n * gamma(n + 1.5) / (2 * pi * h**2 * sqrt(4 * pi * n))
    return upper * delta ** (n + 1.5) / leading


def main():
    root = Path(__file__).resolve().parents[2]
    native = json.loads((root / "benchmarks/coupled-boundaries.json").read_text())
    geo = native["geometry"]
    h, q = geo["gap"], geo["gains"][0]
    p, w = geo["paper"], geo["wall"]
    centre = np.array([(p[0] + p[1]) / 2, (p[2] + p[3]) / 2])
    margin = min(min(centre[0] - r[0], r[1] - centre[0],
                     centre[1] - r[2], r[3] - centre[1]) for r in (p, w))
    # Use a common origin on the physical charts. The pencil depends on the difference.
    x, y = np.array([h, 0]), np.array([0, h])
    optical, defect = matrix_law(x, y, h)
    expected = h**2 / (pi * (h**2 + sum((x - y) ** 2)) ** 2)
    assert abs(optical / expected - 1) < 1e-14
    assert np.allclose(defect, [[0, 2 / 3], [-2 / 3, 0]], atol=1e-14)
    first, direct = uniform_first_leg(centre, w, h)
    stages = []
    for n in range(1, 1 + int(margin / (2 * h))):
        delta = 5e-5
        ratio = scaled_bulk(n, delta)
        allowance = finite_allowance(n, delta, q, h)
        assert abs(ratio - 1) + allowance < 5e-4
        stages.append(dict(n=n, threshold_m=2 * n * h, exponent=n + 1.5,
                           bulk_ratio=ratio, finite_allowance=allowance))
    assert len(stages) == 10
    recorded = native["finite_settled_green_branch"]["continuation_checks"][-1]
    # The archived normalization uses 1 - (b/(2h))² instead of 2 - b/h.
    native_delta = 2 - recorded["imaginary_displacement_over_gap"]
    converted = scaled_bulk(1, native_delta) * (1 - native_delta / 4) ** 2.5
    assert abs(converted - recorded["bulk_scaled_ratio"]) < 5e-11
    print(json.dumps(dict(gap_m=h, clearance_m=margin, pencil_density=optical,
                          sylvester_defect_12=defect[0, 1].real,
                          unit_wall_first_mass_reference=first,
                          unit_wall_first_mass_from_pencil=direct,
                          archived_first_branch_ratio_difference=abs(
                              converted - recorded["bulk_scaled_ratio"]),
                          residual_checks=stages), indent=2))


if __name__ == "__main__":
    main()
