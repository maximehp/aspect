"""Native continuum bound and optional midpoint check of the new reflector's return.

Run with uv run --with numpy --with scipy --with python-flint python <this file>
and optionally supply the NPZ created by freeze-cavity-reference.py.
"""
import argparse
from functools import cache
import hashlib
import json
import runpy
from pathlib import Path

from flint import arb, ctx


def native_budget():
    ctx.prec = 96
    gap = arb(4) / 100
    paper_gain, wall_gain = arb(92) / 100, arb(82) / 100
    q = paper_gain * wall_gain
    # Coordinates in mm before conversion. The center of J is (-730,2150).
    @cache
    def corner(x, y):
        x, y = arb(x) / 1000, arb(y) / 1000
        ax, ay = (gap ** 2 + x ** 2).sqrt(), (gap ** 2 + y ** 2).sqrt()
        return (x / ax * (y / ax).atan() + y / ay * (x / ay).atan()) / (2 * arb.pi())

    @cache
    def view(dx, dy, half_width, half_height):
        # Even in the two offsets. Use integer mm as the cache key.
        x0, x1 = dx - half_width, dx + half_width
        y0, y1 = dy - half_height, dy + half_height
        return corner(x1, y1) - corner(x0, y1) - corner(x1, y0) + corner(x0, y0)

    c = arb(0)
    for left in range(-3400, 3400, 5):
        right = left + 5
        nearest = max(left, min(-730, right))
        # J's maximum occurs on its horizontal midline at the nearest abscissa.
        j = view(abs(nearest + 730), 0, 80, 80)
        # The paper lies inside x >= -0.61. This half-plane's view factor
        # increases with the observing wall abscissa.
        d = arb(right + 610) / 1000
        p = (1 + d / (gap ** 2 + d ** 2).sqrt()) / 2
        c = c.max(j / (1 - q * p))

    # Round the certificate outwards, then prove the rounded choice with Arb.
    c_milli = int(1000 * float(c)) + 1
    c_cap = arb(c_milli) / 1000
    assert c < c_cap and c_cap < 1
    budgets = {}
    for gain_percent in (35, 70):
        alpha = arb(gain_percent) / 100 * wall_gain * c_cap
        s = (1 - alpha).sqrt()
        v = (1 - s) / (1 + s)
        degrees = {}
        for digits in (6, 10, 12):
            degree = 0
            while not 2 * v ** (degree + 1) / (s * (1 - v)) < arb(10) ** -digits:
                degree += 1
            degrees[digits] = degree
        budgets[gain_percent] = (alpha, degrees)
    # A continuum witness isolating light which actually visited the old paper.
    # All boxes here are contained in the physical faces and all terms positive.
    wall_boxes = [(x, y, view(abs(x + 730) + 5, abs(y - 2150) + 5, 80, 80))
                  for x in range(-885, -490, 10) for y in range(1995, 2310, 10)]
    sum_squares = arb(0)
    for px in range(-605, -490, 10):
        for py in range(1995, 2310, 10):
            received = sum(lo * view(abs(wx - px) + 5, abs(wy - py) + 5, 5, 5)
                           for wx, wy, lo in wall_boxes)
            sum_squares += received ** 2
    area_ratio = arb(10) ** 2 / 160 ** 2
    lower = arb(70) / 100 * wall_gain * q * area_ratio * sum_squares
    lower_millionths = int(float(lower) * 10**6)
    assert lower > arb(lower_millionths) / 10**6

    # Tail of the horizontal displacement after two full-plane crossings.
    # With the first crossing represented by its quantile, the integrand is
    # increasing on [0,1], so a right-endpoint sum is a rigorous upper bound.
    panels = 4096
    upper_mass = arb(1)
    for i in range(1, panels):
        z = 2 * arb(i) / panels - 1
        shift = z / (1-z**2).sqrt() - 1  # native edge separation is one gap
        upper_mass += (1 + shift / (1+shift**2).sqrt()) / 2
    upper_mass /= panels
    assert upper_mass < arb(244) / 1000
    upper = arb(70) / 100 * wall_gain * q / (1-q) * upper_mass**2
    upper_millionths = int(float(upper) * 10**6) + 1
    assert upper < arb(upper_millionths) / 10**6
    return c_milli, budgets, (lower_millionths, upper_millionths)


def midpoint_check(path, budgets, correction_bounds):
    import numpy as np
    from scipy import linalg

    api = runpy.run_path(str(Path(__file__).with_name("attach-cavity-reference.py")))
    freeze = api["common"]
    with path.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    with np.load(path) as data:
        p, w, pa, wa, A, G, lamp, rp, rw, h = [
            data[k] for k in ("p", "w", "pa", "wa", "A", "G", "w0", "rp", "rw", "h")]
    # G is the frozen paper response of this finite comparison only.
    assert len(p) == 2107 and len(w) == 15810 and abs(h - .04) < 1e-12
    j, ja = freeze.chart(api["jb"], (12, 12))
    C = freeze.kernel(w, j, h) * np.sqrt(wa * ja)
    paper_columns = rp * rw * (G @ (A.T @ C))
    wall_columns = rw * (C + A @ paper_columns)
    D = C.T @ wall_columns
    def wall_response(drive):
        return drive + rp * rw * (A @ (G @ (A.T @ drive)))

    uniform = wall_response(np.full(len(w), np.sqrt(wa)))
    affine = wall_response(np.sqrt(wa) * api["extra"](w))
    inputs = np.column_stack([C.T @ u for u in (uniform, lamp, affine)])
    rows = api["readouts"](w, p, j, wa, pa, ja, h, rp, rw)
    results = {}
    for percent, (cap, degrees) in budgets.items():
        r = percent / 100
        alpha = float(cap)
        T = r * D
        spectrum = linalg.eigvalsh(T)
        assert spectrum[0] > -1e-13 and spectrum[-1] < alpha
        paper_return = T - r * rw * (C.T @ C)
        mean_paper_return = paper_return.sum() / len(j)
        max_paper_return = linalg.eigvalsh(paper_return)[-1]
        if percent == 70:
            low, high = np.array(correction_bounds) / 10**6
            assert low < mean_paper_return <= max_paper_return < high
        b = r * inputs
        expected = linalg.solve(np.eye(len(j)) - T, b, assume_a="pos")
        s = (1 - alpha) ** .5
        v = (1 - s) / (1 + s)
        previous = b
        current = 2 / alpha * (T @ b) - b
        total = b.copy()
        degree = degrees[10]
        weight = 1.
        for k in range(1, degree + 1):
            weight *= v
            total += 2 * weight * current
            if k < degree:
                following = 4 / alpha * (T @ current) - 2 * current - previous
                previous, current = current, following
        value = total / s
        relative_errors = np.linalg.norm(expected - value, axis=0) / np.linalg.norm(b, axis=0)
        assert max(relative_errors) < 1e-10
        # The frozen direct lamp is already included in w. Only the increment
        # caused by the new patch is propagated into the old observation rows.
        wall_delta = wall_columns @ value / np.sqrt(wa)
        hidden_delta = rows[0][1] @ wall_delta
        clip_delta = rows[4][1] @ wall_delta
        expected_lamp = {35: (.00062998714, .00000432966), 70: (.0014909404, .0000102846)}
        assert np.allclose([hidden_delta[1], clip_delta[1]], expected_lamp[percent],
                           rtol=0, atol=8e-10)
        results[percent] = dict(verified_model_largest_eigenvalue=float(spectrum[-1]),
                                uniform_gain_visiting_old_paper=float(mean_paper_return),
                                largest_gain_visiting_old_paper=float(max_paper_return),
                                port_actions_per_input=degree,
                                l2_errors_per_input_norm=relative_errors.tolist(),
                                hidden_near_increment=hidden_delta.tolist(),
                                adjacent_projected_increment=clip_delta.tolist())
    return dict(frozen_sha256=checksum, old_paper_nodes=len(p), wall_nodes=len(w),
                new_patch_nodes=len(j), drives=["unit wall", "studio lamp", "affine edit alone"],
                results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frozen_control", type=Path, nargs="?")
    args = parser.parse_args()
    c_milli, budgets, correction_bounds = native_budget()
    record = dict(wall_barrier_upper_thousandths=c_milli, continuum={
        r: dict(norm_bound=float(alpha), l2_orders=degrees) for r, (alpha, degrees) in budgets.items()},
        old_paper_at_70_millionths=dict(uniform_gain_lower=correction_bounds[0],
                                       operator_norm_upper=correction_bounds[1]))
    if args.frozen_control:
        record["midpoint_comparison_only"] = midpoint_check(args.frozen_control, budgets, correction_bounds)
    print(json.dumps(record, indent=2))
