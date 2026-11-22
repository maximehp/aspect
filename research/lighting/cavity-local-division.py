"""Offline local-division test for the original +24° lamp and 4 cm red cavity.

From the repository root, run with NumPy and SciPy:
    python research/lighting/cavity-local-division.py
The two midpoint grids independently locate points of equal first illumination.
"""

import argparse
import json
from pathlib import Path
import runpy

import numpy as np
from scipy import fft
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
REFERENCE = runpy.run_path(str(HERE / "freeze-cavity-reference.py"))
solve = runpy.run_path(str(HERE / "cavity-mixed-directions.py"))["solve"]


def compare(step):
    strip = REFERENCE["load_strip"]()
    scene = strip.studio(24)
    h, rp, rw, q = strip.h, strip.rp, strip.rw, strip.q
    area = step**2
    xx = -3.4 + step * (.5 + np.arange(round(6.8 / step)))
    yy = step * (.5 + np.arange(round(3.7 / step)))
    x, y = np.meshgrid(xx, yy, indexing="ij")
    paper = (x > -.61) & (x < 1.11) & (y > .96) & (y < 2.92)

    # The wall drive uses 16 subcell lamp rays, as in attach-cavity-reference.py.
    source = np.zeros_like(x)
    offsets = step * ((np.arange(4) + .5) / 4 - .5)
    for dx in offsets:
        for dy in offsets:
            for i in range(0, len(xx), 64):
                block = slice(i, i + 64)
                source[block] += REFERENCE["lamp_at_wall"](
                    strip, x[block] + dx, y[block] + dy, scene
                ) / 16

    shape = tuple(fft.next_fast_len(2 * n) for n in x.shape)
    dx, dy = [step * np.minimum(np.arange(n), n - np.arange(n)) for n in shape]
    weighted_kernel = area * h**2 / (np.pi * (h**2 + dx[:, None]**2 + dy**2)**2)
    symbol = fft.rfft2(weighted_kernel)

    def flight(wall):
        full = fft.irfft2(symbol * fft.rfft2(wall, s=shape), s=shape)
        return full[:len(xx), :len(yy)]

    def paper_to_wall(values):
        wall = np.zeros_like(source)
        wall[paper] = values
        return flight(wall)

    def round_trip(values):
        return flight(paper_to_wall(values))[paper]

    def inner(left, right):
        return float(area * np.sum(left * right))

    first = rp * flight(source)[paper]
    from_uniform_paper = paper_to_wall(1.)
    row_mass = flight(from_uniform_paper)[paper]
    assert 0 < row_mass.min() <= row_mass.max() < 1
    local = first / (1 - q * row_mass)
    settled = solve(first.shape, first, lambda v: v - q * round_trip(v))
    from_settled = paper_to_wall(settled)
    wall = source + rw * from_settled
    from_local = paper_to_wall(local)
    difference = local - settled
    transport_difference = from_local - from_settled

    # Both fields pass the integrated power balance despite their point errors.
    supplied = float(area * np.sum(first))
    loss = 1 - q * row_mass
    settled_loss = inner(loss, settled)
    local_loss = inner(loss, local)
    assert max(abs(settled_loss - supplied), abs(local_loss - supplied)) < 2e-11

    # K = diag(G1) - G, G = A* A on the paper. Use both sides of the identity.
    gap = inner(first, difference)
    edge_energy = inner(local, row_mass * local) - inner(from_local, from_local)
    residual_energy = inner(difference, difference) - q * inner(
        transport_difference, transport_difference
    )
    upper = q * edge_energy
    lower = (1 - q) * upper
    assert 0 < lower <= gap <= upper
    assert abs(gap - (upper - residual_energy)) < 2e-11

    # Lamp-camera readout is the solid-angle integral over its lit north-wall region.
    camera_gap = inner(source, rw * transport_difference) / (30 * rw)
    assert abs(camera_gap - gap / (30 * rp)) < 2e-12

    equal_first = []
    for py in (1.24, 1.94):
        def wall_row(px):
            return area * h**2 / (np.pi * (h**2 + (x - px)**2 + (y - py)**2)**2)

        px = brentq(lambda t: rp * np.sum(wall_row(t) * source) - .12, -.60, -.55)
        row = wall_row(px)
        direct = float(rp * np.sum(row * source))
        mass = float(np.sum(row * from_uniform_paper))
        assert abs(direct - .12) < 2e-12
        equal_first.append(dict(x=px, y=py, first=direct, row_mass=mass,
                                local=direct / (1 - q * mass),
                                settled=float(rp * np.sum(row * wall))))
    assert abs(equal_first[0]["settled"] - equal_first[1]["settled"]) > .005
    return dict(step=step, equal_first=equal_first, supplied=supplied,
                settled_loss=settled_loss, local_loss=local_loss,
                weighted_gap=gap, lower_bound=lower, upper_bound=upper,
                residual_energy=residual_energy, lamp_camera_overshoot=camera_gap)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("steps", nargs="*", type=float, choices=(.01, .005))
    steps = parser.parse_args().steps or [.01, .005]
    print(json.dumps([compare(step) for step in steps], indent=2))
