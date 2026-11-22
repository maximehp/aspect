"""Exact orthographic pixel averages of the settled native-port reflector field."""

from dataclasses import dataclass
from math import ceil, floor

import numpy as np
from scipy.linalg import expm

from .native_continuous_shutter import Q


@dataclass
class Work:
    field_exponentials: int = 0
    propagator_squares: int = 0
    propagated_columns: int = 0


def columns(core, drive, interval, count, work):
    """Integrate the same axial marginal used for the returning optical field."""
    u0, u1 = interval
    step = (u1 - u0) / count
    start, stride = core.offset + core.slope * u0, step * core.slope
    bounds = start + stride * np.arange(count + 1)
    full = np.maximum(0.0, bounds[1:] - np.maximum(bounds[:-1], 1.0)) / stride
    result = full * (core.states[-1] @ drive)[Q]
    if core.complement:
        full = np.maximum(0.0, np.minimum(bounds[1:], 0.0) - bounds[:-1]) / stride
        result = full * (core.states[0] @ drive)[Q]
    for i, (a, b, A) in enumerate(core.intervals):
        # Only the portion of this actual panel interval struck by camera columns.
        if b <= bounds[0] or a >= bounds[-1]:
            continue
        low = max(0, min(count, ceil((a - start) / stride)))
        high = max(0, min(count, floor((b - start) / stride)))
        ext = np.zeros((9, 9))
        ext[:8, :8] = A
        ext[8, Q] = 1
        initial = core.states[i] @ drive

        # The ninth scalar is the exact area of q across one column subinterval.
        def advance(lo, length, A=A, a=a, initial=initial, ext=ext):
            state = initial if lo == a else expm(A * (lo - a)) @ initial
            work.field_exponentials += 1 + int(lo != a)
            return (expm(ext * length)[8, :8] @ state) / stride

        if low < high:
            width = high - low
            states = np.empty((width, 8))
            states[0] = (
                initial if bounds[low] == a else expm(A * (bounds[low] - a)) @ initial
            )
            E = expm(ext * stride)
            work.field_exponentials += 1 + int(bounds[low] != a)
            power = E[:8, :8]
            used = 1
            while used < width:
                take = min(used, width - used)
                states[used : used + take] = states[:take] @ power.T
                used += take
                if used < width:
                    power = power @ power
                    work.propagator_squares += 1
            result[low:high] += (states @ E[8, :8]) / stride
            work.propagated_columns += width
        # Only the two columns meeting actual domain boundaries can be split.
        for j in {low - 1, high}:
            if 0 <= j < count:
                lo, hi = max(a, bounds[j]), min(b, bounds[j + 1])
                if hi > lo:
                    result[j] += advance(lo, hi - lo)
    if core.complement:
        result = -result
    return result * core.gain * core.gate.strength * core.k * core.gate.width**2


def project(circuits, lights, box, width, height):
    (u0, u1), (v0, v1) = box
    assert 0 <= u0 < u1 <= 1 and 0 <= v0 < v1 <= 1 and width > 0 and height > 0
    work = Work()
    axial = np.stack(
        [
            columns(c.core, L[0], (u0, u1), width, work)
            for c, L in zip(circuits, lights)
        ],
        axis=1,
    )
    core = circuits[0].core
    lo, hi = core.face.box[1]
    # The area mean of affine reflectance is its midpoint value identically.
    rows = 1 + core.face.slope * (
        lo + (hi - lo) * (v0 + (np.arange(height) + 0.5) * (v1 - v0) / height)
    )
    frame = np.empty((height, width, len(circuits)), dtype=np.float32)
    np.multiply(
        rows.astype(np.float32)[:, None, None],
        axial.astype(np.float32)[None, :, :],
        out=frame,
    )
    return frame, work


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from flint import ctx

    from .moving_native_lamp_port import Circuit, Reflector, Shadow, scene
    from .native_wall_outline import compact_edges, solid_angle

    data = scene()
    H = data["lamp"][2] - next(
        s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
    )
    start = perf_counter_ns()
    with ctx.workprec(175), mp.workdps(45):
        omega = float(solid_angle(compact_edges(), data["lamp"][:2], H))
    gate = Shadow.freeze(data)
    geo = perf_counter_ns()
    face = Reflector(
        0.004, -0.003, 0.125, 0, 1, ((-0.046, 0.055), (-0.027, 0.039)), 5.0
    )
    circuits = [Circuit.prepare(gate, face, 0.58, -0.012, 0.7, j) for j in range(3)]
    prep = perf_counter_ns()
    lights = [
        c.light(float(I) * omega, 0, float(I)) for I, c in zip(data["rgb"], circuits)
    ]
    updated = perf_counter_ns()
    print(
        "geometry, preparation, RGB update ms",
        [(b - a) / 1e6 for a, b in ((start, geo), (geo, prep), (prep, updated))],
    )
    ref = [
        Circuit.prepare(Shadow.freeze(data), face, 0.58, -0.012, 0.7, j)
        for j in range(3)
    ]
    area = np.prod([b - a for a, b in face.box])
    for box, width, height in [
        (((0.01, 0.84), (0.03, 0.91)), 160, 90),
        (((0.12, 0.97), (0.095, 0.94)), 160, 90),
        (((0.12, 0.97), (0.095, 0.94)), 3840, 2160),
    ]:
        (u0, u1), (v0, v1) = box
        elapsed = []
        for _ in range(3):
            start = perf_counter_ns()
            image, work = project(circuits, lights, box, width, height)
            elapsed.append((perf_counter_ns() - start) / 1e6)
        tracemalloc.start()
        image, work = project(circuits, lights, box, width, height)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        pixel_area = area * (u1 - u0) * (v1 - v0) / (width * height)
        integ = image.sum(axis=(0, 1), dtype=np.float64) * pixel_area
        expected = []
        for c, I in zip(ref, data["rgb"]):
            drive = c.light(float(I) * omega, 0, float(I))[0]
            expected.append(c.core.clip(box, drive))
            critical = [(s - c.core.offset) / c.core.slope for s in (0, 1)]
            check = {0, width // 3, width - 1} | {
                int((u - u0) * width / (u1 - u0)) for u in critical if u0 < u < u1
            }
            for j in check:
                i = height // 3
                pixel = (
                    (u0 + (u1 - u0) * j / width, u0 + (u1 - u0) * (j + 1) / width),
                    (v0 + (v1 - v0) * i / height, v0 + (v1 - v0) * (i + 1) / height),
                )
                v = c.core.clip(pixel, drive) / pixel_area
                got = image[i, j, c.core.channel]
                assert abs(got - v) < 3e-7 * max(
                    lights[c.core.channel][0][0]
                    * c.core.gate.strength
                    * c.core.k
                    * c.core.gate.width**2,
                    abs(v),
                ), (got, v, j)
        assert np.allclose(integ, expected, rtol=2e-7, atol=0)
        assert image.max() > 0 and np.any(image == 0)
        print(
            "crop / frame / red integral / ms / bytes / projection work",
            box,
            (width, height),
            integ[0],
            median(elapsed),
            peak,
            work,
        )
    print(
        "stored reaction matrices/scalars",
        [
            (
                len(c.core.intervals),
                sum(A.size for _, _, A in c.core.intervals)
                + sum(S.size for S in (*c.core.states, *c.core.boundary_columns)),
            )
            for c in circuits
        ],
    )


if __name__ == "__main__":
    verify()
