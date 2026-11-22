"""Complement a finite visibility mask while reusing a frozen native-cavity response."""

from dataclasses import replace
from itertools import product

import numpy as np

from .native_continuous_shutter import Closed, F, G, Q, Y, Z
from .native_lamp_continuum import Circuit, Shadow
from .native_residual_disk import Reflector
from .studio_lamp_certificate import scene


def complement(frozen, blade_width):
    a = frozen.core
    if a.complement:
        raise ValueError("Apply the translation to the prefix pose")
    # The black physical rectangle spans the whole transverse chord range.
    # Moving it from [edge,edge+w] to [edge-w,edge] complements visibility.
    bounds = [
        (1 - a.fraction) * t + a.fraction * (a.face.x + u)
        for t, u in product((-a.gate.width / 2, a.gate.width / 2), a.face.box[0])
    ]
    if not a.edge - blade_width <= min(bounds) <= max(bounds) <= a.edge + blade_width:
        raise ValueError("The translated finite blade leaves an uncovered chord band")
    w0 = np.clip(-a.offset / a.slope, 0.0, 1.0)

    def new_boundary(states):
        return np.stack([states[-1][Q], states[0][F] + w0 * states[0][Q]])

    update = -np.linalg.solve(new_boundary(a.boundary_columns), new_boundary(a.states))
    states = tuple(S + B @ update for S, B in zip(a.states, a.boundary_columns))
    states[-1][Q] = 0  # q(1) is the definite integral from 1 to 1.
    return replace(frozen, core=replace(a, states=states, complement=True))


def reflected_fresh(gate, face, fraction, edge, gain, j, baseline, slope, intensity):
    """Construct independently in reflected panel and reflector coordinates."""
    l, r = face.box[0]
    B = fraction * (r - l) / ((1 - fraction) * gate.native.width)
    off = (edge - fraction * (face.x + r)) / ((1 - fraction) * gate.native.width) + 0.5
    new_edge = fraction * (face.x + r) + (1 - fraction) * gate.native.width * (
        0.5 - off - B
    )
    fresh = Closed.prepare(gate.native, face, fraction, new_edge, gain, j)
    Zm, Gm = fresh.states[-1][Z], fresh.states[-1][G]
    h = gate.eps * intensity * gate.mean_angle
    base = np.array([baseline + slope + 2 * h, -slope - h])
    # Reflecting the min kernel adds 1-s-v, and the lamp window now weighs 2-s.
    beta = gate.native.beta[j] * fresh.gamma / 3
    ell = (
        fresh.gamma
        * 2
        * gate.eps**2
        * gate.area
        / (3 * float(gate.native.pose.g.wall_rgb[j]))
    )
    shift = beta * np.stack((Zm - Gm, -Zm)) + ell * np.outer([2, -1], 2 * Zm - Gm)
    return fresh, np.linalg.solve(np.eye(2) - shift, base)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from scipy.integrate import quad

    from .native_port_projection import project

    gate = Shadow.freeze(scene())
    face = Reflector(
        0.004, -0.003, 0.125, 0, 1, ((-0.046, 0.055), (-0.027, 0.039)), 5.0
    )
    box = ((0.14, 0.88), (0.11, 0.81))
    for edge in (-0.012, 0.014):
        old = Circuit.prepare(gate, face, 0.58, edge, 0.7)
        new = complement(old, 0.2)
        assert new.core.intervals is old.core.intervals
        for source in ((30 * 0.0960636367784660607, 0.0, 30.0), (0.68, 0.31, 0.0)):
            fresh, d = reflected_fresh(gate, face, 0.58, edge, 0.7, 0, *source)
            L = new.light(*source)
            old_L = old.light(*source)
            pts = (0, 0.13, 0.37, 0.69, 0.86, 1)
            for s in pts:
                state = new.core.state(s, L[0])
                ref = fresh.state(1 - s, d)
                assert np.allclose(
                    state[[F, Q]], [ref[F], -ref[Q]], rtol=4e-13, atol=8e-15
                )
                assert abs(state[Z] - ((fresh.states[-1] @ d)[Z] - ref[Z])) < 8e-14
            for u in pts:
                for v in (0.17, 0.63):
                    assert (
                        abs(new.core.field(u, v, L[0]) - fresh.field(1 - u, v, d))
                        < 1e-24
                    )
            reflected = ((1 - box[0][1], 1 - box[0][0]), box[1])
            read = new.core.clip(box, L[0])
            assert abs(read - fresh.clip(reflected, d)) < 1e-26
            # Integrate the actual complementary incoming area directly.
            for u in (0.24, 0.83):
                lower = np.clip(new.core.offset + new.core.slope * u, 0, 1)

                def marginal(s, source=source, new=new, L=L):
                    direct = (
                        source[0]
                        + source[1] * s
                        + gate.eps * source[2] * (1 + s) * gate.mean_angle
                    )
                    st = new.core.state(s, L[0])
                    return (
                        direct
                        + st[Y]
                        + new.core.gamma
                        * (gate.native.beta[0] * st[G] + new.beta * (1 + s) * L[1])
                        / 3
                    )

                whole = quad(marginal, lower, 1)[0]
                assert abs(whole + new.core.state(lower, L[0])[Q]) < 3e-13
            end = fresh.states[-1] @ d
            for p, paper in (
                ((0.41, 2.14), True),
                ((-0.05, 1.76), False),
                ((-0.65, 2.01), False),
            ):
                wt, xi, eta = gate.native.window_label(p, paper)
                expected = (
                    end[Z] + wt * (1 - eta) * fresh.state(1 - xi, d)[Z]
                    if wt
                    else end[Z]
                )
                if not paper:
                    sg, v = gate.window(p)
                    expected += gate.eps * sg * (1 - v) * (2 * end[Z] - end[G])
                assert (
                    abs(new.old_change(p, paper, L) - new.core.gamma * expected) < 1e-36
                )
            image, _ = project([new], [L], box, 160, 90)
            area = np.prod([b - a for a, b in (*face.box, *box)])
            assert abs(image.mean(dtype=np.float64) * area - read) < 1e-7 * abs(read)
            print(
                "edge / input / old and complementary clip / hidden paper / image check",
                edge,
                source,
                old.core.clip(box, old_L[0]),
                read,
                new.old_change((0.41, 2.14), True, L),
                image.mean(dtype=np.float64) * area,
            )
    elapsed = []
    for _ in range(101):
        t = perf_counter_ns()
        complement(old, 0.2)
        elapsed.append((perf_counter_ns() - t) / 1000)
    tracemalloc.start()
    complement(old, 0.2)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "two-boundary rebuild us / traced bytes / new exponentials",
        median(elapsed),
        peak,
        0,
    )


if __name__ == "__main__":
    verify()
