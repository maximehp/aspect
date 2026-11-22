"""Prepare one whole bare-gap field from a finite sum of authored bilinear rectangles."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import product
from math import atan, fsum, hypot, log, pi
from statistics import median
from time import perf_counter_ns


@dataclass(frozen=True)
class CornerField:
    gap: float
    corners: tuple

    @classmethod
    def compile(cls, pieces, gap):
        coeffs = defaultdict(lambda: [0, 0, 0, 0])
        for bounds, ((a, b), (c, d)), weight in pieces:
            for i, j in product(range(2), repeat=2):
                u, v = bounds[0][i], bounds[1][j]
                sign = weight * (-1) ** (i + j)
                # Taylor coefficients about the vertex; rational cancellations precede conversion.
                f, g = a + b * u, c + d * v
                for k, co in enumerate((f * g, b * g, f * d, b * d)):
                    coeffs[u, v][k] += sign * co
        return cls(
            float(gap),
            tuple(
                tuple(map(float, (u, v, *co)))
                for (u, v), co in coeffs.items()
                if any(co)
            ),
        )

    def __call__(self, x, y):
        H = self.gap
        h2 = H * H

        def corner(vertex):
            u, v, n, b, c, d = vertex
            U, V = u - x, v - y
            ru, rv = hypot(H, U), hypot(H, V)
            av, au = atan(V / ru) / ru, atan(U / rv) / rv
            at_receiver = n - b * U - c * V + d * U * V
            return at_receiver * (U * av + V * au) - h2 * (
                (b - d * V) * av + (c - d * U) * au + d * log(h2 + U * U + V * V) / 2
            )

        return fsum(map(corner, self.corners)) / (2 * pi)


def verify():
    import tracemalloc
    from fractions import Fraction as Fr

    import mpmath as mp

    from .disk_mixed_wall import native_crossing, prepare
    from .disk_return_moments import val
    from .studio_disk_handoff import disk_segment
    from .studio_lamp_certificate import ranges, read, scene
    from .tilted_mirror_handoff import Mirror

    def measured(f, count):
        times = []
        for _ in range(count):
            start = perf_counter_ns()
            result = f()
            times.append(perf_counter_ns() - start)
        tracemalloc.start()
        f()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        return result, round(median(times) / 1000, 3), peak

    def report(name, f, count):
        result, us, peak = measured(f, count)
        print(name, "median us", us, "incremental peak bytes", peak, flush=True)
        return result

    with mp.workdps(43):
        data = scene()
        boundary = ranges(next(s for s in data["sheets"] if s["id"] == "window-above"))
        lx, ly, _ = data["lamp"]
        slope = (boundary[1][0] - ly) / (boundary[0][0] - lx)
        ox = Fr(-597, 1000)
        o = (ox, ly + slope * (ox - lx) + Fr(3, 1000))
        g = report(
            "whole lamp-cone audit", lambda: read(o, data, window_cut=True)[0], 7
        )
        pieces, _, _, alpha, _, ag, response = report(
            "old material moments and preparation", lambda: prepare(g), 3
        )
        compiled = report(
            "compile exact signed corners for binary64 execution",
            lambda: CornerField.compile(pieces, g.gap),
            7,
        )
        print(
            "authored pieces / original corner visits / merged corners",
            len(pieces),
            4 * len(pieces),
            len(compiled.corners),
            flush=True,
        )
        omega = report("source spatial aperture", lambda: disk_segment(g, slope), 9)
        mirror = Mirror(
            Fr(1, 10),
            Fr(4, 5),
            Fr(3, 5),
            (Fr(-7, 1000), Fr(1, 125)),
            (Fr(-11, 1000), Fr(1, 100)),
        )

        def mount():
            mirror.certify(g)
            return mirror.exchange()

        exchange = report("attachment geometric compilation", mount, 11)
        wall_template = float(val(g.wall_gain) * alpha * ag)
        denominator = float(response * exchange) * wall_template
        lamp_amplitude = float(response * omega * val(g.intensity))

        def gain_edit(k):
            a = lamp_amplitude / (1 - k * denominator)
            return a, k * wall_template * a

        _, out = report("mirror gain edit", lambda: gain_edit(0.35), 1001)
        scale = float(
            val(mirror.down) * val(g.radius) ** 2 * (mp.pi / 6 + mp.sqrt(3) / 4)
        )
        report("prepared clipped mirror read", lambda: out * scale, 1001)
        observed = report(
            "ordinary paper-to-wall incident field",
            lambda: compiled(0.003, -0.005),
            101,
        )
        for X, Y in ((0.003, -0.005), (0, 0), (-0.008, 0.004), (0.009, 0)):
            result = native_crossing(val(X), val(Y), pieces, g)
            assert abs(compiled(X, Y) - float(result)) < 3e-12
        print("independently evaluated old corner expression", observed, flush=True)


if __name__ == "__main__":
    verify()
