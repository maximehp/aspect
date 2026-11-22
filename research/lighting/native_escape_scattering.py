"""A reciprocal, power-preserving escape-direction edit detected by an ordinary reflector."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import hypot, prod

import mpmath as mp
import numpy as np

from .conic_solid_angle import solid_angle
from .native_residual_disk import Reflector
from .native_wall_outline import compact_edges
from .rectangle_lamp_program import local_moments, rectangle
from .studio_lamp_certificate import rectangles, scene
from .unit_power_native_port import PowerPort


@dataclass(frozen=True)
class Material:
    port: PowerPort
    box: tuple
    light: tuple
    H: Fr
    strength: Fr
    power: tuple
    lit_angle: float

    @classmethod
    def compile(cls, port, data):
        g = port.support.g
        box = ((Fr(-3, 10), Fr(5, 2)), (Fr(1, 25), Fr(2, 5)))
        l = data["lamp"]
        H = l[2] - next(
            s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
        )
        assert all(
            state == "clear"
            for name, state in rectangles(data, box).items()
            if name != "north-wall"
        )
        eta = Fr(1, 2)
        distance = g.P[1][0] - box[1][1]
        cap = (
            prod(r - l for l, r in g.P) * g.gap**2 / (3 * (g.gap**2 + distance**2) ** 2)
        )
        assert eta < 1 - cap
        # A and its half-turn cannot see paper; the two B lobes project beyond it.
        assert box[1][1] + g.gap * Fr(3, 4) < g.P[1][0] and 3 > g.P[1][1]
        assert 2 * box[1][1] - 3 < g.P[1][0]
        assert all(
            cls.A(tuple((q - v) / H for q, v in zip(l, w))) == 1 for w in product(*box)
        )
        f = port.support
        # The full escape cone for positive B contains EVERY ray to the original
        # disk and is fixed from the native chart before the new face is chosen.
        ry = f.center[1] - f.radius
        rz = f.center[2] + f.nx * f.radius
        assert box[1][1] + g.gap * (ry - box[1][1]) / rz > 3
        assert (3 - box[1][1]) / g.gap > 1
        omega = float(local_moments(rectangle(box), box, l[:2], H)[0]) * float(
            prod(r - a for a, r in box)
        )
        return cls(port, box, l, H, eta, tuple(data["rgb"]), omega)

    @staticmethod
    def A(uv):
        def plus(x, y):
            return -Fr(3, 2) <= x <= -Fr(17, 20) and Fr(3, 5) <= y <= Fr(3, 4)

        x, y = uv
        return int(plus(x, y)) - int(plus(-x, -y))

    def B(self, w, uv):
        cut = (3 - w[1]) / self.port.support.g.gap
        return int(uv[1] >= cut) - int(uv[1] <= -cut)

    def inside(self, w):
        return all(l <= v <= r for v, (l, r) in zip(w, self.box))

    def relative(self, w, incident, outgoing):
        if not self.inside(w):
            return 1.0
        d = self.port.residual(w, False, 0)
        return 1 + float(self.strength) / d * (
            self.A(incident) * self.B(w, outgoing)
            + self.B(w, incident) * self.A(outgoing)
        )

    def bulb(self, w, j):
        if not self.inside(w):
            return 0.0
        g = self.port.support.g
        D = float(self.H) ** 2 + sum(
            (float(a) - float(b)) ** 2 for a, b in zip(w, self.light)
        )
        return float(g.wall_rgb[j] * self.power[j] * self.H) / D**1.5

    def bare_read_change(self, j):
        return (
            float(self.port.support.g.wall_rgb[j] * self.strength * self.power[j])
            * self.lit_angle
        )

    def wall_change(self, w, uv, j, delta_m, new_m):
        rho = float(self.port.support.g.wall_rgb[j])
        value = rho * delta_m
        if self.inside(w):
            d = self.port.residual(w, False, j)
            value += float(self.strength) * (
                self.bulb(w, j) * self.B(w, uv) / d + rho * new_m * self.A(uv)
            )
        return value


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx
    from scipy.integrate import dblquad

    data = scene()
    port = PowerPort.freeze(data)
    with ctx.workprec(180), mp.workdps(45):
        material = Material.compile(port, data)
        omega = float(solid_angle(compact_edges(), material.light[:2], material.H))
    (l, r), (b, t) = material.box
    w = tuple((a + z) / 2 for a, z in material.box)
    A = tuple((q - v) / material.H for q, v in zip(material.light, w))
    B = (0, (3 - material.box[1][0]) / port.support.g.gap + 1)
    target = (0, 0)
    for i, o in product(
        (A, B, tuple(-z for z in A), tuple(-z for z in B), target), repeat=2
    ):
        ratio = material.relative(w, i, o)
        assert ratio > 0 and ratio == material.relative(w, o, i)
        if i == target or o == target:
            assert ratio == 1
    faces = (
        Reflector(
            0.012,
            -0.008,
            0.11,
            5 / 13,
            12 / 13,
            ((-0.026, 0.021), (-0.014, 0.024)),
            4.0,
        ),
        Reflector(
            -0.009,
            0.01,
            0.13,
            -7 / 25,
            24 / 25,
            ((-0.018, 0.029), (-0.021, 0.012)),
            -3.0,
        ),
    )
    g = port.support.g
    for j in range(3):
        change = material.bare_read_change(j)
        # Independent receiver-weighted physical angular material and actual light.
        check = dblquad(
            lambda y, x, j=j: (
                port.residual((x, y), False, j)
                * material.bulb((x, y), j)
                * (
                    material.relative(
                        (x, y),
                        tuple(
                            (float(q) - v) / float(material.H)
                            for q, v in zip(material.light, (x, y))
                        ),
                        B,
                    )
                    - 1
                )
            ),
            float(l),
            float(r),
            float(b),
            float(t),
        )[0]
        assert np.isclose(change, check, rtol=3e-14, atol=0)
        original = float(g.wall_rgb[j] * material.power[j]) * omega
        for face in faces:
            obj = face.prepare(port)
            cp = tuple((a + 0.13 * (z - a), a + 0.77 * (z - a)) for a, z in face.box)
            for gain in (0.32, 0.70):
                rd, dm = obj.settle(change, gain, j)
                base, m0 = obj.settle(original, gain, j)
                new, m1 = obj.settle(original + change, gain, j)
                assert np.isclose(new, rd + base, rtol=4e-16)
                assert np.isclose(m1, m0 + dm, rtol=4e-16, atol=0)
                # The impedance of each wall cone and the ordinary diffuse
                # feedback are unchanged when both incident and outgoing rays see the disk.
                assert material.relative(w, B, B) == 1.0
                fresh = np.linalg.solve(
                    [[1, -port.D[j]], [-gain * port.strength**2 * obj.overlap, 1]],
                    [change, 0],
                )
                assert np.allclose(fresh, (rd, dm), rtol=3e-15, atol=0)
                aw = material.wall_change(w, A, j, dm, m1)
                other = material.wall_change(w, tuple(-v for v in A), j, dm, m1)
                assert (
                    aw > 0 > other
                    and material.wall_change(w, target, j, dm, m1)
                    == float(g.wall_rgb[j]) * dm
                )
                if gain == 0.70 and j == 0:
                    projected = float((r - l) * (t - b)) / hypot(
                        1, hypot(*map(float, A))
                    )
                    print(
                        "real bulb / added disk drive, fraction, absolute & changed new clip / hidden paper change / +/-A wall clips",
                        change,
                        change / original,
                        obj.clip(cp, new, gain),
                        obj.clip(cp, rd, gain),
                        dm,
                        aw * projected,
                        other * projected,
                    )
    times = []
    for _ in range(301):
        start = perf_counter_ns()
        rd, dm = obj.settle(change, 0.70, 2)
        obj.clip(cp, rd, 0.70)
        material.wall_change(w, A, 2, dm, m1)
        times.append((perf_counter_ns() - start) / 1000)
    tracemalloc.start()
    rd, dm = obj.settle(change, 0.70, 2)
    obj.clip(cp, rd, 0.70)
    material.wall_change(w, A, 2, dm, m1)
    _, pk = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("gain update + two reads us / bytes", median(times), pk)


if __name__ == "__main__":
    verify()
