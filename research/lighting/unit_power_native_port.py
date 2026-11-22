"""An unfiltered four-centimetre cavity's physical response to unit-power wall lights."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import pairwise
from math import prod

import numpy as np

from .native_residual_disk import Front, Reflector
from .uniform_wall_exitance import WallLight, mass


@dataclass(frozen=True)
class PowerPort:
    support: Front
    D: tuple

    @classmethod
    def freeze(cls, data):
        support = Front.freeze(data)
        g = support.g
        wp = mass(g.P, g.W, float(g.gap))
        area_w, area_p = (prod(float(r - l) for l, r in box) for box in (g.W, g.P))
        response = tuple(
            float(rw) * area_w + area_p / float(rp) - 2 * float(rw) * wp
            for rw, rp in zip(g.wall_rgb, g.paper_rgb)
        )
        return cls(support, response)

    @property
    def radius(self):
        return self.support.radius

    @property
    def strength(self):
        return self.support.strength

    def residual(self, p, paper, channel):
        g = self.support.g
        if paper:
            return 1 / float(g.paper_rgb[channel]) - float(
                g.wall_rgb[channel]
            ) * g.wall_to_paper(*p)
        return 1 - g.paper_to_wall(*p)

    def front_lobe(self, local, target, paper, channel):
        return self.residual(target, paper, channel) / self.support.kernel(
            local, target, paper
        )

    def observe(self, mean_power):
        return mean_power * float(prod(r - l for l, r in self.support.g.W))


@dataclass(frozen=True)
class Closed:
    light: WallLight
    attachment: object
    gain: float
    j: int
    read: float
    reaction: float

    @classmethod
    def settle(cls, port, light, face, gain, j):
        attachment = face.prepare(port)
        read, reaction = attachment.settle(port.observe(1.0), gain, j)
        return cls(light, attachment, gain, j, read, reaction)

    def paper(self, p):
        return self.light.paper(p, self.j) + self.reaction

    def wall(self, w, intercept):
        return (
            self.light.ray(w, intercept, self.j)
            + float(self.light.g.wall_rgb[self.j]) * self.reaction
        )

    def paper_clip(self, box):
        mid = tuple(float((r + l) / 2) for l, r in box)
        if not all(a <= l < r <= b for (a, b), (l, r) in zip(self.light.g.P, box)):
            raise ValueError("Clip outside actual paper")
        return float(prod(r - l for l, r in box)) * self.paper(mid)

    def new_clip(self, box):
        return self.attachment.clip(box, self.read, self.gain)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from .studio_lamp_certificate import scene

    data = scene()
    t = perf_counter_ns()
    port = PowerPort.freeze(data)
    prep = (perf_counter_ns() - t) / 1e6
    g = port.support.g
    lights = [
        WallLight.compile(g, *v) for v in ((Fr(0), Fr(0)), (Fr(1, 20), Fr(-1, 20)))
    ]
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
    p = (0.69, 2.44)
    w = (-0.2, 1.75)
    box = ((Fr(1, 5), Fr(7, 10)), (Fr(9, 5), Fr(5, 2)))
    wp = mass(g.P, g.W, float(g.gap))
    # Check Fubini's correction integral against the actual spatial function used by the emitter.
    nodes, weights = np.polynomial.legendre.leggauss(32)
    breaks = [
        sorted({float(z) + s * float(g.gap) for z in row for s in (-1, 1)})
        for row in g.P
    ]
    for light in lights:
        result = 0.0
        for a, b in pairwise(breaks[0]):
            for c, d in pairwise(breaks[1]):
                for i, xx in enumerate(nodes):
                    for j, yy in enumerate(nodes):
                        result += (
                            weights[i]
                            * weights[j]
                            * (b - a)
                            * (d - c)
                            / 4
                            * light.correction_flux(
                                ((a + b + (b - a) * xx) / 2, (c + d + (d - c) * yy) / 2)
                            )
                        )
        check = float(prod(r - l for l, r in g.P)) * (1 + light.beta) - wp
        assert abs(result - check) < 2e-9
        for face in faces:
            cp = tuple((a + 0.13 * (b - a), a + 0.77 * (b - a)) for a, b in face.box)
            for gain in (0.32, 0.70):
                for j in range(3):
                    s = Closed.settle(port, light, face, gain, j)
                    a = s.attachment
                    rhs = port.observe(1.0)
                    fresh = np.linalg.solve(
                        [[1, -port.D[j]], [-gain * port.strength**2 * a.overlap, 1]],
                        [rhs, 0],
                    )
                    assert np.allclose(fresh, [s.read, s.reaction], rtol=3e-15, atol=0)
                    # Original old-face incident balances include the actual directional wall drive.
                    rw, rp = float(g.wall_rgb[j]), float(g.paper_rgb[j])
                    paper = rp * (
                        light.shape(p)
                        + rw * g.wall_to_paper(*p) * s.reaction
                        + port.residual(p, True, j) * s.reaction
                    )
                    wall = (
                        light.ray(w, None, j, emission=True)
                        + light.wall_reflection(w, j)
                        + rw
                        * s.reaction
                        * (g.paper_to_wall(*w) + port.residual(w, False, j))
                    )
                    assert np.isclose(paper, s.paper(p), rtol=3e-15) and np.isclose(
                        wall, s.wall(w, None), rtol=3e-15
                    )
                    assert np.isclose(
                        s.paper_clip(box),
                        float(prod(r - l for l, r in box))
                        * sum(s.paper((x, y)) for x in box[0] for y in box[1])
                        / 4,
                        rtol=3e-15,
                    )
            print(
                "beta / physical old read / hidden paper / old clipped paper / new clip / repeated native increment",
                light.beta,
                s.read,
                s.paper(p),
                s.paper_clip(box),
                s.new_clip(cp),
                s.reaction,
            )
        print(
            "old exitance correction integral / separately integrated value",
            check,
            result,
        )
    ticks = []
    for _ in range(301):
        start = perf_counter_ns()
        s = Closed.settle(port, lights[0], faces[1], 0.32, 0)
        s.paper(p)
        s.new_clip(cp)
        ticks.append((perf_counter_ns() - start) / 1000)
    tracemalloc.start()
    s = Closed.settle(port, lights[0], faces[1], 0.32, 0)
    s.paper(p)
    s.new_clip(cp)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "bare geometry incl supported mounting ms / installation + two reads us / traced bytes",
        prep,
        median(ticks),
        peak,
    )


if __name__ == "__main__":
    verify()
