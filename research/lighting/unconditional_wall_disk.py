"""A positive ordinary diffuse floor for every direction pair on the active wall disk."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from time import perf_counter

import mpmath as mp
import sympy as sp

from .disk_mixed_wall import native_crossing, prepare, profile, shape
from .disk_return_moments import footprint, val
from .studio_lamp_certificate import read, rectangles, scene


def passive(g):
    h, R = g.gap, g.radius
    # The square of half-width h/4 lies on the actual paper.
    assert all(a < o - h / 4 < o + h / 4 < b for o, (a, b) in zip(g.center, g.paper))
    assert (Fr(71, 50) / 4 + R / h) ** 2 < Fr(2, 5)
    # On this square g >= 9/16, K >= 1/(2 pi h^2).
    # On the plane g <= 16/15 and the native kernel has total mass one.
    lower = Fr(9, 128) * Fr(7, 22)
    native_scale = Fr(1, 65536) * Fr(1, 64) / 128
    assert native_scale / lower < Fr(1, 65536 * 64)
    # beta <= (q t + ratio/(|B| alpha))/(1-q ratio alpha Z).
    # Z <= 16/15 |B|, alpha |B| = R^2/(32h^2).
    ratio = Fr(1, 65536)
    q = g.paper_gain * g.wall_gain
    As = R**2 / (32 * h**2)
    cap = (q * native_scale + ratio / As) / (1 - q * ratio * As * Fr(16, 15))
    # Positivity of beta also uses alpha N < 1/(area alpha), with N <= (16h/21)^2.
    assert Fr(16, 21) ** 2 / 96 < 1 / As
    _, radii = shape(g)
    for j in range(len(radii) - 1):
        lo = 0 if j == 0 else Fr(2) ** (j - 1)
        hi = Fr(2) ** j
        assert cap * (R / h) ** 2 / (1 + max(0, lo - R / h) ** 2) ** 2 < Fr(
            1, 64 * 16**j
        )
        assert Fr(16, 15 * 16**j) * (1 + (Fr(71, 50) * hi + R / h) ** 2) ** 2 <= 16
    return Fr(15, 16) * native_scale, native_scale / lower


@dataclass(frozen=True)
class Coating:
    geometry: object
    pieces: tuple
    alpha: object
    beta: object
    mass: object
    response: object
    ordinary: object
    ratio: object
    external: object

    @classmethod
    def compile(cls, g):
        passive(g)
        pieces, N, Z, *_ = prepare(g)
        q = val(g.paper_gain * g.wall_gain)
        area = mp.pi * val(g.radius) ** 2
        alpha = 1 / (32 * mp.pi * val(g.gap) ** 2)
        ratio = val(Fr(1, 65536))
        outside = val(Fr(1, 64))
        t = ratio * outside / 128
        beta = (q * t + ratio / (area * alpha) - q * ratio * alpha * N) / (
            1 - q * ratio * alpha * Z
        )
        mass = alpha * (N - beta * Z)
        response = q * area * alpha / (1 - q * area * alpha * mass)
        return cls(g, pieces, alpha, beta, mass, response, t, ratio, outside)

    def paper_shape(self, p):
        return profile(
            *(val(v - o) for v, o in zip(p, self.geometry.center)), self.geometry
        )

    def crossing(self, w):
        return native_crossing(
            *(val(v - o) for v, o in zip(w, self.geometry.center)),
            self.pieces,
            self.geometry,
        )

    def lobe(self, w, intercept, native_weight):
        g = self.geometry
        H = val(g.gap)
        ds = sum(val(a - b) ** 2 for a, b in zip(intercept, w))
        if all(a <= v <= b for v, (a, b) in zip(intercept, g.paper)):
            A = self.alpha * (
                self.paper_shape(intercept)
                - self.beta * footprint(intercept, g.center, g.gap, g.radius)
            )
            K = H**2 / (mp.pi * (H**2 + ds) ** 2)
            return A / K, 0
        mu = H / mp.sqrt(H**2 + ds)
        return min(mp.mpf(".5"), self.external / mu**3), max(
            0, min(mp.mpf(".125"), self.ratio * self.external / mu**3) - native_weight
        )

    def full(self, point, w, output, lamp):
        g = self.geometry
        # A source in this clear class contributes the selected scalar independent of its lateral position.
        supplied = val(g.intensity) * self.external / val(g.height) ** 2
        C = self.response * supplied
        P = C * self.paper_shape(point)
        if sum((a - o) ** 2 for a, o in zip(w, g.center)) > g.radius**2:
            return P, 0
        v = self.crossing(w)
        tau = self.ordinary / v
        lo, jo = self.lobe(w, output, tau)
        lp = tuple(a + g.gap / g.height * (b - a) for a, b in zip(w, lamp))
        ll, jl = self.lobe(w, lp, tau)
        h = val(g.height)
        actual = (
            val(g.intensity)
            * h
            / (h * h + sum(val(a - b) ** 2 for a, b in zip(w, lamp))) ** mp.mpf("1.5")
        )
        # Contract the physical BRDF separately against the actual lamp and paper inputs.
        W = val(g.wall_gain) * (
            (tau + jo) * C * v + lo * C * self.mass + (tau + jo + jl + lo * ll) * actual
        )
        return P, W


def verify():
    data = scene()
    g, _, _ = read(data=data)
    # Move the actual lamp in azimuth without touching the already manufactured material.
    lx, ly, lz = data["lamp"]
    other = dict(data, lamp=(lx + Fr(1, 50), ly, lz))
    support = tuple((a - g.radius, a + g.radius) for a in g.center)
    for source in (data, other):
        assert set(rectangles(source, support).values()) == {
            "clear",
            "receiving endpoint",
        }
        h = g.height
        min_mu6 = (
            h
            * h
            / (
                h * h
                + sum(
                    max((z - l) ** 2 for z in ends)
                    for ends, l in zip(support, source["lamp"])
                )
            )
        ) ** 3
        assert min_mu6 > Fr(1, 32) ** 2
        # The largest h-plane intercept in x still lies strictly outside the paper footprint.
        assert (
            max(support[0]) + g.gap / h * (source["lamp"][0] - max(support[0]))
            < g.paper[0][0]
        )
    t0 = perf_counter()
    coating = Coating.compile(g)
    print(
        "native material fraction bounds",
        *[float(x) for x in passive(g)],
        "prep sec",
        perf_counter() - t0,
        flush=True,
    )
    a = sp.Symbol("a", positive=True)
    q, B, N, Z, r, t = sp.symbols("q B N Z r t", positive=True)
    beta = (q * t + r / (B * a) - q * r * a * N) / (1 - q * r * a * Z)
    mass = a * (N - beta * Z)
    gain = q * B * a / (1 - q * B * a * mass)
    assert sp.cancel(gain - q * B * a * (gain * mass + 1)) == 0
    assert sp.cancel(beta * gain - q * (t * gain + r)) == 0
    area = mp.pi * val(g.radius) ** 2
    q = val(g.paper_gain * g.wall_gain)
    supplied = val(g.intensity) * coating.external / val(g.height) ** 2
    C = coating.response * supplied
    # Fresh simultaneous amplitudes of the two real directional fields emitted toward P.
    # Paper=Cg forces the ordinary and selected wall components U=t*C+r*drive,V=M*C+drive;
    # independently check their reconstruction on the entire basis (g,z).
    U = coating.ordinary * C + coating.ratio * supplied
    V = coating.mass * C + supplied
    assert abs(C - q * area * coating.alpha * V) + abs(
        q * U - C * coating.beta
    ) < mp.mpf("1e-42")
    print(
        "red shape amplitude",
        mp.nstr(C, 17),
        "native internal round-trip coefficient",
        mp.nstr(q * coating.ordinary, 11),
        flush=True,
    )
    old = []
    for source in (data, other):
        light = source["lamp"][:2]
        w = g.center
        v = coating.crossing(w)
        for intercept in (g.center, (Fr(3), Fr(3))):
            p, wall = coating.full(g.center, w, intercept, light)
            lo, jo = coating.lobe(w, intercept, coating.ordinary / v)
            h = val(g.height)
            d = (
                val(g.intensity)
                * h
                / (h * h + sum(val(a - b) ** 2 for a, b in zip(w, light)))
                ** mp.mpf("1.5")
            )
            expected = val(g.wall_gain) * (U + lo * V + jo * (C * v + d))
            assert abs(wall - expected) < mp.mpf("1e-42")
            old.append(wall)
            print("paper / wall", mp.nstr(p, 15), mp.nstr(wall, 15), flush=True)
    assert abs(old[0] - old[2]) < mp.mpf("1e-42") and old[1] != old[3]
    # Regional projection of the recovered native-paper field via exact polynomial primitives.
    from .window_weighted_exchange import tent_moment

    clip = ((Fr(-61, 100), Fr(-29, 50)), (Fr(184, 100), Fr(186, 100)))
    valclip = C * sum(
        val(tent_moment(g.center, (rad, rad), clip, 1)) / 16**j
        for j, rad in enumerate(shape(g)[1])
    )
    print("native paper clip", mp.nstr(valclip, 18), flush=True)


if __name__ == "__main__":
    with mp.workdps(43):
        verify()
