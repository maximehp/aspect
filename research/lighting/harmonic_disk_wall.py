"""Exact whole-disk action on harmonic light and two wall edits on a scalar diffuse paper."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise
from math import comb
from time import perf_counter

import mpmath as mp

from .disk_return_moments import val
from .native_wall_quadratic import Pair
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import scene


def complex_point(p):
    return mp.mpc(*map(val, p))


def disk_action(p, o, R, h):
    """Return the native disk view and its single interior harmonic evaluation argument."""
    z = complex_point(p) - complex_point(o)
    r = abs(z) ** 2
    a = val(h) ** 2 + r - val(R) ** 2
    D = mp.hypot(a, 2 * val(R) * val(h))
    scale = 2 * val(R) ** 2 / (a + 2 * val(R) ** 2 + D)
    v = 2 * val(R) ** 2 * val(h) ** 2 / (D * (D + a)) if a > 0 else (1 - a / D) / 2
    return v, scale, z * scale / val(R)


def polygon_action(p, o, R, h, box, coeff):
    """Evaluate the Cauchy–Green primitive along counterclockwise chart edges.

    Input is the complex analytic polynomial in (w-o)/R. Its real and imaginary
    parts are two complete physical fields with the same primitive.
    """
    target, center = complex_point(p), complex_point(o)
    radius, H = val(R), val(h)
    pg = tuple(map(complex_point, rectangle(box)))
    result = 0
    for a, b in zip(pg, pg[1:] + pg[:1]):
        e = b - a
        z, d = (a - center) / radius, e / radius
        # Expand the holomorphic source along this physical edge.
        f = [
            sum(
                coeff[k] * comb(k, i) * z ** (k - i) * d**i
                for k in range(i, len(coeff))
            )
            for i in range(len(coeff))
        ]
        s = a - target
        num = [
            e * (s.conjugate() * u + e.conjugate() * v)
            for u, v in zip([*f, 0], [0, *f])
        ]
        den = [H * H + abs(s) ** 2, 2 * (s * e.conjugate()).real, abs(e) ** 2]
        for j in reversed(range(2, len(num))):
            weight = num[j] / den[2]
            result += weight / (j - 1)
            num[j - 2] -= weight * den[0]
            num[j - 1] -= weight * den[1]
        re = -den[1] / (2 * den[2])
        height = mp.hypot(H, (s * e.conjugate()).imag / abs(e)) / abs(e)
        pole = mp.mpc(re, height)
        for q in (pole, pole.conjugate()):
            result += (
                (num[0] + q * num[1])
                / (den[2] * (q - q.conjugate()))
                * mp.log1p(-1 / q)
            )
    return result / (2j * mp.pi)


@dataclass(frozen=True)
class DiskEdits:
    geometry: Pair
    o: tuple
    R: object
    degree: int
    k: object

    @classmethod
    def compile(cls, data, degree=2):
        g = Pair.compile(data)
        o = tuple((a + b) / 2 for a, b in g.P)
        R = F(43, 25)
        assert degree >= 1 and all(a <= v - R < v + R <= b for v, (a, b) in zip(o, g.W))
        r2 = sum((b - a) ** 2 / 4 for a, b in g.P)
        d = R**2 - r2 - g.gap**2
        assert d > 0
        # 1-v <= h²R²/(R²-r²-h²)^2; 1-b <= h²/(R²-r²-h²).
        k = 1 - g.gap**2 * R**2 / d**2 - degree * g.gap**2 / d
        assert k > 0
        return cls(g, o, R, degree, k)

    def harmonic(self, w):
        return ((complex_point(w) - complex_point(self.o)) / val(self.R)) ** self.degree

    def in_disk(self, w):
        return sum((v - a) ** 2 for v, a in zip(w, self.o)) <= self.R**2

    def albedo(self, p, channel):
        v, b, _ = disk_action(p, self.o, self.R, self.geometry.gap)
        return val(self.geometry.paper_rgb[channel] * self.k) / (v * b**self.degree)

    def field(self, p, is_paper, ax, ay, channel=0):
        factor = (
            val(self.k * self.geometry.paper_rgb[channel])
            if is_paper
            else int(self.in_disk(p))
        )
        z = self.harmonic(p)
        return 1 + factor * (ax * z.real + ay * z.imag)

    def drive(self, p, is_paper, ax, ay, channel=0):
        g = self.geometry
        if is_paper:
            return 1 - self.albedo(p, channel) * g.wall_to_paper(*map(float, p))
        hg = polygon_action(p, self.o, self.R, g.gap, g.P, [0] * self.degree + [1])
        kernel = val(g.paper_rgb[channel] * g.wall_rgb[channel] * self.k)
        delta = self.in_disk(p) * self.harmonic(p) - kernel * hg
        return (
            1
            - val(g.wall_rgb[channel]) * g.paper_to_wall(*map(float, p))
            + ax * delta.real
            + ay * delta.imag
        )

    def clip(self, box, ax, ay, channel=0):
        # Normal camera within the gap. Every paper point is inside the wall disk.
        a, b = (
            complex_point(v) - complex_point(self.o)
            for v in (rectangle(box)[0], rectangle(box)[2])
        )
        m = self.degree
        Z = 0
        for j in range(m + 1):
            Z += (
                comb(m, j)
                * 1j**j
                * (b.real ** (m - j + 1) - a.real ** (m - j + 1))
                / (m - j + 1)
                * (b.imag ** (j + 1) - a.imag ** (j + 1))
                / (j + 1)
            )
        Z /= val(self.R) ** m
        return (b.real - a.real) * (b.imag - a.imag) + val(
            self.geometry.paper_rgb[channel] * self.k
        ) * (ax * Z.real + ay * Z.imag)


def verify():
    import numpy as np
    from scipy.integrate import dblquad

    data = scene()
    sys = DiskEdits.compile(data)
    g = sys.geometry
    o = sys.o
    H, R = float(g.gap), float(sys.R)

    def direct_disk(p, func):
        # Polar coordinates about the source axis. Split at the closest radius
        # and angle. This is solely independent verification of the residue.
        z = complex(*map(float, p)) - complex(*map(float, o))
        theta = np.angle(z) if z else 0.566
        breaks = sorted({0.0, R, min(R, abs(z))})
        total = 0
        for a, b in pairwise(breaks):

            def integrand(t, r, imag):
                w = r * np.exp(1j * (theta + t))
                f = func(w / R)
                return (
                    (f.imag if imag else f.real)
                    * r
                    * H**2
                    / (np.pi * (H**2 + abs(w - z) ** 2) ** 2)
                )

            for imag in (False, True):
                total += (1j if imag else 1) * sum(
                    dblquad(
                        lambda t, r, im=imag: integrand(t, r, im),
                        a,
                        b,
                        t0,
                        t1,
                        epsabs=2e-11,
                        epsrel=2e-10,
                    )[0]
                    for t0, t1 in ((-np.pi, 0), (0, np.pi))
                )
        return total

    for p in (
        (F(1, 4), F(194, 100)),
        (F(-51, 100), F(261, 100)),
        (F(301, 100), F(177, 100)),
    ):
        v, _, node = disk_action(p, o, sys.R, g.gap)
        for f in (lambda z: z**2, lambda z: np.exp((0.4 + 0.6j) * z) / (1.7 - z)):
            expected = complex(v) * f(complex(node))
            ref = direct_disk(p, f)
            assert abs(expected - ref) < 2e-10, (expected, ref)
        print(
            "disk read at",
            tuple(map(float, p)),
            "mass / node",
            float(v),
            complex(node),
            flush=True,
        )
    print(
        "scalar paper bound / actual corner and centre relative BRDF",
        float(sys.k),
        float(sys.albedo(tuple(q[0] for q in g.P), 0) / val(g.paper_rgb[0])),
        float(sys.albedo(o, 0) / val(g.paper_rgb[0])),
        flush=True,
    )
    p = (F(-51, 100), F(261, 100))
    w = (F(11, 100), F(209, 100))
    clip = ((F(-56, 100), F(-46, 100)), (F(251, 100), F(265, 100)))
    # The min intensity certificate holds across the entire wall for all tested edits.
    assert 1 - max(g.wall_rgb) > F(1, 10) * (
        1 + max(a * b for a, b in zip(g.wall_rgb, g.paper_rgb)) * sys.k
    )
    x0, x1 = map(float, g.P[0])
    y0, y1 = map(float, g.P[1])
    wx, wy = map(float, w)
    coc = complex(*map(float, o))

    def spot(y, x):
        Z = (complex(x, y) - coc) / R
        return Z**2 * H**2 / (np.pi * (H * H + (x - wx) ** 2 + (y - wy) ** 2) ** 2)

    ref = 0j
    for imag in (False, True):
        ref += (1j if imag else 1) * sum(
            dblquad(
                lambda y, x, im=imag: spot(y, x).imag if im else spot(y, x).real,
                l,
                r,
                bot,
                top,
                epsabs=2e-11,
            )[0]
            for l, r in ((x0, wx), (wx, x1))
            for bot, top in ((y0, wy), (wy, y1))
        )
    projection = polygon_action(w, o, sys.R, g.gap, g.P, [0, 0, 1])
    assert abs(projection - ref) < 2e-11
    for ax, ay in (
        (F(0), F(0)),
        (F(1, 10), F(0)),
        (F(0), F(1, 10)),
        (F(-3, 50), F(2, 25)),
    ):
        ax, ay = val(ax), val(ay)
        for i in range(3):
            v, _, node = disk_action(p, o, sys.R, g.gap)
            irradiance = g.wall_to_paper(*map(float, p)) + v * (
                ax * (node**2).real + ay * (node**2).imag
            )
            assert abs(
                sys.field(p, True, ax, ay, i)
                - sys.drive(p, True, ax, ay, i)
                - sys.albedo(p, i) * irradiance
            ) < mp.mpf("1e-35")
            wp = g.paper_to_wall(*map(float, w)) + val(g.paper_rgb[i] * sys.k) * (
                ax * projection.real + ay * projection.imag
            )
            assert abs(
                sys.field(w, False, ax, ay, i)
                - sys.drive(w, False, ax, ay, i)
                - val(g.wall_rgb[i]) * wp
            ) < mp.mpf("1e-35")
        start = perf_counter()
        obs = sys.clip(clip, ax, ay)
        print(
            "wall controls / fixed paper supply / wall / hidden paper / paper clip",
            *[
                mp.nstr(v, 13)
                for v in (
                    ax,
                    ay,
                    sys.drive(p, True, ax, ay),
                    sys.field(w, False, ax, ay),
                    sys.field(p, True, ax, ay),
                    obs,
                )
            ],
            "clip and field-read ms",
            round((perf_counter() - start) * 1000, 4),
            flush=True,
        )


if __name__ == "__main__":
    with mp.workdps(45):
        verify()
