"""An unmodified diffuse wall, two reciprocal paper ray branches and a diffuse lobe."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from time import perf_counter

import mpmath as mp
import sympy as sp

from .disk_return_moments import val
from .native_wall_quadratic import Pair, rectangle_field
from .paired_native_windows import intersection
from .polygon_lamp_moments import lamp_polygon
from .region_optics import _clip, rectangle_integral
from .studio_lamp_certificate import WallLamp, ranges, rectangles, scene, window_edge
from .surface_geometry import x, y


def area(box):
    return (box[0][1] - box[0][0]) * (box[1][1] - box[1][0])


def inside(p, box):
    return all(a <= z <= b for z, (a, b) in zip(p, box))


class Orbit:
    def __init__(self, data, channel=0):
        self.cavity = g = Pair.compile(data)
        self.lamp = WallLamp(data)
        self.light = tuple(map(sp.Rational, data["lamp"][:2]))
        wall = next(s for s in data["sheets"] if s["id"] == "north-wall")
        self.H = sp.Rational(data["lamp"][2] - wall["center"][2])
        self.power = val(data["rgb"][channel])
        self.rp, self.rw = map(val, (g.paper_rgb[channel], g.wall_rgb[channel]))
        self.q = self.rp * self.rw
        boundary = ranges(next(s for s in data["sheets"] if s["id"] == "window-above"))
        ox = sp.Rational(-597, 1000)
        lx, ly = self.light
        slope = (boundary[1][0] - ly) / (boundary[0][0] - lx)
        self.center = (ox, ly + slope * (ox - lx))
        self.radius = r = sp.Rational(g.gap) / 4
        self.U = tuple((o - r, o + r) for o in self.center)
        assert intersection(g.P, self.U) == self.U
        audit = rectangles(data, self.U)
        assert {k for k, v in audit.items() if v != "clear"} == {
            "north-wall",
            "window-above",
        }
        assert slope == window_edge(data, self.U)
        self.line = ly + slope * (x - lx) - y
        self.parts = []
        for i, j in product((-1, 1), repeat=2):
            box = tuple(
                (o - r, o) if s < 0 else (o, o + r) for o, s in zip(self.center, (i, j))
            )
            poly = (1 - i * (x - ox) / r) * (1 - j * (y - self.center[1]) / r) / 192
            self.parts.append((box, poly))
        self.gamma = 1 / (5 * mp.pi * val(g.gap) ** 2)
        self.kappa = self.q * self.gamma**2 * val(area(self.U)) / 2
        # The effective overlap is at least area(U)*K_min = 1/(9*pi).
        # Half of the albedo is reserved for a reciprocal diffuse lobe whose l <= 9/20.
        assert 9 * Fr(22, 7) / (
            192 * min(a * b for a, b in zip(g.paper_rgb, g.wall_rgb))
        ) < Fr(1, 2)
        self.low = rectangle_field((g.P[0], (g.P[1][0], self.center[1])), g.gap)
        self.high = rectangle_field((g.P[0], (self.center[1], g.P[1][1])), g.gap)

    def flip(self, box):
        return box[0], (2 * self.center[1] - box[1][1], 2 * self.center[1] - box[1][0])

    def mirror_point(self, w):
        return w[0], 2 * self.center[1] - w[1]

    def tent(self, w):
        return (
            mp.fprod(
                max(0, 1 - abs(val(v - o)) / val(self.radius))
                for v, o in zip(w, self.center)
            )
            / 192
        )

    def kernel(self, p, w):
        H = val(self.cavity.gap)
        return H**2 / (mp.pi * (H**2 + sum(val(v - z) ** 2 for v, z in zip(p, w))) ** 2)

    def directions(self, p, w):
        twin = self.mirror_point(w)
        lower, upper = (w, twin) if w[1] >= self.center[1] else (twin, w)
        overlap = self.low(*map(float, lower)) + self.high(*map(float, upper))
        f = self.tent(w)
        T = f / (2 * self.q * (1 + f))
        v = self.cavity.paper_to_wall(*map(float, w))
        return T / v, T / overlap * min(1, self.kernel(p, twin) / self.kernel(p, w))

    def spatial(self, region, weight, kind, shadow=()):
        if not region:
            return mp.mpf(0)
        if kind == "unit":
            return val(rectangle_integral(weight, *region))
        if kind == "ramp":
            return val(rectangle_integral(weight * (1 + x / 8 + y / 16), *region))
        (a, b), (c, d) = region
        quad = ((a, c), (b, c), (b, d), (a, d))
        poly = _clip(quad, self.line)
        if not poly:
            return mp.mpf(0)

        def value(pg):
            return lamp_polygon(pg, weight, self.light, self.H, power=-3) if pg else 0

        result = value(poly)
        if shadow:
            cut = poly
            for expr in (
                x - shadow[0][0],
                shadow[0][1] - x,
                y - shadow[1][0],
                shadow[1][1] - y,
            ):
                cut = _clip(cut, expr)
            result -= value(cut)
        return self.rw * self.power * val(self.H) * result

    def integral(self, box, kind, shadow=(), source_box=()):
        # Integral over box of R e. All queried regions lie inside the two-branch support.
        # For a rectangle indicator use its true reflected rectangle as the second source.
        def accumulate(region, weight):
            if source_box:
                hit = intersection(region, source_box)
                return self.spatial(hit, weight, "unit") if hit else 0
            return self.spatial(region, weight, kind, shadow)

        total = accumulate(box, sp.S.One)
        for domain, weight in self.parts:
            for section in (box, self.flip(box)):
                hit = intersection(section, domain)
                if hit:
                    total += accumulate(hit, weight / 2)
        return total

    def local_drive(self, w, kind, shadow=()):
        if kind == "unit":
            return mp.mpf(1)
        if kind == "ramp":
            return 1 + val(w[0]) / 8 + val(w[1]) / 16
        if not self.lamp.visible(w) or (shadow and inside(w, shadow)):
            return mp.mpf(0)
        H = val(self.H)
        return (
            self.rw
            * self.power
            * H
            / (H**2 + sum(val(v - z) ** 2 for v, z in zip(w, self.light)))
            ** mp.mpf("1.5")
        )

    def settle(self, kind, shadow=()):
        c = self.integral(self.U, kind, shadow)
        g = self.integral(self.U, "unit", source_box=self.U)
        return c / (1 - self.kappa * g)


@dataclass(frozen=True)
class Attached:
    old: object
    kind: str
    m: object
    k: object
    gamma: object
    added_mass: object
    kd: object
    V: tuple
    D: tuple
    shadow: tuple

    def wall(self, w):
        old = self.old
        if not inside(w, old.U):
            return old.local_drive(w, self.kind, self.shadow) / (
                1 - old.q * old.cavity.paper_to_wall(*map(float, w)) / 4
            )

        def incident(p):
            return (
                old.local_drive(p, self.kind, self.shadow)
                + old.kappa * self.m
                + self.kd * self.added_mass * inside(p, self.V)
            )

        first = incident(w)
        return first + old.tent(w) * (first + incident(old.mirror_point(w))) / 2

    def paper(self, p, w):
        old = self.old
        if not inside(w, old.cavity.W):
            return 0
        if not inside(w, old.U):
            return old.rp * self.wall(w) / 4
        a, b = old.directions(p, w)
        scattered = (
            old.gamma**2 * self.m / (2 * old.kernel(p, w)) if inside(p, old.U) else 0
        )
        return old.rp * (
            a * self.wall(w) + b * self.wall(old.mirror_point(w)) + scattered
        )

    def new_face(self, p, w):
        if not inside(p, self.D) or not inside(w, self.V):
            return 0
        return self.k * self.gamma**2 * self.added_mass / self.old.kernel(p, w)


def verify():
    data = scene()
    start = perf_counter()
    old = Orbit(data)
    U, g = old.U, old.cavity
    H11 = 1 / (1 - old.kappa * old.integral(U, "unit", source_box=U))
    print(
        "prepare old geometry and diffuse return ms",
        1000 * (perf_counter() - start),
        flush=True,
    )
    # Choose the new area, material aperture, and camera window only after freezing the old equations.
    R = sp.Rational
    D = ((R(-633, 1000), R(-622, 1000)), (R(1975, 1000), R(1984, 1000)))
    V = ((R(-603, 1000), R(-594, 1000)), (R(1959, 1000), R(1968, 1000)))
    assert not intersection(D, g.P) and intersection(U, V) == V and old.flip(V) != V
    z = g.gap
    s = tuple(
        tuple(l + old.H / (old.H - z) * (d - l) for d in ends)
        for ends, l in zip(D, old.light)
    )
    dif2 = sum(max((p - w) ** 2 for p in d for w in v) for d, v in zip(D, V))
    gamma = val(z) ** 2 / (2 * mp.pi * val(z * z + dif2) ** 2)
    region = ((R(-631, 1000), R(-623, 1000)), (R(1976, 1000), R(1983, 1000)))
    shift = (R(30, 1000), -R(16, 1000))
    cam = intersection(region, tuple(tuple(z - d for z in v) for v, d in zip(V, shift)))
    assert cam and cam != region
    normal = val(z) / mp.sqrt(val(z) ** 2 + sum(val(a) ** 2 for a in shift))
    Kcam = val(z) ** 2 / (mp.pi * (val(z) ** 2 + sum(val(a) ** 2 for a in shift)) ** 2)
    boxes = (U, V)
    gram = mp.matrix(
        [[old.integral(a, "unit", source_box=b) for b in boxes] for a in boxes]
    )
    assert mp.norm(gram - gram.T) < mp.mpf("1e-38")
    for kind in ("unit", "ramp", "lamp"):
        original = old.settle(kind)
        for k in (mp.mpf(".70"), mp.mpf(".35")):
            kd = k * old.rw * gamma**2 * val(area(D))
            drive = mp.matrix([old.integral(a, kind, s) for a in boxes])
            m0 = H11 * drive[0]
            new = (drive[1] + old.kappa * gram[1, 0] * m0) / (
                1 - kd * (gram[1, 1] + old.kappa * gram[1, 0] * H11 * gram[0, 1])
            )
            m = m0 + H11 * gram[0, 1] * kd * new
            fresh = mp.lu_solve(mp.eye(2) - gram * mp.diag([old.kappa, kd]), drive)
            assert mp.norm(fresh - mp.matrix([m, new])) < mp.mpf("1e-38")
            attached = Attached(old, kind, m, k, gamma, new, kd, V, D, s)
            wall = attached.wall
            test = (old.center[0], old.center[1] + R(1, 250))
            L = wall(test)
            twin = old.mirror_point(test)
            f = old.tent(test)
            T = f / (2 * old.q * (1 + f))
            assert abs(
                L
                - old.local_drive(test, kind, s)
                - old.q * T * (L + wall(twin))
                - old.kappa * m
                - kd * new * inside(test, V)
            ) < mp.mpf("1e-37")
            p = old.center
            paper = attached.paper(p, test)
            clip = k * gamma**2 * new * normal * val(area(cam)) / Kcam
            ray = tuple((a + b) / 2 for a, b in cam)
            assert abs(
                clip
                - attached.new_face(ray, tuple(a + b for a, b in zip(ray, shift)))
                * normal
                * val(area(cam))
            ) < mp.mpf("1e-38")
            for outside in ((R(-1), R(6, 5)), (R(1, 4), R(97, 50))):
                val0 = wall(outside)
                assert abs(
                    val0 * (1 - old.q * g.paper_to_wall(*map(float, outside)) / 4)
                    - old.local_drive(outside, kind, s)
                ) < mp.mpf("1e-38")
            print(
                kind,
                k,
                "old moment change / hidden W / P / clipped new face",
                *[mp.nstr(q, 13) for q in (m - original, L, paper, clip)],
                flush=True,
            )
    # Independent physical area integrals of both deterministic branches, including their
    # shared fixed line, verify the elementary half-rectangle cuts.
    from math import pi

    from scipy.integrate import dblquad

    for w in (old.center, test):
        reflected = old.mirror_point(w)
        H = float(z)

        def native(x, y, point, H=H):
            return (
                H
                * H
                / (
                    pi
                    * (H * H + (x - float(point[0])) ** 2 + (y - float(point[1])) ** 2)
                    ** 2
                )
            )

        def integrand(y, x, w=w, reflected=reflected):
            return min(native(x, y, w), native(x, y, reflected))

        observed = sum(
            dblquad(integrand, *map(float, g.P[0]), float(lo), float(hi), epsabs=1e-11)[
                0
            ]
            for lo, hi in ((g.P[1][0], old.center[1]), (old.center[1], g.P[1][1]))
        )
        _, high = (w, reflected) if w[1] >= old.center[1] else (reflected, w)
        lower = w if high == reflected else reflected
        assert (
            abs(observed - old.low(*map(float, lower)) - old.high(*map(float, high)))
            < 1e-11
        )


if __name__ == "__main__":
    with mp.workdps(42):
        verify()
