"""The real window edge supplies a resolved spatial continuum at the native cavity port."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import atan2, hypot

import mpmath as mp
import numpy as np

from .native_continuous_shutter import Closed, G, Z
from .native_paired_window_fields import Paired, Patch
from .native_residual_disk import Reflector, certify_dark_sleeve
from .native_wall_quadratic import rectangle_field
from .rectangle_lamp_program import local_moments, rectangle
from .region_optics import _clip
from .studio_lamp_certificate import rectangles, scene, window_edge
from .surface_geometry import x, y


@dataclass(frozen=True)
class Shadow:
    native: Paired
    copies: tuple
    visible: tuple
    source: tuple
    H: float
    box: tuple
    area: float
    mean_angle: float
    eps: float

    @classmethod
    def freeze(cls, data):
        return cls.illuminate(Paired.freeze(data), data)

    @classmethod
    def illuminate(cls, native, data):
        pose = native.pose
        certify_dark_sleeve(data, pose.center, pose.nx, pose.nz, pose.radius)
        assert all(
            rectangles(data, p.box(1, 1))["print-paper"] == "blocked"
            for p in native.wall_patches
        )
        box = ((Fr(-668, 1000), Fr(-642, 1000)), (Fr(193, 100), Fr(206, 100)))
        (l, r), (b, t) = box
        m = native.center[0]
        pos = Patch((l, b), (r - l, t - b), 1, False)
        neg = Patch((2 * m - l, b), (-(r - l), t - b), -1, False)
        assert {k: v for k, v in rectangles(data, box).items() if v != "clear"} == {
            "north-wall": "receiving endpoint",
            "window-above": "needs clipping",
        }
        assert rectangles(data, neg.box(1, 1))["window-above"] == "blocked"
        for p in native.wall_patches:
            for q in (pos, neg):
                assert any(
                    a > d or c > b for (a, b), (c, d) in zip(p.box(1, 1), q.box(1, 1))
                )
        light = data["lamp"]
        slope = window_edge(data, box)
        visible = _clip(rectangle(box), light[1] + slope * (x - light[0]) - y)
        H = light[2] - next(
            s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
        )
        with mp.workdps(40):
            moments = local_moments(visible, box, light[:2], H)
        area = float((r - l) * (t - b))
        return cls(
            native,
            (pos, neg),
            tuple(tuple(map(float, p)) for p in visible),
            tuple(map(float, light[:2])),
            float(H),
            tuple(tuple(map(float, l)) for l in box),
            area,
            area * float(moments[0] - moments[2]),
            0.025,
        )

    def omega(self, t):
        if t <= 0:
            return 0.0
        if t > 1:
            raise ValueError("Window parameter exceeds one")
        lo, hi = self.box[1]
        top = lo + (hi - lo) * t
        points = []
        for a, b in zip(self.visible, self.visible[1:] + self.visible[:1]):
            if (a[1] - top) * (b[1] - top) < 0:
                k = (top - a[1]) / (b[1] - a[1])
                points.append((a[0] + k * (b[0] - a[0]), top))
            if b[1] <= top:
                points.append(b)
        rays = [(px - self.source[0], py - self.source[1], self.H) for px, py in points]
        lengths = [hypot(*r) for r in rays]

        def dot(p, q):
            return sum(x * y for x, y in zip(p, q))

        total = 0.0
        for i in range(1, len(points) - 1):
            a, b, c = points[0], points[i], points[i + 1]
            p, q, r = rays[0], rays[i], rays[i + 1]
            l, m, n = lengths[0], lengths[i], lengths[i + 1]
            det = self.H * (
                (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            )
            total += 2 * atan2(
                det, l * m * n + n * dot(p, q) + m * dot(p, r) + l * dot(q, r)
            )
        return total

    def window(self, p):
        for q in self.copies:
            u, v = q.coords(p)
            if 0 <= u <= 1 and 0 <= v <= 1:
                return q.sign, v
        return 0, 0.0

    def residual(self, s, t, p, paper, j):
        g = self.native.pose.g
        base = self.native.residual((s, t), p, paper, j)
        if paper:
            d = (
                -sum(
                    c.sign * rectangle_field(c.box(1, t), g.gap)(*p)
                    for c in self.copies
                )
                if t
                else 0.0
            )
        else:
            sign, v = self.window(p)
            d = sign * (v <= t) / float(g.wall_rgb[j])
        return base + self.eps * (1 + s) * d


@dataclass(frozen=True)
class Circuit:
    gate: Shadow
    core: Closed
    beta: float

    @classmethod
    def prepare(cls, gate, face, fraction, edge, gain, j=0):
        c = Closed.prepare(gate.native, face, fraction, edge, gain, j)
        return cls(
            gate, c, 2 * gate.eps**2 * gate.area / float(gate.native.pose.g.wall_rgb[j])
        )

    def light(self, baseline, slope, intensity):
        # baseline and slope are the old transverse mean, including the complete
        # native lamp solid angle. Only the extra spatial variation enters here.
        h = self.gate.eps * intensity * self.gate.mean_angle
        drive = np.array([baseline + h, slope + h])
        L = self.core.states[-1][Z] + self.core.states[-1][G]
        k = self.beta * self.core.gamma / 3
        lifted = float(L @ drive) / (1 - k * float(sum(L)))
        return drive + k * lifted, lifted

    def old_change(self, p, paper, light):
        drive, lifted = light
        total = self.core.old_change(p, paper, drive)
        if not paper:
            sign, v = self.gate.window(p)
            total += self.core.gamma * self.gate.eps * sign * (1 - v) * lifted
        return total

    def region(self, box, paper, light):
        drive, lifted = light
        value = self.gate.native.region(self.core, box, paper, drive)
        if not paper:
            for p in self.gate.copies:
                (l, r), (b, t) = p.clip(box)
                if l < r and b < t:
                    value += (
                        self.core.gamma
                        * self.gate.eps
                        * lifted
                        * p.sign
                        * self.gate.area
                        * (r - l)
                        * (t - b)
                        * (1 - (t + b) / 2)
                    )
        return value

    def disk(self, s, t, light, baseline, slope, intensity, p=None, paper=True, mu=1):
        a = self.core
        drive, lifted = light
        if p is not None:
            coords = tuple(a.gate.width * (q - 0.5) for q in (s, t))
            K = a.gate.pose.kernel(coords, p, paper)
            return (
                self.gate.residual(s, t, p, paper, a.channel)
                * a.gamma
                * a.state(s, drive)[0]
                / (a.gate.width**2 * K)
            )
        st = a.state(s, drive)
        b = (
            baseline
            + 2 * slope * s * t
            + self.gate.eps * (1 + s) * intensity * self.gate.omega(t)
        )
        from .native_continuous_shutter import Y

        C = (
            b
            + st[Y]
            + a.gamma
            * (t - t * t / 2)
            * (a.gate.beta[a.channel] * st[G] + self.beta * (1 + s) * lifted)
        )
        return a.gate.strength * C / mu**4 if mu >= 1 / 3 else 0.0


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from scipy.integrate import dblquad, quad

    data = scene()
    gate = Shadow.freeze(data)
    slope = float(window_edge(data, gate.box))
    light = gate.source
    H = gate.H
    (xl, xr), (yl, yr) = gate.box

    def integral(t, weighted=False):
        hi = yl + (yr - yl) * t

        def col(x):
            stop = min(hi, light[1] + slope * (x - light[0]))
            if stop <= yl:
                return 0.0
            return quad(
                lambda y: (
                    (1 - (y - yl) / (yr - yl) if weighted else 1)
                    * H
                    / (H**2 + (x - light[0]) ** 2 + (y - light[1]) ** 2) ** 1.5
                ),
                yl,
                stop,
            )[0]

        cuts = [light[0] + (y - light[1]) / slope for y in (yl, hi)]
        return quad(col, xl, xr, points=[x for x in cuts if xl < x < xr], epsabs=1e-19)[
            0
        ]

    for t in (0, 0.1, 0.42, 0.58, 0.92, 1):
        assert abs(gate.omega(t) - integral(t)) < 1e-17
    assert abs(gate.mean_angle - integral(1, True)) < 1e-17
    print(
        "true partially-lit prefix, complete and weighted solid angle",
        gate.omega(0.42),
        gate.omega(1),
        gate.mean_angle,
    )
    b = 30 * 0.0960636367784660607
    face = Reflector(
        0.004, -0.003, 0.125, 0, 1, ((-0.046, 0.055), (-0.027, 0.039)), 5.0
    )
    clip = ((0.14, 0.88), (0.11, 0.81))
    for e in (-0.012, 0.009):
        a = Circuit.prepare(gate, face, 0.58, e, 0.7)
        lamp = a.light(b, 0, 30)
        unit = a.light(b, 0, 0)
        pl = a.core.clip(clip, lamp[0])
        pu = a.core.clip(clip, unit[0])
        assert pl > pu
        # Original emitter direction integral on two independent panel labels.
        for s in (0.13, 0.81):

            def cbar(t, s=s, a=a, lamp=lamp):
                return a.disk(s, t, lamp, b, 0, 30) / gate.native.strength

            c = quad(cbar, 0, 1, epsabs=1e-12)[0]
            from .native_continuous_shutter import G, Y

            st = a.core.state(s, lamp[0])
            expected = (
                lamp[0][0]
                + s * lamp[0][1]
                + st[Y]
                + a.core.gamma * gate.native.beta[0] * st[G] / 3
            )
            assert abs(c - expected) < 2e-10
        print(
            "blade / same-power true and uniform clip / fractional change / hidden paper change",
            e,
            pl,
            pu,
            pl / pu - 1,
            a.old_change((0.41, 2.14), True, lamp),
        )
        box = ((-0.667, -0.647), (1.951, 2.017))
        exact = a.region(box, False, lamp)
        ref = dblquad(
            lambda y, x, a=a, lamp=lamp: a.old_change((x, y), False, lamp),
            *box[0],
            *box[1],
            epsabs=1e-35,
        )[0]
        assert abs(exact / ref - 1) < 1e-12
    d = []
    for _ in range(501):
        start = perf_counter_ns()
        a.light(b, 0, 30)
        d.append(perf_counter_ns() - start)
    tracemalloc.start()
    a.light(b, 0, 30)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("prepared illumination update us/B", median(d) / 1000, peak)


if __name__ == "__main__":
    verify()
