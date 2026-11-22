"""An independently positioned bare reflector reading the matched native patch and bulk."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import prod

import mpmath as mp
import numpy as np

from .native_bulk_bridge import Bridge
from .native_wall_outline import compact_edges, solid_angle
from .rectangle_lamp_program import local_moments, rectangle
from .studio_lamp_certificate import rectangles, scene


@dataclass(frozen=True)
class Window:
    bridge: Bridge
    window: tuple
    k: float
    center: float
    scale: float

    @classmethod
    def compile(cls, data, b):
        window = ((Fr(-79, 100), Fr(-68, 100)), (Fr(205, 100), Fr(213, 100)))
        light = data["lamp"]
        H = light[2] - next(
            q["center"][2] for q in data["sheets"] if q["id"] == "north-wall"
        )
        assert window[0][1] < b.g.P[0][0]
        shadow = tuple(
            tuple(l + H * (t - l) / (H - b.g.gap) for t in row)
            for l, row in zip(light[:2], window)
        )
        assert rectangles(data, shadow)["window-above"] == "blocked"
        # Directions ending in the portal used black exterior before attachment.
        extent = sum(
            max(abs(a - r), abs(d - l)) ** 2 for (a, d), (l, r) in zip(b.box, window)
        )
        k = float(b.g.gap**2 / (8 * (b.g.gap**2 + extent) ** 2))
        center, scale = sum(window[1]) / 2, (window[1][1] - window[1][0]) / 2
        return cls(b, window, k, float(center), float(scale))

    def attach(self, box, slope):
        if not all(
            float(l) <= a < b <= float(r) for (l, r), (a, b) in zip(self.window, box)
        ):
            raise ValueError("This reflector lies outside the prepared portal")
        return Reflector(self, box, slope)


@dataclass(frozen=True)
class Port(Window):
    lamp: tuple
    uniform: tuple
    gram: tuple

    @classmethod
    def freeze(cls, data, omega, j=0):
        b = Bridge.compile(data, j)
        win = Window.compile(data, b)
        light = data["lamp"]
        H = light[2] - next(
            q["center"][2] for q in data["sheets"] if q["id"] == "north-wall"
        )
        with mp.workdps(42):
            raw = local_moments(rectangle(b.box), b.box, light[:2], H)
            om, mt, ms, mst = [float(v) * b.area for v in raw]
        wm = om + 0.125 * (4 * mst - 2 * ms - 2 * mt + om)
        sm = ms + mt - om
        pos = b.response(b.area, 0)
        odd = b.response(0, b.s_norm)
        I = b.gains[0] * float(data["rgb"][j])
        bulb = (I * (pos[0] * (omega - om) + om + pos[1] * wm), I * (1 + odd[3]) * sm)
        area = prod(float(r - l) for l, r in b.g.W)
        unit = (pos[0] * (area - b.area) + b.area * (1 + pos[1]), 0.0)
        return cls(b, win.window, win.k, win.center, win.scale, bulb, unit, b.matrix())


@dataclass(frozen=True)
class Reflector:
    port: Port
    box: tuple
    slope: float

    def moments(self, box):
        (xl, xr), (lo, hi) = box
        p = self.port
        a, b = (np.array([lo, hi]) - p.center) / p.scale
        thickness = xr - xl
        # Actual local albedo prior to its scalar gain is 1+slope*chi.
        return np.array(
            [
                thickness
                * p.scale
                * (
                    (b ** (n + 1) - a ** (n + 1)) / (n + 1)
                    + self.slope * (b ** (n + 2) - a ** (n + 2)) / (n + 2)
                )
                for n in (0, 1, 2)
            ]
        )

    def settle(self, incident, gain):
        p = self.port
        lo, hi = self.box[1]
        assert 0 < gain and all(
            0 < gain * (1 + self.slope * (y - p.center) / p.scale) <= 1
            for y in (lo, hi)
        )
        m0, m1, m2 = self.moments(self.box)
        # [1, chi/2] is fixed in the empty mounted portal, independent of the face.
        Z = (
            p.bridge.gains[0]
            * p.k**2
            * gain
            * np.array([[m0, m1 / 2], [m1 / 2, m2 / 4]])
        )
        full = np.linalg.solve(np.eye(2) - np.diag(p.gram) @ Z, incident)
        ret = Z @ full
        resp = p.bridge.response(ret[0] * p.bridge.area, ret[1] * p.bridge.s_norm)
        return full, ret, resp

    def field(self, y, full, gain):
        p = self.port
        chi = (y - p.center) / p.scale
        return gain * (1 + self.slope * chi) * p.k * (full[0] + chi * full[1] / 2)

    def clip(self, box, full, gain):
        if not all(a <= l < r <= b for (a, b), (l, r) in zip(self.box, box)):
            raise ValueError("Clip outside new plane")
        m0, m1, _ = self.moments(box)
        return gain * self.port.k * (m0 * full[0] + m1 * full[1] / 2)

    def old_change(self, p, paper, out):
        _, ret, resp = out
        f = self.port.bridge.factors(p, paper)
        direct = ret[0] + ret[1] * f[1] if f and not paper else 0
        return self.port.bridge.field(p, paper, resp, direct)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx
    from scipy.integrate import dblquad

    data = scene()
    H = data["lamp"][2] - next(
        q["center"][2] for q in data["sheets"] if q["id"] == "north-wall"
    )
    with mp.workdps(45), ctx.workprec(175):
        omega = float(solid_angle(compact_edges(), data["lamp"][:2], H))
    start = perf_counter_ns()
    port = Port.freeze(data, omega)
    prep = perf_counter_ns()
    print(
        "prepared before new face / source reads / two input Grams / ms",
        port.lamp,
        port.uniform,
        port.gram,
        (prep - start) / 1e6,
    )
    for box, slope in (
        (((-0.777, -0.701), (2.059, 2.121)), 0.38),
        (((-0.76, -0.713), (2.081, 2.128)), -0.43),
    ):
        face = port.attach(box, slope)
        (l, r), (bot, top) = box
        cp = (
            (l + 0.12 * (r - l), l + 0.79 * (r - l)),
            (bot + 0.09 * (top - bot), bot + 0.73 * (top - bot)),
        )
        for gain in (0.32, 0.67):
            for typ, incident in (
                ("bulb", port.lamp),
                ("unit W", port.uniform),
                ("unit patch", (port.gram[0], 0.0)),
            ):
                out = face.settle(incident, gain)
                full, _, resp = out
                clip = face.clip(cp, full, gain)
                ref = dblquad(
                    lambda y, x, face=face, full=full, gain=gain: face.field(
                        y, full, gain
                    ),
                    *cp[0],
                    *cp[1],
                )[0]
                assert np.isclose(clip, ref, rtol=3e-15, atol=0)
                # Fresh simultaneous area balances: active moments, bulk, signed
                # moments, and both reflector reads retain their own unknowns.
                b = port.bridge
                rw, rp = b.gains
                aw, ap = b.alpha
                Dw, Dp = b.D
                nw, np_ = b.norm
                m0, m1, m2 = face.moments(box)
                k = b.c * b.odd
                Z = rw * port.k**2 * gain * np.array([[m0, m1 / 2], [m1 / 2, m2 / 4]])
                M = np.eye(7)
                M[0, 1] = -rw * nw * b.c
                M[0, 2] = -rw * nw * ap * Dp
                M[0, 5:] = -b.area * Z[0]
                M[1, 0] = -rp * np_ * b.c
                M[1, 2] = -rp * np_ * aw * Dw
                M[2, 0] = -ap
                M[3, 4] = -rw * b.s_norm * k
                M[3, 5:] = -b.s_norm * Z[1]
                M[4, 3] = -rp * b.s_norm * k
                M[5, 5:] -= b.area * Z[0]
                M[5, 1] = -b.area * rw * b.c
                M[5, 2] = -b.area * rw * ap * Dp
                M[6, 3] = -1
                raw = np.linalg.solve(M, [0, 0, 0, 0, 0, *incident])
                assert np.allclose(raw[5:], full, rtol=2e-14, atol=1e-24)
                assert np.isclose(raw[2], aw * raw[1], rtol=2e-14, atol=0)
                assert np.isclose(raw[2], resp[0], rtol=2e-14, atol=0)
                p = (-0.601, 1.854)
                w, s = b.factors(p, True)
                assert np.isclose(
                    face.old_change(p, True, out),
                    rp * (w * (b.c * raw[0] + aw * Dw * raw[2]) + s * k * raw[3]),
                    rtol=2e-14,
                    atol=0,
                )
                if typ == "bulb":
                    extra = clip - face.clip(cp, incident, gain)
                    assert extra > 0
                    print(
                        "pose / gain / full new face / hidden paper increment / remote increment / clip / beyond first",
                        box,
                        gain,
                        face.field((bot + top) / 2, full, gain),
                        face.old_change(p, True, out),
                        resp[0],
                        clip,
                        extra,
                    )
    elapsed = []
    for _ in range(101):
        t = perf_counter_ns()
        out = face.settle(port.lamp, 0.67)
        face.clip(cp, out[0], 0.67)
        face.old_change(p, True, out)
        elapsed.append((perf_counter_ns() - t) / 1000)
    tracemalloc.start()
    face.settle(port.lamp, 0.67)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("gain+hidden+clip us / solve traced bytes", median(elapsed), peak)


if __name__ == "__main__":
    verify()
