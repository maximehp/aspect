"""Joint two-coordinate diffuse feedback on the ordinary wall, with a frozen rectangular port."""

from dataclasses import dataclass
from itertools import pairwise, product
from time import perf_counter

import mpmath as mp
import sympy as sp

from .disk_return_moments import val
from .paired_native_windows import intersection
from .paired_wall_orbits import Orbit, area, inside
from .rectangle_lamp_program import LampRectangle
from .region_optics import rectangle_integral
from .studio_lamp_certificate import scene
from .surface_geometry import x, y

eps = sp.Rational(1, 8192)
unit = ((sp.S.Zero, sp.S.One),) * 2
weights = (sp.S.One, x, y, x * y)


def normalized(region, chart):
    return tuple(
        tuple((w - lo) / (hi - lo) for w in axis)
        for axis, (lo, hi) in zip(region, chart)
    )


def physical(region, chart):
    return tuple(
        tuple(lo + (hi - lo) * t for t in axis) for axis, (lo, hi) in zip(region, chart)
    )


def contrast(t):
    return 6 * t * t - 6 * t + 1


class Supply:
    def __init__(self, old, kind, shadow=(), window=()):
        self.old, self.kind, self.shadow, self.window = old, kind, shadow, window
        self.charts = (
            ((old.U[0][0], old.center[0]), old.U[1]),
            ((old.center[0], old.U[0][1]), old.U[1]),
        )
        self.lamps = (
            tuple(LampRectangle.compile(old, c, shadow) for c in self.charts)
            if kind == "lamp"
            else ()
        )
        self.boxes = (
            tuple(
                normalized(hit, c) if (hit := intersection(c, window)) else ()
                for c in self.charts
            )
            if window
            else (unit, unit)
        )
        self.polys = []
        for j, ((a, b), (c, d)) in enumerate(self.charts):
            f = sp.S.One
            if kind == "ramp":
                f += (a + (b - a) * x) / 8 + (c + (d - c) * y) / 16
            if kind == "joint" and j == 0:
                f += contrast(x) * contrast(y)
            self.polys.append(f)
        self.coefficients = tuple(sp.Poly(f, x, y).terms() for f in self.polys)
        full = [self.read(i, unit) for i in (0, 1)]
        self.b = full[0][0] + val(eps) * full[1][3]

    def read(self, j, box):
        """Four moments of the supply in normalized chart area."""
        if not self.boxes[j] or not (hit := intersection(box, self.boxes[j])):
            return (0,) * 4
        if self.lamps:
            return self.lamps[j].read(physical(hit, self.charts[j]))
        (a, b), (c, d) = hit
        return tuple(
            val(
                sum(
                    co
                    * (b ** (i + m + 1) - a ** (i + m + 1))
                    * (d ** (k + n + 1) - c ** (k + n + 1))
                    / ((i + m + 1) * (k + n + 1))
                    for (i, k), co in self.coefficients[j]
                )
            )
            for m, n in ((0, 0), (1, 0), (0, 1), (1, 1))
        )

    def direct(self, w):
        if self.window:
            return int(inside(w, self.window))
        if self.kind != "joint":
            return self.old.local_drive(w, self.kind, self.shadow)
        if inside(w, self.charts[0]) and w[0] < self.old.center[0]:
            t, s = ((z - a) / (b - a) for z, (a, b) in zip(w, self.charts[0]))
            return val(1 + contrast(t) * contrast(s))
        return 1

    def excess(self, w):
        if not inside(w, self.old.U):
            return 0
        j = int(bool(w[0] >= self.old.center[0]))
        t, s = ((z - a) / (b - a) for z, (a, b) in zip(w, self.charts[j]))
        e = val(eps)
        c = e * e * self.b / (1 - e * e)
        if j == 0:
            return e * self.read(1, ((t, 1), (s, 1)))[0] + c
        prefix = e * self.read(0, ((0, t), (0, s)))[0]
        mixed = 0
        for (horizontal, u, i), (vertical, v, k) in product(
            (((0, t), 1, 1), ((t, 1), val(t), 0)), (((0, s), 1, 2), ((s, 1), val(s), 0))
        ):
            mixed += u * v * self.read(1, (horizontal, vertical))[i + k]
        return prefix + e * e * mixed + c * e * val(t * s)

    def weighted(self, j, region, weight):
        """Prepare a fixed port against this source using its polygon lamp endpoints."""
        if not self.boxes[j] or not (hit := intersection(region, self.boxes[j])):
            return 0
        if not self.lamps:
            return val(rectangle_integral(weight * self.polys[j], *hit))
        chart = self.charts[j]
        chartwt = weight.xreplace(
            {sym: (sym - a) / (b - a) for sym, (a, b) in zip((x, y), chart)}
        )
        return self.old.spatial(
            physical(hit, chart), chartwt, "lamp", self.shadow
        ) / val(area(chart))


def prefix_segments(axis, z, mode):
    """Exact overlap of an interval with a prefix, suffix or the min kernel."""
    a, b = axis
    cuts = sorted({sp.S.Zero, sp.S.One, a, b})
    for l, r in pairwise(cuts):
        mid = (l + r) / 2
        if mode == "lower":
            f = 0 if mid < a else b - a if mid > b else z - a
        elif mode == "upper":
            f = b - a if mid < a else 0 if mid > b else b - z
        elif mid < a:
            f = z * (b - a)
        elif mid > b:
            f = (b * b - a * a) / 2
        else:
            f = z * b - (z * z + a * a) / 2
        if f != 0:
            yield (l, r), f


@dataclass(frozen=True)
class Port:
    terms: tuple
    b: object
    measure: object

    @classmethod
    def compile(cls, charts, V):
        boxes = tuple(
            normalized(hit, c) if (hit := intersection(c, V)) else () for c in charts
        )
        terms = []
        for j, box in enumerate(boxes):
            if box:
                terms.append((j, box, sp.S.One))

        def add(chart, box, mode, k):
            if not box:
                return
            for (xx, h), (yy, v) in product(
                prefix_segments(box[0], x, mode), prefix_segments(box[1], y, mode)
            ):
                terms.append((chart, (xx, yy), k * h * v))

        add(0, boxes[1], "upper", eps)
        add(1, boxes[0], "lower", eps)
        add(1, boxes[1], "min", eps**2)
        b = (area(boxes[0]) if boxes[0] else 0) + (
            eps * rectangle_integral(x * y, *boxes[1]) if boxes[1] else 0
        )
        return cls(tuple(terms), val(b), val(area(charts[0])))

    def free(self, src):
        return sum(src.weighted(*term) for term in self.terms)

    def read(self, src, free):
        e = val(eps)
        return self.measure * (free + e * e * self.b * src.b / (1 - e * e))


@dataclass(frozen=True)
class Mounted:
    source: Supply
    aperture: Supply
    mass: object
    gain: object
    gamma: object
    coefficient: object
    face: tuple

    def returned(self, w):
        return self.source.excess(
            w
        ) + self.coefficient * self.mass * self.aperture.excess(w)

    def wall(self, w):
        return (
            self.source.direct(w)
            + self.coefficient * self.mass * self.aperture.direct(w)
            + self.returned(w)
        )

    def paper(self, p, w):
        old = self.source.old
        if not inside(p, old.U) or not inside(w, old.U):
            return 0
        return self.returned(w) / (old.rw * val(area(old.U)) * old.kernel(p, w))

    def reflector(self, d, w):
        if not inside(d, self.face) or not inside(w, self.aperture.window):
            return 0
        return self.gain * self.gamma**2 * self.mass / self.source.old.kernel(d, w)


def verify():
    import tracemalloc
    from statistics import median

    data = scene()
    old = Orbit(data)
    R = sp.Rational
    assert (
        162
        * R(22, 7) ** 2
        * eps
        / min(a * b for a, b in zip(old.cavity.paper_rgb, old.cavity.wall_rgb))
        < 1
    )
    U = old.U
    D = ((R(-633, 1000), R(-622, 1000)), (R(1975, 1000), R(1984, 1000)))
    V = ((R(-603, 1000), R(-594, 1000)), (R(1959, 1000), R(1968, 1000)))
    h = old.cavity.gap
    gamma = val(h * h) / (
        2
        * mp.pi
        * val(
            h * h + sum(max((a - b) ** 2 for a in d for b in v) for d, v in zip(D, V))
        )
        ** 2
    )
    shadow = tuple(
        tuple(l + old.H / (old.H - h) * (v - l) for v in axis)
        for axis, l in zip(D, old.light)
    )
    shift = (R(30, 1000), -R(16, 1000))
    clip = intersection(
        ((R(-631, 1000), R(-623, 1000)), (R(1976, 1000), R(1983, 1000))),
        tuple(tuple(z - s for z in axis) for axis, s in zip(V, shift)),
    )
    cosine = val(h) / mp.sqrt(val(h * h + sum(v * v for v in shift)))
    u = Supply(old, "unit")
    contrast_supply = Supply(old, "joint")
    t, s = R(1, 3), R(2, 5)
    point = tuple(a + (b - a) * z for (a, b), z in zip(u.charts[1], (t, s)))
    assert (
        sp.integrate(contrast(x), (x, 0, 1))
        == sp.integrate(x * contrast(x), (x, 0, 1))
        == 0
    )
    difference = eps * (2 * t**3 - 3 * t * t + t) * (2 * s**3 - 3 * s * s + s)
    assert abs(
        contrast_supply.excess(point) - u.excess(point) - val(difference)
    ) < mp.mpf("1e-45")
    print(
        "equal-marginal drives, independent native-wall difference",
        mp.nstr(val(difference), 14),
    )

    def measure(f):
        samples = []
        for _ in range(5):
            start = perf_counter()
            v = f()
            samples.append((perf_counter() - start) * 1000)
        tracemalloc.start()
        f()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        return v, round(median(samples), 4), peak

    port, dt, peak = measure(lambda: Port.compile(u.charts, V))
    print("port geometry, terms / ms / traced peak B", len(port.terms), dt, peak)
    inject = Supply(old, "unit", window=V)
    jv = port.free(inject)
    gram = port.read(inject, jv)
    q = tuple((a + b) / 2 for a, b in clip)
    wcam = tuple(v + a for v, a in zip(q, shift))
    e = val(eps)
    for kind in ("unit", "ramp", "lamp"):
        drive, dt, peak = measure(lambda kind=kind: Supply(old, kind, shadow))
        start = perf_counter()
        j0 = port.free(drive)
        base = port.read(drive, j0)
        prep_ms = (perf_counter() - start) * 1000
        print(
            kind,
            "source ms / peak B / fixed port ms",
            dt,
            peak,
            round(prep_ms, 4),
            "signed native lamp edges",
            tuple(len(p.edges) for p in drive.lamps),
            flush=True,
        )
        for gain in (mp.mpf(".70"), mp.mpf(".35")):
            kd = gain * old.rw * gamma**2 * val(area(D))

            def update(kd=kd, base=base):
                return base / (1 - kd * gram)

            mass, dt, peak = measure(update)
            # A separate simultaneous balance retains the left-wall mean and the new
            # object's irradiance. It never inserts the settled scalar rank update.
            system = mp.matrix(
                [
                    [1 - e * e, -kd * inject.b],
                    [-port.measure * e * e * port.b, 1 - kd * port.measure * jv],
                ]
            )
            fresh = mp.lu_solve(system, mp.matrix([drive.b, port.measure * j0]))
            assert abs(mass - fresh[1]) < mp.mpf("1e-43")

            def fields(drive=drive, kd=kd, mass=mass):
                mixed = drive.excess(point) + kd * mass * inject.excess(point)
                w = drive.direct(point) + kd * mass * inject.direct(point) + mixed
                p = mixed / (old.rw * val(area(U)) * old.kernel(old.center, point))
                return w, p

            (w, p), query_ms, query_peak = measure(fields)
            mounted = Mounted(drive, inject, mass, gain, gamma, kd, D)
            assert w == mounted.wall(point) and p == mounted.paper(old.center, point)
            assert mounted.paper((U[0][0] - 1, U[1][0]), point) == 0
            Ld = mounted.reflector(q, wcam)
            obs = val(area(clip)) * cosine * Ld
            assert abs(
                w
                - drive.direct(point)
                - kd * mass * inject.direct(point)
                - old.rw * val(area(U)) * old.kernel(old.center, point) * p
            ) < mp.mpf("1e-43")
            print(
                "gain",
                gain,
                "wall / paper / clip",
                *[mp.nstr(v, 15) for v in (w, p, obs)],
                "gain ms/B",
                dt,
                peak,
                "pair read ms/B",
                query_ms,
                query_peak,
                flush=True,
            )


if __name__ == "__main__":
    with mp.workdps(55):
        verify()
