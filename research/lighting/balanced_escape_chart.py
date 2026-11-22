"""Albedo-preserving direct matte handoff using a reciprocal escape-angle permutation."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import hypot, pi, sqrt

import numpy as np

from .direct_native_reflector import DirectFace, Frozen
from .rectangle_lamp_program import rectangle
from .tilted_polygon_exchange import dot, polygon_view, sub


def unit(k):
    """Cosine-measure CDF for horizontal slope k, stable at grazing incidence."""
    r = hypot(1, k)
    tail = 0.5 / (r * (r + abs(k)))
    return tail if k < 0 else 1 - tail


def ray_chart(direction):
    x, y, z = direction
    k = float(x / abs(z))
    return unit(k), float(y / abs(z)) / hypot(1, k)


def chart_ray(u, transverse, paper):
    k = (2 * u - 1) / (2 * sqrt(u * (1 - u)))
    return (k, transverse * hypot(1, k), -1 if paper else 1)


@dataclass(frozen=True)
class Finish:
    old: Frozen
    half: Fr
    light: tuple
    height: Fr
    corners: tuple

    @classmethod
    def freeze(cls, old, half, light, height):
        if 2 * half**2 >= old.radius**2:
            raise ValueError("Square outside the certified escape chart")
        square = rectangle(((-half, half), (-half, half)))
        return cls(
            old, half, light, height, tuple(old.world(t) for t in reversed(square))
        )

    def slopes(self, x, paper):
        g = self.old.g
        other = g.W if paper else g.P
        z = g.gap if paper else 0
        window = tuple((a - x) / abs(b - z) for a, _, b in self.corners)
        protected = [*window, *((v - x) / g.gap for v in other[0])]
        if not paper:
            lamp = (self.light[0] - x) / self.height
            protected.extend((lamp - Fr(1, 1000), lamp + Fr(1, 1000)))
        return min(protected), max(protected), min(window), max(window)

    def certify(self):
        """Rational coverage for all surface positions. Cells are only a proof of inequalities."""
        g = self.old.g

        def tail(k):
            return 1 / (4 * (1 + max(0, k) ** 2)) if k > 0 else Fr(1, 2)

        def prove(left, right, paper, depth):
            l, r = self.slopes(left, paper), self.slopes(right, paper)
            c = max(tail(-r[0]), tail(l[1]))
            width_k = max(v[3] - v[2] for v in (l, r))
            far = max(0, r[2], -l[3])
            width = width_k / (2 * (1 + far**2) * max(1, far))
            z = g.gap if paper else 0
            zmin = min(abs(v[2] - z) for v in self.corners)
            zmax = max(abs(v[2] - z) for v in self.corners)
            smax = self.old.nx * (self.old.center[0] - left) + self.old.nz * (
                self.old.center[2] - z
            )
            tmin = max(
                0,
                min(v[0] for v in self.corners) - right,
                left - max(v[0] for v in self.corners),
            )
            area = 4 * self.half**2 * zmax * smax / (3 * (zmin**2 + tmin**2) ** 2)
            if width < c and 2 * area < c**2:
                return 1, depth
            if depth >= 24:
                raise ValueError(
                    (float(left), float(right), paper, *map(float, (c, width, area)))
                )
            m = (left + right) / 2
            a, b = prove(left, m, paper, depth + 1), prove(m, right, paper, depth + 1)
            return a[0] + b[0], max(a[1], b[1])

        return tuple(
            prove(*box[0], paper, 0) for box, paper in ((g.W, False), (g.P, True))
        )

    def angular(self, p, paper, j):
        l, r, a, b = map(float, self.slopes(p[0], paper))
        lo, hi = unit(a), unit(b)
        left, right = unit(l), unit(-r)
        c = max(left, right)
        side = 0 if left >= right else 1 - c
        shift = side + (c - (hi - lo)) / 2 - lo
        old = self.old
        x = (*p, old.g.gap if paper else 0)
        area = polygon_view(x, (0, 0, -1 if paper else 1), self.corners)
        G = old.coat * old.residual(p, paper, j) * float(4 * self.half**2)
        n = 1 - c - area
        M = n + G
        scale = (1 - M) / (c - area)
        return Angular(
            self, p, paper, j, c, side, shift, area, G, M, scale, 1 - n * scale
        )

    def attach(self, materials, sources):
        if any(max(map(abs, t)) >= self.half for poly, _ in materials for t in poly):
            raise ValueError("Matte polygon crosses the reserved escape square")
        return DirectFace.attach(self.old, materials, sources)


@dataclass(frozen=True)
class Angular:
    finish: Finish
    p: tuple
    paper: bool
    j: int
    c: float
    side: float
    shift: float
    area: float
    G: float
    M: float
    scale: float
    free: float

    def window(self, direction):
        t = self.finish.old.intercept(self.p, self.paper, direction)
        return t if t is not None and max(map(abs, t)) <= self.finish.half else None

    def classify(self, direction):
        if direction[2] >= 0 if self.paper else direction[2] <= 0:
            raise ValueError("Direction outside the surface hemisphere")
        t = self.window(direction)
        if t is not None:
            return "A", t
        u, s = ray_chart(direction)
        if self.side < u < self.side + self.c:
            if 0 < u - self.shift < 1:
                t = self.window(chart_ray(u - self.shift, s, self.paper))
                if t is not None:
                    return "B", t
            return "C", None
        return "N", None

    def image(self, t):
        g = self.finish.old
        u, s = ray_chart(sub(g.world(t), (*self.p, g.g.gap if self.paper else 0)))
        return chart_ray(u + self.shift, s, self.paper)

    def weight(self, t):
        return self.finish.old.escape_factor(self.p, self.paper, t, self.j)

    def brdf(self, i, o):
        """Continuous BRDF relative to the material's rho/pi. Delta returned separately."""
        k, t = i
        l, z = o
        if k in ("N", "A") and l in ("N", "A"):
            return self.weight(t) * self.weight(z)
        if {k, l} == {"N", "C"}:
            return self.scale
        if k in ("B", "C") and l in ("B", "C"):
            a = self.free if k == "C" else self.weight(t) * self.M
            b = self.free if l == "C" else self.weight(z) * self.M
            return a * b / (self.M * self.G + (self.c - self.area) * self.free)
        return 0.0

    def delta(self, k, t):
        return 1 - self.M * self.weight(t) if k in ("A", "B") else 0.0

    def change(self, direction, m, attached):
        old = self.finish.old
        gain = float((old.g.paper_rgb if self.paper else old.g.wall_rgb)[self.j])
        k, t = self.classify(direction)
        if k in ("N", "A"):
            return self.weight(t) * old.profile(self.p, self.paper) * m
        if k == "C":
            return (
                gain
                * self.scale
                * old.views[1 - int(self.paper)](*map(float, self.p))
                * m
            )
        return gain * self.delta(k, t) * attached(t)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from flint import ctx
    from scipy.integrate import dblquad

    from .conic_solid_angle import first_moments, solid_angle
    from .native_wall_outline import compact_edges
    from .studio_lamp_certificate import scene

    data = scene()
    w = next(s for s in data["sheets"] if s["id"] == "north-wall")
    H = data["lamp"][2] - w["center"][2]
    with mp.workdps(48), ctx.workprec(190):
        edges = compact_edges()
        frozen = Frozen.compile(
            data,
            solid_angle(edges, data["lamp"][:2], H),
            first_moments(edges, data["lamp"][:2], H),
        )

    def build():
        f = Finish.freeze(frozen, Fr(1, 500), data["lamp"], H)
        cells = f.certify()
        return f, cells

    start = perf_counter_ns()
    f, cells = build()
    build_ms = (perf_counter_ns() - start) / 1e6
    tracemalloc.start()
    build()
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "coating certificate cells / max proof depths; ms, peak bytes",
        cells,
        build_ms,
        peak,
    )
    q = f.half
    a, b, c, d = rectangle(((-4 * q / 5, 3 * q / 4), (-q / 2, 2 * q / 3)))
    origins = (frozen.g.W, ((Fr(-3, 10), Fr(5, 2)), (Fr(1, 25), Fr(2, 5))))
    drives = np.array([frozen.wall_source(region) for region in origins])
    points = (
        (False, (Fr(133, 50), Fr(2))),
        (True, (Fr(-595, 1000), Fr(1864, 1000))),
        (False, (Fr(33, 10), Fr(36, 10))),
    )
    for count, mats in enumerate(
        (
            (((a, b, c), Fr(2, 3)), ((a, c, d), Fr(9, 10))),
            ((((-q / 3, q / 2), (q / 3, -q / 4), (q / 2, 2 * q / 3)), Fr(4, 5)),),
        ),
        1,
    ):
        t0 = perf_counter_ns()
        face = f.attach(mats, origins)
        pg, _ = face.cells[0]
        t = tuple(sum(z[i] for z in pg) / len(pg) for i in (0, 1))
        piece = tuple(tuple((v + 3 * u) / 4 for v, u in zip(z, t)) for z in pg)
        clip = face.prepare_clip(0, piece)
        installation = (perf_counter_ns() - t0) / 1e6
        for j in range(3):
            for paper, p in points:
                angular = f.angular(p, paper, j)
                assert angular.free > 0
                x = (*p, frozen.g.gap if paper else 0)

                def kernel(y, x0, weighted=False, x=x, angular=angular):
                    ray = sub(frozen.world((x0, y)), x)
                    K = abs(float(ray[2] * dot(ray, frozen.normal))) / (
                        pi * float(dot(ray, ray)) ** 2
                    )
                    return K * angular.weight((x0, y)) if weighted else K

                if count == 1 and j == 0:

                    def bounds(_):
                        return float(q)

                    for weighted, expected in (
                        (False, angular.area),
                        (True, angular.G),
                    ):
                        actual = dblquad(
                            kernel,
                            -float(q),
                            float(q),
                            lambda _: -float(q),
                            bounds,
                            args=(weighted,),
                            epsabs=1e-32,
                        )[0]
                        assert np.isclose(actual, expected, rtol=4e-10, atol=1e-22), (
                            p,
                            weighted,
                            actual,
                            expected,
                        )

                    # The image is an actual outgoing ray family with the same projected measure.
                    def jacobian(fn, t=t):
                        h = 8e-8

                        def vector(axis, sgn):
                            z = list(map(float, t))
                            z[axis] += sgn * h
                            r = np.array(fn(tuple(z)), float)
                            return r / np.linalg.norm(r)

                        ray = np.array(fn(t), float)
                        u, v = (
                            (vector(k, 1) - vector(k, -1)) / (2 * h) for k in (0, 1)
                        )
                        return abs(
                            ray[2]
                            / np.linalg.norm(ray)
                            * np.dot(ray / np.linalg.norm(ray), np.cross(u, v))
                        )

                    assert np.isclose(
                        jacobian(angular.image),
                        jacobian(lambda z, x=x: sub(frozen.world(z), x)),
                        rtol=2e-5,
                        atol=0,
                    )
                image = angular.image(t)
                kind, mapped = angular.classify(image)
                assert kind == "B" and np.allclose(
                    np.array(mapped, float), np.array(t, float), atol=3e-10
                )
                native_ray = sub((0, 1, 0 if paper else frozen.g.gap), x)
                assert angular.classify(native_ray)[0] == "N"
                if not paper:
                    bulb_ray = (data["lamp"][0] - p[0], data["lamp"][1] - p[1], H)
                    assert angular.classify(bulb_ray)[0] in ("N", "A")
                n = 1 - angular.c - angular.area
                M = angular.M
                continuous = (
                    (n + angular.G) + (angular.c - angular.area) * angular.scale,
                    angular.weight(t) * M,
                    angular.weight(t) * M,
                    n * angular.scale + angular.free,
                )
                labels = (("N", None), ("A", t), ("B", t), ("C", None))
                for row, lab in zip(continuous, labels):
                    assert np.isclose(row + angular.delta(*lab), 1, atol=4e-15, rtol=0)
                    for other in labels:
                        assert angular.brdf(lab, other) == angular.brdf(other, lab) >= 0
                for name, rates, base in (
                    ("bulb", np.zeros(2), frozen.lamp[j]),
                    ("uniform", np.array([1.0, 0]), drives[0]),
                    ("spatial", np.array([0.35, 0.9]), np.array([0.35, 0.9]) @ drives),
                ):
                    for gain in (0.31, 0.72):
                        m, read, _ = face.settle(rates, base, gain, j)

                        def field(uv, face=face, rates=rates, read=read, gain=gain):
                            try:
                                return face.point(uv, rates, read, gain)
                            except ValueError:
                                return 0.0

                        image_field = angular.change(image, m, field)
                        incident = face.point(t, rates, read, gain)
                        actual_gain = float(
                            (frozen.g.paper_rgb if paper else frozen.g.wall_rgb)[j]
                        )
                        assert np.isclose(
                            image_field,
                            actual_gain * angular.delta("A", t) * incident,
                            rtol=4e-11,
                            atol=0,
                        )
                        assert np.isclose(
                            angular.change(native_ray, m, field),
                            m * frozen.profile(p, paper),
                            rtol=2e-15,
                            atol=0,
                        )
                        raw = np.linalg.solve(
                            [
                                [1, -frozen.D[j]],
                                [-(frozen.coat**2) * gain * face.area, 1],
                            ],
                            [base, frozen.coat * gain * (face.flux @ rates)],
                        )
                        assert np.allclose(raw, (read, m), rtol=3e-15, atol=0)
                        if j == 0 and gain == 0.72 and paper:
                            print(
                                "shape, drive, new point, clip, hidden angular and native increments",
                                count,
                                name,
                                incident,
                                face.clip(clip, rates, read, gain),
                                image_field,
                                m * frozen.profile(p, paper),
                            )
        times = []

        def update(
            face=face,
            rates=rates,
            base=base,
            j=j,
            angular=angular,
            image=image,
            clip=clip,
        ):
            m, read, _ = face.settle(rates, base, 0.31, j)
            return angular.change(
                image, m, lambda uv: face.point(uv, rates, read, 0.31)
            ), face.clip(clip, rates, read, 0.31)

        for _ in range(101):
            start = perf_counter_ns()
            update()
            times.append((perf_counter_ns() - start) / 1000)
        tracemalloc.start()
        update()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(
            "face/clip install ms, gain/hidden image/clip us, peak bytes",
            installation,
            median(times),
            peak,
        )


if __name__ == "__main__":
    verify()
