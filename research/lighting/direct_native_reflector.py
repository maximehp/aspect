"""Direct native-to-matte planar attachment through escape-angle surface coatings."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import pi

import mpmath as mp
import numpy as np

from .bulk_rectangle_moments import BASIS, gram
from .conic_solid_angle import first_moments, solid_angle
from .native_residual_disk import certify_dark_sleeve
from .native_wall_outline import compact_edges
from .native_wall_quadratic import Pair
from .planar_gap_exchange import area2, cross, difference, orient, sides
from .prepared_bilinear_crossing import CornerField
from .rectangle_lamp_program import rectangle
from .spatial_native_bulk import axes, shape, square_mass
from .studio_lamp_certificate import scene
from .tilted_polygon_exchange import coupling, dot, polygon_view, sub


@dataclass(frozen=True)
class Frozen:
    g: Pair
    center: tuple
    nx: Fr
    nz: Fr
    radius: Fr
    coat: float
    trial: tuple
    charts: tuple
    views: tuple
    D: np.ndarray
    lamp: np.ndarray

    @classmethod
    def compile(cls, data, omega, first):
        g = Pair.compile(data)
        nx, nz = Fr(228, 12997), Fr(12995, 12997)
        center = (Fr(133, 50), Fr(2), g.gap / 2)
        radius = Fr(1, 10)
        # Only the old chart and its dark cone are reserved. There is no object here yet.
        certify_dark_sleeve(data, center, nx, nz, radius)
        wall = (1, Fr(17, 1000), Fr(-12, 1000), 0)
        paper = (1, Fr(-14, 1000), 0, Fr(23, 1000))
        trial = (wall, paper)
        charts = (axes(g.W), axes(g.P))
        # Direct single-rectangle outgoing fields; the carrier is bilinear on the whole face.
        views = []
        for box, co, (ax, ay) in zip((g.W, g.P), trial, charts):
            pieces = [(box, (ax[i], ay[j]), q) for (i, j), q in zip(BASIS, co) if q]
            views.append(CornerField.compile(pieces, g.gap))
        smin = min(
            nx * (center[0] - x) + nz * (center[2] - z)
            for box, z in ((g.W, 0), (g.P, g.gap))
            for x, y in product(*box)
        )
        zmin = g.gap / 2 - nx * radius
        assert zmin > 0 and smin > 0 and nx * nx + nz * nz == 1
        assert all(
            sum((abs(q - f) + radius) ** 2 for q, f in zip((x, y, z), center)) < 8**2
            for box, z in ((g.W, 0), (g.P, g.gap))
            for x, y in product(*box)
        )
        Kmin = zmin * smin / (4 * 8**4)
        extrema = [
            (min(v), max(v))
            for co in trial
            for v in [
                [
                    co[0] + i * co[1] + j * co[2] + i * j * co[3]
                    for i, j in product((-1, 1), repeat=2)
                ]
            ]
        ]
        assert (
            extrema[0][0] > max(g.wall_rgb) * extrema[1][1]
            and extrema[1][0] > max(g.paper_rgb) * extrema[0][1]
        )
        dmax = max(extrema[0][1] / min(g.wall_rgb), extrema[1][1] / min(g.paper_rgb))
        strength = Kmin / dmax
        overlap = (
            np.array(wall, float)
            @ gram(g.W, g.P, g.W, g.P, g.gap)
            @ np.array(paper, float)
        )
        W2, P2 = (square_mass(b, b, v) for b, v in zip((g.W, g.P), trial))
        D = np.array(
            [
                float(W2 / rw + P2 / rp) - 2 * overlap
                for rw, rp in zip(g.wall_rgb, g.paper_rgb)
            ]
        )
        light = data["lamp"]
        weighted = (
            shape(charts[0], wall, light[:2]) * omega
            + float(wall[1] * charts[0][0][1][1]) * first.real
            + float(wall[2] * charts[0][1][1][1]) * first.imag
        )
        bulb = np.array([float(q) * float(weighted) for q in data["rgb"]])
        return cls(
            g,
            center,
            nx,
            nz,
            radius,
            float(strength),
            trial,
            charts,
            tuple(views),
            D,
            bulb,
        )

    def profile(self, p, paper):
        return shape(self.charts[int(paper)], self.trial[int(paper)], p)

    def residual(self, p, paper, j):
        gain = (self.g.paper_rgb if paper else self.g.wall_rgb)[j]
        return self.profile(p, paper) / float(gain) - self.views[1 - int(paper)](
            *map(float, p)
        )

    def world(self, t):
        u, v = t
        return (
            self.center[0] + self.nz * u,
            self.center[1] + v,
            self.center[2] - self.nx * u,
        )

    @property
    def normal(self):
        return (-self.nx, 0, -self.nz)

    def escape_factor(self, p, paper, t, j):
        """t is the actual forward ray intersection (local chart), or None on a miss."""
        if t is None or dot(t, t) > self.radius**2:
            return 1.0
        x = (*p, self.g.gap if paper else 0)
        delta = sub(self.world(t), x)
        K = (
            abs(float(delta[2]))
            * float(-dot(delta, self.normal))
            / (pi * float(dot(delta, delta)) ** 2)
        )
        return self.coat * self.residual(p, paper, j) / K

    def intercept(self, p, paper, direction):
        """Local coordinates of a forward chart crossing on a physical outgoing ray."""
        x = (*p, self.g.gap if paper else 0)
        if direction[2] >= 0 if paper else direction[2] <= 0:
            return None
        den = -dot(direction, self.normal)
        if den <= 0:
            return None
        dist = -dot(sub(self.center, x), self.normal) / den
        rel = tuple(a + dist * v - b for a, v, b in zip(x, direction, self.center))
        return (self.nz * rel[0] - self.nx * rel[2], rel[1])

    def old_change(self, p, paper, direction, amplitude, j):
        t = self.intercept(p, paper, direction)
        return amplitude * self.profile(p, paper) * self.escape_factor(p, paper, t, j)

    def wall_source(self, box):
        if not all(l <= a < b <= r for (a, b), (l, r) in zip(box, self.g.W)):
            raise ValueError("Emitting rectangle outside original wall")
        # Reciprocity cancels the local self-emission before applying the native reaction.
        surface = np.array(self.trial[1], float)
        return gram(self.g.W, self.g.P, box, self.g.P, self.g.gap)[0] @ surface


@dataclass(frozen=True)
class DirectFace:
    old: Frozen
    cells: tuple
    source: tuple
    area: float
    flux: np.ndarray

    @classmethod
    def attach(cls, old, materials, sources):
        polygons = orient(tuple(p for p, r in materials))
        cells = tuple(zip(polygons, (r for p, r in materials)))
        if not all(
            0 < r <= 1 and all(dot(p, p) < old.radius**2 for p in pg) for pg, r in cells
        ):
            raise ValueError(
                "Matte region outside the supported window or albedo range"
            )
        sources = tuple(tuple((x, y, 0) for x, y in rectangle(b)) for b in sources)
        weighted = float(sum(r * area2(pg) / 2 for pg, r in cells))
        F = np.array(
            [
                sum(
                    float(r) * coupling(src, tuple(old.world(v) for v in reversed(pg)))
                    for pg, r in cells
                )
                for src in sources
            ]
        )
        return cls(old, cells, sources, weighted, F)

    def settle(self, rate, intrinsic, gain, j):
        if not 0 <= gain <= 1:
            raise ValueError("Nonpassive reflector gain")
        k = self.old.coat
        loop = k * k * gain * self.area * self.old.D[j]
        first = k * gain * (self.flux @ rate + k * self.area * intrinsic)
        m = first / (1 - loop)
        return m, intrinsic + self.old.D[j] * m, first * loop / (1 - loop)

    def point(self, t, rate, read, gain):
        for pg, rho in self.cells:
            if all(
                cross(difference(b, a), difference(t, a)) >= 0 for a, b in sides(pg)
            ):
                break
        else:
            raise ValueError("Position lies outside the attached surface")
        p = self.old.world(t)
        direct = sum(
            r * polygon_view(p, self.old.normal, src)
            for r, src in zip(rate, self.source)
        )
        return float(rho) * gain * (direct + self.old.coat * read)

    def prepare_clip(self, cell, piece):
        pg, rho = self.cells[cell]
        if not all(
            all(cross(difference(q, p), difference(z, p)) >= 0 for p, q in sides(pg))
            for z in piece
        ):
            raise ValueError("Clipped polygon crosses the selected material")
        face = tuple(self.old.world(t) for t in reversed(piece))
        return float(rho) * float(area2(piece)) / 2, float(rho) * np.array(
            [coupling(src, face) for src in self.source]
        )

    def clip(self, prepared, rate, read, gain):
        area, flux = prepared
        return gain * (flux @ rate + self.old.coat * area * read)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx
    from scipy.integrate import dblquad

    d = scene()
    w = next(x for x in d["sheets"] if x["id"] == "north-wall")
    H = d["lamp"][2] - w["center"][2]
    with mp.workdps(48), ctx.workprec(190):
        contour = compact_edges()
        om = solid_angle(contour, d["lamp"][:2], H)
        first = first_moments(contour, d["lamp"][:2], H)
        t = perf_counter_ns()
        g = Frozen.compile(d, om, first)
        prep = (perf_counter_ns() - t) / 1e6
    emit = (g.g.W, ((Fr(-3, 10), Fr(5, 2)), (Fr(1, 25), Fr(2, 5))))
    supply = np.array([g.wall_source(b) for b in emit])
    base = rectangle(((Fr(-1, 25), Fr(3, 100)), (Fr(-3, 100), Fr(1, 50))))
    spin = tuple(
        (Fr(3, 5) * x - Fr(4, 5) * y + Fr(1, 100), Fr(4, 5) * x + Fr(3, 5) * y)
        for x, y in base
    )
    a, b, c, e = spin
    tilted = (((a, b, c), Fr(2, 3)), ((a, c, e), Fr(9, 10)))
    triangle = (
        (
            (
                (Fr(-1, 20), Fr(1, 100)),
                (Fr(2, 100), Fr(-3, 100)),
                (Fr(1, 25), Fr(1, 25)),
            ),
            Fr(4, 5),
        ),
    )
    print(
        "frozen k, reaction & actual native bulb reads / prep ms",
        g.coat,
        g.D,
        g.lamp,
        prep,
    )
    for materials in (tilted, triangle):
        t = perf_counter_ns()
        face = DirectFace.attach(g, materials, emit)
        pg, rho = face.cells[0]
        mid = tuple(sum(p[i] for p in pg) / len(pg) for i in (0, 1))
        piece = tuple(tuple((3 * v + 2 * m) / 5 for v, m in zip(p, mid)) for p in pg)
        clip = face.prepare_clip(0, piece)
        build = (perf_counter_ns() - t) / 1e6

        def integrate_triangle(poly, field):
            p, a, b = (np.array(z, float) for z in poly)
            u, v = a - p, b - p
            jac = abs(u[0] * v[1] - u[1] * v[0])
            return dblquad(
                lambda y, x: jac * (1 - x) * field(p + x * u + y * (1 - x) * v),
                0,
                1,
                0,
                1,
                epsabs=1e-30,
                epsrel=3e-9,
            )[0]

        def physical(src, poly):
            return integrate_triangle(
                poly, lambda uv: polygon_view(g.world(uv), g.normal, src)
            )

        def geometry(delta):
            return abs(float(delta[2]) * float(dot(delta, g.normal))) / (
                pi * float(dot(delta, delta)) ** 2
            )

        for f, src in zip(face.flux, face.source):
            fresh = sum(float(r) * physical(src, pg) for pg, r in face.cells)
            assert np.isclose(f, fresh, rtol=3e-9, atol=2e-14)
        for t0 in (mid, *pg):
            for paper, p in ((True, (-0.595, 1.864)), (False, (3.3, 3.6))):
                assert 0 < g.escape_factor(p, paper, t0, 0) <= 1
                ray = sub(g.world(t0), (*p, g.g.gap if paper else 0))
                assert np.allclose(
                    np.array(g.intercept(p, paper, ray), float), np.array(t0, float)
                )
        for name, rate, native in (
            ("bulb", np.zeros(2), g.lamp[0]),
            ("uniform W", np.array([1.0, 0]), supply[0]),
            ("spatial W", np.array([0.35, 0.9]), np.array([0.35, 0.9]) @ supply),
            ("calibration", np.zeros(2), g.D[0]),
        ):
            for gain in (0.35, 0.7):
                m, read, extra = face.settle(rate, native, gain, 0)
                raw = np.linalg.solve(
                    [[1, -g.D[0]], [-(g.coat**2) * gain * face.area, 1]],
                    [native, g.coat * gain * (face.flux @ rate)],
                )
                assert np.allclose(raw, (read, m), rtol=3e-15, atol=0) and extra > 0
                cp = face.clip(clip, rate, read, gain)
                physical_cp = (
                    gain
                    * float(rho)
                    * (
                        sum(
                            s * physical(src, piece)
                            for s, src in zip(rate, face.source)
                        )
                        + g.coat * read * float(area2(piece)) / 2
                    )
                )
                assert np.isclose(cp, physical_cp, rtol=3e-9, atol=1e-15)
                if gain == 0.7:
                    print(
                        "pose/source; absolute new point, clip; old hidden change; beyond first return",
                        len(materials),
                        name,
                        face.point(mid, rate, read, gain),
                        cp,
                        m * g.profile((-0.595, 1.864), True),
                        extra,
                    )
                if gain == 0.7 and name == "spatial W":
                    assert (
                        abs(
                            face.point(mid, rate, read, gain)
                            - face.point(piece[0], rate, read, gain)
                        )
                        > 1e-9
                    )
                    for paper, oldp in ((True, (-0.595, 1.864)), (False, (2.50, 2.02))):

                        def back(
                            t0,
                            oldp=oldp,
                            paper=paper,
                            face=face,
                            rate=rate,
                            read=read,
                            gain=gain,
                        ):
                            ray = sub(g.world(t0), (*oldp, g.g.gap if paper else 0))
                            f = g.escape_factor(
                                oldp, paper, g.intercept(oldp, paper, ray), 0
                            )
                            return (
                                geometry(ray)
                                * f
                                * face.point(tuple(t0), rate, read, gain)
                            )

                        returned = sum(
                            integrate_triangle(poly, back) for poly, _ in face.cells
                        )
                        assert np.isclose(
                            returned, m * g.residual(oldp, paper, 0), rtol=5e-9, atol=0
                        )
                        vertical = (0, 0, -1 if paper else 1)
                        assert np.isclose(
                            g.old_change(oldp, paper, vertical, m, 0),
                            m * g.profile(oldp, paper),
                            atol=0,
                        )
        times = []
        for _ in range(501):
            t = perf_counter_ns()
            m, read, _ = face.settle(rate, native, 0.35, 0)
            face.clip(clip, rate, read, 0.35)
            g.profile((-0.595, 1.864), True) * m
            times.append((perf_counter_ns() - t) / 1000)
        tracemalloc.start()
        m, read, _ = face.settle(rate, native, 0.35, 0)
        face.clip(clip, rate, read, 0.35)
        g.profile((-0.595, 1.864), True) * m
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(
            "face+clip preparation ms / gain with two reads us / peak",
            build,
            median(times),
            peak,
        )


if __name__ == "__main__":
    verify()
