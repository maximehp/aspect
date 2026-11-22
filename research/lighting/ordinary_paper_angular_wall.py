"""Full actual-lamp field on an ordinary artwork sheet with a reciprocal directional wall."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from itertools import pairwise, product
from math import pi

import mpmath as mp
import numpy as np

from .clipped_lamp_moments import LampMoments
from .disk_return_moments import val
from .native_paper_umbra import area, exchange, inside
from .native_wall_outline import aperture, compact_edges, dom, integer_point
from .native_wall_quadratic import Pair, rectangle_field
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, meet
from .studio_lamp_certificate import ranges, rectangles, scene


def square(p, r):
    return tuple((v - r, v + r) for v in p)


@dataclass(frozen=True)
class Bulb:
    position: tuple
    shells: tuple
    origin: tuple
    scales: tuple
    legs: tuple
    wall_z: Fr

    @classmethod
    def compile(cls, data, geom, tri):
        nested = []
        for s in data["sheets"]:
            if s["id"] == "north-wall":
                z = s["center"][2]
                continue
            r = ranges(s)
            flat = next(i for i, span in enumerate(r) if span[0] == span[1])
            nested.append((flat, r))
        # Every original rounded body is tested against its exact native core/radius.
        eye = integer_point(data["lamp"])
        verts = [integer_point(p) for p in tri]
        solids = geom["solids"]
        rows = solids.values() if isinstance(solids, dict) else solids
        legs = tuple(dom["make_leg"](s, eye, verts) for s in rows if s and "core" in s)
        assert len(legs) == len(data["boxes"])
        return cls(
            tuple(data["lamp"]),
            tuple(nested),
            tri[0][:2],
            (tri[1][0] - tri[0][0], tri[2][1] - tri[0][1]),
            legs,
            z,
        )

    def lit(self, w):
        end = (*w, self.wall_z)
        ray = tuple(b - a for a, b in zip(self.position, end))
        for axis, bounds in self.shells:
            if ray[axis]:
                t = (bounds[axis][0] - self.position[axis]) / ray[axis]
                if 0 < t < 1 and all(
                    lo <= a + t * d <= hi
                    for a, d, (lo, hi) in zip(self.position, ray, bounds)
                ):
                    return False
        u, v = ((x - o) / s for x, o, s in zip(w, self.origin, self.scales))
        return not any(dom["blocked"](leg, u, v) for leg in self.legs)


@dataclass(frozen=True)
class AngularWall:
    g: Pair
    bulb: Bulb
    lamp: tuple
    shutters: tuple
    omega: np.ndarray
    emitters: tuple
    views: tuple
    bands: tuple
    base: float
    cap: int
    budget: Fr
    reservations: tuple

    @classmethod
    def compile(cls, data, geom, prepared, source, *, reservations=(), slopes=(8,)):
        g = Pair.compile(data)
        h = g.gap
        cap = 16
        budget = Fr(1, 64)
        assert all(
            a <= l - cap * h and u + cap * h <= b
            for support in (g.P, *reservations)
            for (a, b), (l, u) in zip(g.W, support)
        )
        Q = box(("-.3", "2.5"), (".04", ".4"))
        assert all(
            row == "north-wall" or s == "clear"
            for row, s in rectangles(data, Q).items()
        )
        (x, y), (a, b) = Q
        pg = [mp.mpc(val(s), val(t)) for s, t in ((x, a), (y, a), (y, b), (x, b))]
        edit = LampMoments.compile(
            [((s, t - s), (1,)) for s, t in zip(pg, pg[1:] + pg[:1])], data
        )
        emitters = (g.W, box(("-.4", ".4"), ("1.8", "2.1")))
        bulbs = (source, edit)
        return cls(
            g,
            Bulb.compile(data, geom, prepared[0]),
            bulbs,
            (None, Q),
            np.array([float(S.region(g.W)) for S in bulbs]),
            emitters,
            tuple(rectangle_field(b, h) for b in emitters),
            (),
            0.0,
            cap,
            budget,
            tuple(reservations),
        ).with_slopes(slopes)

    def with_slopes(self, slopes):
        g = self.g
        h = g.gap
        far = max(
            sum(
                max((x - y) ** 2 for x, y in product(w, p))
                for w, p in zip(g.W, support)
            )
            for support in (g.P, *self.reservations)
        )
        base = h * h / (far + h * h) ** 2
        bands = []
        previous = base
        for slope in sorted(set(slopes), reverse=True):
            if slope <= 0:
                raise ValueError("A physical angular opening must have positive width")
            width = h * slope
            density = h * h / (2 * width * width + h * h) ** 2
            if density > previous:
                bands.append((width, float(density - previous) / pi))
                previous = density
        bands = tuple(reversed(bands))
        return replace(self, bands=bands, base=float(base) / pi)

    def receive(self, p):
        lamps = self.base * self.omega
        lamps += np.array([f.weighted_regions(p, self.bands) for f in self.lamp])
        return np.r_[lamps, [g(*map(float, p)) for g in self.views]]

    def projected(self, clip):
        assert any(
            meet(support, clip) == clip for support in (self.g.P, *self.reservations)
        )
        lamps = self.base * float(area(clip)) * self.omega
        lamps += self.band_projection(clip, self.bands)
        return np.r_[
            lamps, [float(exchange(src, clip, self.g.gap)) for src in self.emitters]
        ]

    def band_projection(self, clip, bands):
        return np.array([f.weighted_projected(clip, bands) for f in self.lamp])

    def scales(self, j, reflectance=1):
        rw = float(self.g.wall_rgb[j])
        rp = float(self.g.paper_rgb[j]) * reflectance
        if not 0 <= rp <= 1:
            raise ValueError("Nonpassive paper gain")
        rec = rw * float(1 - self.budget) * self.cap**2 / (1 + self.cap**2)
        return rp / (1 - rp * rec) * np.array([rw, rw, 1, 1])

    def reverse(self, w, whole):
        value = self.base * whole
        for width, weight in self.bands:
            b = meet(self.g.P, square(w, width))
            if b:
                value += weight * (whole if b == self.g.P else self.projected(b))
        return value

    def wall(self, w, q, rates, j, whole, reflectance=1):
        scales = self.scales(j, reflectance)

        def at(p):
            return (self.receive(p) * scales) @ rates if inside(self.g.P, p) else 0.0

        def integral(clip):
            if clip is None:
                read = whole
            else:
                b = meet(self.g.P, clip)
                if not b:
                    return 0.0
                read = self.projected(b)
            return (read * scales) @ rates

        return self.wall_ray(w, q, rates, j, at, integral)

    def wall_ray(self, w, q, rates, j, at, integral, redistribution=None):
        if q[2] <= 0:
            raise ValueError("Direction must leave the cavity side of the wall")
        slopes = tuple(v / q[2] for v in q[:2])
        g = self.g
        p = tuple(a + g.gap * d for a, d in zip(w, slopes))
        source = sum(v for v, b in zip(rates[2:], self.emitters) if inside(b, w))
        rw = float(g.wall_rgb[j])
        height = self.bulb.position[2] - self.bulb.wall_z
        want = tuple((a - b) / height for a, b in zip(self.bulb.position, w))
        if any(inside(support, p) for support in (g.P, *self.reservations)):
            d2 = sum(v * v for v in slopes)
            K = 1 / (pi * float(g.gap) ** 2 * float(1 + d2) ** 2)
            gate = (
                self.base
                + sum(
                    weight
                    for width, weight in self.bands
                    if inside(square(w, width), p)
                )
            ) / K
            if self.bulb.lit(w):
                intensity = sum(
                    v for b, v in zip(self.shutters, rates) if b is None or inside(b, w)
                )
                source += (
                    rw
                    * gate
                    * float(
                        1
                        / (
                            float(height) ** 2
                            * (1 + float(sum(v * v for v in want))) ** 1.5
                        )
                    )
                    * intensity
                )
            if d2 <= self.cap**2:
                source += rw * float(1 - self.budget) * at(p)
            if redistribution is not None:
                source += redistribution(w, p, K)
        elif sum((a - b) ** 2 for a, b in zip(want, slopes)) <= self.budget:
            source += rw * (
                self.base * integral(None)
                + sum(
                    weight * integral(square(w, width)) for width, weight in self.bands
                )
            )
        return source


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx

    from .cosine_lamp_native_patch import midpoint
    from .native_wall_outline import conic

    data = scene()
    geom = arrangement["native_aperture"]()
    with ctx.workprec(280), mp.workdps(55):
        start = perf_counter_ns()
        prepared = aperture(geom)
        edges = compact_edges(prepared=prepared)
        geom_ms = (perf_counter_ns() - start) / 1e6
        start = perf_counter_ns()
        L = LampMoments.compile(edges, data)
        F = AngularWall.compile(data, geom, prepared, L)
        compile_ms = (perf_counter_ns() - start) / 1e6
        tri, bands, _ = prepared
        gx, gw = np.polynomial.legendre.leggauss(48)
        x0, y0 = map(float, tri[0][:2])
        dx, dy = float(tri[1][0] - tri[0][0]), float(tri[2][1] - tri[0][1])
        pts = (("-.597", "1.885"), (".25", "1.94"), ("1", "1.05"))
        points = [tuple(map(Fr, p)) for p in pts]
        clip = box(("-.598", "-.58"), ("1.845", "1.905"))
        w = points[0]
        band_width, band_weight = F.bands[0]
        sub = meet(F.g.P, square(w, band_width))
        assert sub
        height = float(F.bulb.position[2] - F.bulb.wall_z)
        lar = np.array(F.bulb.position[:2], float)

        def section(label, v):
            c, b, a, k, e, f = label[0]
            side = label[1]
            c = (f * v + a) * v + c
            b = b + e * v
            if not k:
                return -c / b
            D = mp.sqrt(max(0, b * b - 4 * k * c))
            return (-b + side * (1 if k > 0 else -1) * D) / (2 * k)

        # Independent tensor quadrature only in validation. Split at the true material
        # boundaries and clip edges before evaluating the physical cosine and source laws.
        def reference(boxes):
            xx, yy = [], []
            for p in points:
                for acc, u in zip((xx, yy), p):
                    acc.extend(float(q) for q in (u - band_width, u, u + band_width))
            for box2 in boxes:
                for acc, (u, v) in zip((xx, yy), box2):
                    acc.extend(
                        float(k)
                        for q in (u, v)
                        for k in (q - band_width, q + band_width)
                    )
            q = F.shutters[1]
            xx.extend(map(float, q[0]))
            yy.extend(map(float, q[1]))
            # Where a curved or linear aperture side crosses an x cut, the 1D
            # integrand can change formula. Include that y in the independent rule.
            for edge in L.edges:
                for cut in xx:
                    for t in edge.roots_at(0, mp.mpf(cut) - val(F.lamp[0].lamp[0])):
                        yy.append(float(edge.point(t).imag + val(F.lamp[0].lamp[1])))
            positions = []
            weights = []
            for l, r, spans in bands:
                if not spans:
                    continue
                a, b = (y0 + dy * float(midpoint(conic["point"](v))) for v in (l, r))
                breaks = sorted({a, b, *(v for v in yy if a < v < b)})
                for low, high in pairwise(breaks):
                    for y, wv in zip(
                        (low + high + (high - low) * gx) / 2, (high - low) * gw / 2
                    ):
                        v = (mp.mpf(y) - y0) / dy
                        for left, right in spans:
                            xl, xr = [
                                x0 + dx * float(section(s, v)) for s in (left, right)
                            ]
                            cuts = sorted({xl, xr, *(v for v in xx if xl < v < xr)})
                            for l, h in pairwise(cuts):
                                x = (l + h + (h - l) * gx) / 2
                                positions.append(
                                    np.column_stack((x, np.full_like(x, y)))
                                )
                                weights.append(wv * (h - l) * gw / 2)
            w = np.vstack(positions)
            mass = np.concatenate(weights)
            mass *= height / (height * height + np.sum((w - lar) ** 2, axis=1)) ** 1.5
            return w, mass

        # Include actual W and P reads. All verification nodes disappear from the published object.
        pos, mass = reference((clip, sub, F.g.P))
        width = float(band_width)
        h = float(F.g.gap)
        q = F.shutters[1]
        qi = (
            (pos[:, 0] >= float(q[0][0]))
            & (pos[:, 0] <= float(q[0][1]))
            & (pos[:, 1] >= float(q[1][0]))
            & (pos[:, 1] <= float(q[1][1]))
        )
        lamps = np.c_[mass, mass * qi]
        whole = F.projected(F.g.P)
        for p in points:
            distances = pos - np.array(p, float)
            K = h * h / (pi * (h * h + np.sum(distances**2, axis=1)) ** 2)
            profile = F.base + band_weight * (np.max(abs(distances), axis=1) <= width)
            bare = K @ lamps
            read = F.receive(p)
            assert np.allclose(read[:2], profile @ lamps, rtol=2e-9, atol=0), (
                read[:2],
                profile @ lamps,
            )
            s = F.scales(0)
            I = float(data["rgb"][0])
            print(
                "p, native bare first, retained fraction, settled red paper",
                p,
                float(bare[0]) * float(F.g.wall_rgb[0]) * I,
                read[0] / bare[0],
                I * s[0] * read[0],
            )

        def area_ref(b):
            R = np.array(b, float)
            area_weight = np.prod(
                np.maximum(
                    0,
                    np.minimum(R[:, 1], pos + width) - np.maximum(R[:, 0], pos - width),
                ),
                axis=1,
            )
            return (F.base * float(area(b)) + band_weight * area_weight) @ lamps

        for b in (clip, sub, F.g.P):
            assert np.allclose(F.projected(b)[:2], area_ref(b), rtol=2e-9, atol=0)
        reverse = F.reverse(w, whole)
        assert np.allclose(
            reverse[:2],
            F.base * area_ref(F.g.P) + band_weight * area_ref(sub),
            rtol=2e-9,
            atol=0,
        )
        p = points[0]
        hidden = F.receive(p)
        regional = F.projected(clip)
        for j in range(3):
            rw = float(F.g.wall_rgb[j])
            cap = rw * float(1 - F.budget) * F.cap**2 / (1 + F.cap**2)
            for gain in (1, 0.45):
                rp = gain * float(F.g.paper_rgb[j])
                s = F.scales(j, gain)
                for rates in (
                    np.array([float(data["rgb"][j]), 0, 0, 0]),
                    np.array([0, 0, 1.0, 0]),
                    np.array([11.0, 7.0, 0.2, 0.17]),
                ):
                    J = hidden * s @ rates
                    fresh = np.linalg.solve(
                        [[1, -rp], [-cap, 1]],
                        [0, (hidden * np.array([rw, rw, 1, 1])) @ rates],
                    )
                    assert np.isclose(fresh[0], J, rtol=1e-14, atol=0)
                    q = (0, 0, Fr(1))
                    Jw = F.wall(p, q, rates, j, whole, gain)
                    ray = tuple(
                        a - b for a, b in zip(F.bulb.position, (*w, F.bulb.wall_z))
                    )
                    if F.bulb.lit(p):
                        assert Jw >= rw * float(1 - F.budget) * J
                    if not inside(
                        F.g.P, tuple(a + F.g.gap * b / ray[2] for a, b in zip(w, ray))
                    ):
                        ret = F.wall(w, ray, rates, j, whole, gain)
                        assert np.isclose(
                            ret,
                            (reverse * s) @ rates * rw
                            + sum(
                                a for a, b in zip(rates[2:], F.emitters) if inside(b, w)
                            ),
                        )
        red = F.scales(0) * np.array([30, 0, 0, 0])
        ray = tuple(a - b for a, b in zip(F.bulb.position, (*w, F.bulb.wall_z)))
        print(
            "red paper clip, wall native cap, wall bulb direction",
            regional @ red,
            F.wall(w, (0, 0, Fr(1)), np.array([30, 0, 0, 0]), 0, whole),
            F.wall(w, ray, np.array([30, 0, 0, 0]), 0, whole),
        )
        print(
            "source unit solid angles, geometry/preparation ms, red loop",
            F.omega,
            geom_ms,
            compile_ms,
            1 - float(F.g.paper_rgb[0]) / F.scales(0)[2],
        )
        for fun in (
            lambda: F.receive(p),
            lambda: F.projected(clip),
            lambda: F.reverse(w, whole),
            lambda: (hidden * F.scales(0, 0.81)) @ np.array([14, 3, 0.2, 0.4]),
        ):
            times = []
            for _ in range(5):
                start = perf_counter_ns()
                fun()
                times.append((perf_counter_ns() - start) / 1e6)
            tracemalloc.start()
            fun()
            _, pk = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            print("median ms / incremental Python bytes", median(times), pk)


if __name__ == "__main__":
    verify()
