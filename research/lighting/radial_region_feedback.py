"""Rectangular pinhole reads of ordinary matte feedback with a reciprocal wall finish."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import pi

import mpmath as mp
import numpy as np
from flint import ctx

from .bare_radial_receiver import RadialWall, direction, domain
from .disk_return_moments import val
from .frozen_radial_endpoints import Endpoints
from .native_wall_outline import compact_edges
from .planar_native_umbra import arrangement
from .radial_retro_feedback import Wall
from .studio_lamp_certificate import rectangles, scene


@dataclass(frozen=True)
class RegionWall:
    old: Wall
    anchor: Fr
    strength: Fr
    sources: tuple

    @classmethod
    def freeze(cls, data, geom, edges):
        old = Wall.compile(data, geom, edges)
        anchor = sum(domain[0]) / 2
        assert old.source.clearance > Fr(2, 5)
        assert 2 * max(abs(r - anchor) for r in domain[0]) / Fr(2, 5) == Fr(3, 10)
        # A shuttered positive angular increment of the same lamp, with independent strength.
        Q = ((Fr(-3, 10), Fr(5, 2)), (Fr(1, 25), Fr(2, 5)))
        assert all(
            name == "north-wall" or state == "clear"
            for name, state in rectangles(data, Q).items()
        )
        (x0, x1), (y0, y1) = Q
        pts = [
            mp.mpc(val(x), val(y)) for x, y in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))
        ]
        cut = [((a, b - a), (1,)) for a, b in zip(pts, pts[1:] + pts[:1])]
        edit = RadialWall.freeze(data, geom, cut)
        return cls(
            old,
            anchor,
            Fr(3, 4),
            (Endpoints.compile(old.source), Endpoints.compile(edit)),
        )

    def geometry(self, w):
        a, b = direction
        x, y = (p - q for p, q in zip(w, self.old.lamp))
        return a * x + b * y, a * y - b * x

    def lobe(self, w, t):
        xi, eta = self.geometry(w)
        if eta > -Fr(2, 5) or all(l <= x <= h for x, (l, h) in zip(w, self.old.dark)):
            return 0
        r, z = t
        D = (r - xi) ** 2 + eta**2 + z * z
        return self.strength * (1 - 4 * (r - self.anchor) * (r - xi) / D)

    def point_drives(self, t):
        r, z = t
        return np.array(
            [
                float(self.strength) * (v + float(r - self.anchor) * dv)
                for v, dv in (s.field(r, z, derivative=True) for s in self.sources)
            ]
        )

    def rectangle_drives(self, box):
        (l, h), (b, t) = box
        return np.array(
            [
                float(self.strength)
                * (
                    float(h - self.anchor) * s.height_integral(h, b, t)
                    - float(l - self.anchor) * s.height_integral(l, b, t)
                )
                for s in self.sources
            ]
        )

    def reverse_constant(self, w, box):
        xi, eta = self.geometry(w)
        if eta > -Fr(2, 5) or all(l <= x <= h for x, (l, h) in zip(w, self.old.dark)):
            return 0.0
        (l, h), (b, t) = box

        def end(r):
            d = (r - xi) ** 2 + eta**2
            return (
                float(
                    (r - self.anchor)
                    * (-eta)
                    * (t * t - b * b)
                    / (2 * (d + b * b) * (d + t * t))
                )
                / pi
            )

        return float(self.strength) * (end(h) - end(l))


def signed_source_area(edges, lamp, H, order):
    # Independent verification via direct integration of physical lamp power in oriented fans.
    gx, gw = np.polynomial.legendre.leggauss(order)
    t = (gx + 1) / 2
    weights = gw / 2
    origin = complex(-1.5, 1.0)
    positions = []
    weights2 = []
    for num, den in edges:
        n = np.array(num, complex)
        d = np.array(den, float)
        ev = np.polynomial.polynomial.polyval
        v = ev(t, d)
        w = ev(t, n) / v
        dw = (
            ev(t, np.polynomial.polynomial.polyder(n))
            - w * ev(t, np.polynomial.polynomial.polyder(d))
        ) / v
        ray = w - origin
        jac = (ray.conjugate() * dw).imag
        xy = origin + t[:, None] * ray
        m = (
            (weights * t)[:, None]
            * (jac * weights)
            * H
            / (H * H + abs(xy - lamp) ** 2) ** 1.5
        )
        positions.extend(xy.ravel())
        weights2.extend(m.ravel())
    return np.array(positions), np.array(weights2)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    data = scene()
    geom = arrangement["native_aperture"]()
    with mp.workdps(60), ctx.workprec(285):
        edges = compact_edges(geom)
        start = perf_counter_ns()
        owner = RegionWall.freeze(data, geom, edges)
        cold = (perf_counter_ns() - start) / 1e6
        lamp = complex(*map(float, owner.old.lamp))
        axis = complex(*map(float, direction))
        cut = [
            complex(a, b)
            for a, b in ((-0.3, 0.04), (2.5, 0.04), (2.5, 0.4), (-0.3, 0.4))
        ]
        qedges = [((a, b - a), (1,)) for a, b in zip(cut, cut[1:] + cut[:1])]
        verification = [
            signed_source_area(es, lamp, float(owner.old.source.H), 24)
            for es in (edges, qedges)
        ]
        target = (Fr(8371, 1000), Fr(19, 1000))
        clip = ((Fr(835, 100), Fr(8437, 1000)), (Fr(17, 1000), Fr(23, 1000)))

        def kernel(w, r, z):
            d = (w - lamp) * axis.conjugate()
            D = (r - d.real) ** 2 + d.imag**2 + z * z
            base = z * (-d.imag) / (pi * D**2)
            return 0.75 * base * (1 - 4 * (r - float(owner.anchor)) * (r - d.real) / D)

        def physical(r, z):
            return np.array([m @ kernel(w, r, z) for w, m in verification])

        t = tuple(map(float, target))
        with ctx.workprec(160):
            points = owner.point_drives(target)
            areas = owner.rectangle_drives(clip)
            assert np.allclose(points, physical(*t), atol=0, rtol=2e-11), (
                points,
                physical(*t),
            )
            gx, gw = np.polynomial.legendre.leggauss(9)

            def rule(span):
                a, b = map(float, span)
                return zip((a + b + (b - a) * gx) / 2, gw * (b - a) / 2)

            area_ref = sum(
                wx * wy * physical(x, y)
                for (x, wx), (y, wy) in product(rule(clip[0]), rule(clip[1]))
            )
            assert np.allclose(area_ref, areas, rtol=2e-11, atol=0), (area_ref, areas)
            # Independent reverse from a change in uniform self emission, checked at two native locations.
            for w in ((Fr(1), Fr(1, 4)), (Fr(-2, 10), Fr(3, 10))):
                ray = sum(
                    wx * wy * kernel(complex(*map(float, w)), x, y)
                    for (x, wx), (y, wy) in product(rule(clip[0]), rule(clip[1]))
                )
                assert np.isclose(
                    ray, owner.reverse_constant(w, clip), rtol=3e-13, atol=0
                )
            print(
                "compile ms; two independent drives: point, region; physical relative errors",
                cold,
                points,
                areas,
                np.max(abs(points / physical(*t) - 1)),
                np.max(abs(areas / area_ref - 1)),
            )
            assert abs(np.linalg.det([points, areas])) > 1e-22
            for rho, j in product((Fr(91, 100), Fr(35, 100)), range(3)):
                intensity = float(data["rgb"][j])
                rates = np.array([intensity, 0.65 * intensity])
                point = owner.old.settle(points @ rates, rho, j, 1)
                region = owner.old.settle(areas @ rates, rho, j, 1)
                rw = float(owner.old.rgb[j])
                mass = owner.old.mass
                fresh = np.linalg.solve(
                    [[1.0, -float(rho)], [-rw * mass, 1]],
                    [[0, 0], [rw * physical(*t) @ rates, rw * area_ref @ rates]],
                )
                assert np.allclose([point, region], fresh[0], rtol=3e-11, atol=0)
                if j == 0:
                    print(
                        "gain / full red bulb point and two-drive point/region",
                        float(rho),
                        owner.old.settle(points[0], rho, j, intensity),
                        point,
                        region,
                    )
            for fun, args in (
                (owner.point_drives, (target,)),
                (owner.rectangle_drives, (clip,)),
                (
                    lambda: (
                        owner.old.settle(points @ rates, 0.7, 0, 1),
                        owner.old.settle(areas @ rates, 0.7, 0, 1),
                    ),
                    (),
                ),
            ):
                times = []
                for _ in range(31):
                    start = perf_counter_ns()
                    fun(*args)
                    times.append((perf_counter_ns() - start) / 1e6)
                tracemalloc.start()
                fun(*args)
                _, pk = tracemalloc.get_traced_memory()
                tracemalloc.stop()
                print("median ms/traced bytes", fun.__name__, median(times), pk)


if __name__ == "__main__":
    verify()
