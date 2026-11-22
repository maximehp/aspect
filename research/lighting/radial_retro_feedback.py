"""Full ordinary lamp drive and point-local repeated returns on a radial matte face."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import atan, pi

import mpmath as mp

from .bare_radial_receiver import RadialWall, direction, domain
from .native_wall_outline import compact_edges
from .native_wall_quadratic import Pair
from .planar_native_umbra import arrangement
from .studio_lamp_certificate import rectangles, scene


@dataclass(frozen=True)
class Wall:
    source: RadialWall
    lamp: tuple
    cap: int
    rgb: tuple
    mass: float
    dark: tuple

    @classmethod
    def compile(cls, data, geom, edges):
        old = RadialWall.freeze(data, geom, edges)
        g = Pair.compile(data)
        cap = 16
        footprint = tuple(
            tuple(sorted(l + k * r for r in domain[0]))
            for l, k in zip(data["lamp"], direction)
        )
        dark = tuple(
            (a - cap * domain[1][1], b + cap * domain[1][1]) for a, b in footprint
        )
        assert all(a <= l < h <= b for (a, b), (l, h) in zip(g.W, dark))
        assert rectangles(data, dark)["window-above"] == "blocked"
        mass = (atan(cap) - cap / (1 + cap**2)) / pi
        return cls(old, tuple(data["lamp"][:2]), cap, g.wall_rgb, mass, dark)

    def hit(self, w, q):
        # Physical incoming/outgoing directions are specified from the wall.
        ex, ey = direction
        denom = ex * q[1] - ey * q[0]
        if not denom or q[2] <= 0:
            return None
        dx, dy = (a - b for a, b in zip(w, self.lamp))
        scale = (ey * dx - ex * dy) / denom
        if scale <= 0 or denom <= 0:
            return None
        r = ex * (dx + scale * q[0]) + ey * (dy + scale * q[1])
        z = scale * q[2]
        return (r, z) if all(a <= v <= b for v, (a, b) in zip((r, z), domain)) else None

    def wall_cap(self, w, q, material, published, j):
        hit = self.hit(w, q)
        if hit is None or q[0] ** 2 + q[1] ** 2 > self.cap**2 * q[2] ** 2:
            return 0
        return float(self.rgb[j]) * published(hit, material(hit), j)

    def settle(self, geom_read, rho, j, intensity):
        if not 0 <= rho <= 1:
            raise ValueError("The Lambertian albedo must lie in [0,1]")
        rw = float(self.rgb[j])
        return (
            float(geom_read)
            * float(intensity)
            * rw
            * float(rho)
            / (1 - float(rho) * rw * self.mass)
        )


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import numpy as np
    from flint import ctx
    from scipy.integrate import quad

    data = scene()
    geom = arrangement["native_aperture"]()
    with ctx.workprec(300), mp.workdps(60):
        edges = compact_edges(geom)
        owner = Wall.compile(data, geom, edges)
        # Independently integrate both projected cosines over the complete cap.
        mass = (
            quad(lambda theta: max(0, np.cos(theta)), -pi, pi)[0]
            * quad(lambda t: t * t / (1 + t * t) ** 2, 0, owner.cap)[0]
            / pi
        )
        assert abs(mass - owner.mass) < 3e-15
        r, z = Fr(84, 10), Fr(2, 100)
        ref = owner.source.field(r, z)
        lo, hi = domain[1]
        sl = owner.source.height_integral(r, lo, hi)
        # Direct physical-area integration over the actual source, with height eliminated
        # in the original two-cosine kernel. This tests the line read independently.
        from scipy.integrate import quad_vec

        basept = complex(-1.5, 1)
        lamp = complex(*map(float, data["lamp"][:2]))
        axis = complex(*map(float, direction))
        tgt = lamp + float(r) * axis
        H = float(owner.source.H)
        physical = np.zeros(2)
        for N, D in edges:
            N = np.array(N, complex)
            D = np.array(D, float)
            dn = np.polynomial.polynomial.polyder(N)
            dd = np.polynomial.polynomial.polyder(D)

            def edge(t, N=N, D=D, dn=dn, dd=dd):
                ev = np.polynomial.polynomial.polyval
                den = ev(t, D)
                b = ev(t, N) / den
                db = (ev(t, dn) - b * ev(t, dd)) / den
                ray = b - basept
                jac = (ray.conjugate() * db).imag

                def flux(s):
                    w = basept + s * ray
                    y = ((w - lamp) * axis.conjugate()).imag
                    dist = abs(w - tgt) ** 2
                    common = (
                        -y * H * s * jac / (pi * (H * H + abs(w - lamp) ** 2) ** 1.5)
                    )
                    return common * np.array(
                        [
                            float(z) / (dist + float(z) ** 2) ** 2,
                            (float(hi) ** 2 - float(lo) ** 2)
                            / (2 * (dist + float(lo) ** 2) * (dist + float(hi) ** 2)),
                        ]
                    )

                return quad_vec(flux, 0, 1, epsabs=1e-16, epsrel=3e-11)[0]

            physical += quad_vec(edge, 0, 1, epsabs=1e-16, epsrel=3e-11)[0]
        assert np.allclose(physical, [float(ref), float(sl)], rtol=2e-12, atol=0)
        print(
            "whole projected cone; source point and full height check",
            owner.mass,
            physical,
            flush=True,
        )
        print("complete red height/rho/point for full and changed material")
        # A complete two-material rectangle, then a separate triangle selected after freeze.
        for rho, j in product((Fr(91, 100), Fr(35, 100)), range(3)):
            I = data["rgb"][j]

            def evaluate(hit, material, j):
                return owner.settle(
                    owner.source.field(*hit), material, j, data["rgb"][j]
                )

            def triangle(hit, rho=rho):
                rr, zz = hit
                u = (rr - domain[0][0]) / (domain[0][1] - domain[0][0])
                v = (zz - lo) / (hi - lo)
                return rho if 0 <= u <= 1 and 0 <= v <= 1 and u + v <= 1 else 0

            def material(hit, rho=rho):
                return rho if hit[0] <= r else rho / 2

            J = owner.settle(ref, rho, j, I)
            L = owner.settle(sl, rho, j, I)
            fresh = np.linalg.solve(
                [[1, -float(rho)], [-mass * float(owner.rgb[j]), 1]],
                [0, physical[0] * float(I * owner.rgb[j])],
            )
            assert np.isclose(fresh[0], J, rtol=2e-12, atol=0)
            point = tuple(l + k * r for l, k in zip(owner.lamp, direction))
            w = (point[0] + z * direction[1], point[1] - z * direction[0])
            q = (point[0] - w[0], point[1] - w[1], z)
            for material_fn in (material, triangle):
                assert owner.hit(w, q) == (r, z)
                ret = owner.wall_cap(w, q, material_fn, evaluate, j)
                assert np.isclose(ret, J * float(owner.rgb[j]), rtol=2e-14, atol=0)
            if j == 0:
                print(
                    float(rho),
                    J,
                    L,
                    ret,
                    "gain/first",
                    J / (float(rho) * physical[0] * float(I * owner.rgb[j])),
                )
        times = []
        for _ in range(1001):
            start = perf_counter_ns()
            owner.settle(ref, 0.77, 0, 18)
            owner.settle(sl, 0.77, 0, 18)
            times.append((perf_counter_ns() - start) / 1000)
        tracemalloc.start()
        owner.settle(ref, 0.77, 0, 18)
        owner.settle(sl, 0.77, 0, 18)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        start = perf_counter_ns()
        owner.source.height_integral(r, lo, hi)
        elapsed = (perf_counter_ns() - start) / 1e6
        print(
            "height endpoint ms; cached intensity/reflectance, both reads us/B",
            elapsed,
            median(times),
            peak,
        )


if __name__ == "__main__":
    verify()
