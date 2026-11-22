"""Independent tilted opaque planes and a reciprocal, one-sided affine return on the native wall."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import prod

import numpy as np

from .native_depth_handoff import FrozenWall
from .planar_gap_exchange import area2, cross, difference, orient, sides
from .projected_polygon_exchange import weighted_exchange
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import WallLamp, rectangles
from .tilted_polygon_exchange import dot, polygon_view, sub


def inside(point, box):
    return all(l <= v <= r for v, (l, r) in zip(point, box))


@dataclass(frozen=True)
class AffineWall:
    old: FrozenWall
    core: tuple
    center: tuple
    scale: Fr
    footprint: tuple
    lamp: tuple
    H: Fr
    lit: WallLamp
    strength: float
    ceiling: int

    @classmethod
    def freeze(cls, data, omega):
        old = FrozenWall.compile(data, omega)
        g = old.g
        core = (Fr(0), Fr(11, 50))
        center = tuple((a + b) / 2 for a, b in g.W)
        scale = Fr(1, 16)
        footprint = tuple(
            (q - scale * (r - l) / 2, q + scale * (r - l) / 2)
            for q, (l, r) in zip(core, g.W)
        )
        assert all(
            s == "clear"
            for key, s in rectangles(data, footprint).items()
            if key != "north-wall"
        )
        H = data["lamp"][2] - next(
            s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
        )
        # Bound the compressed nonnegative native and lamp densities on their actual support.
        max_d2 = g.gap**2 + sum(
            max(abs(b - l), abs(a - r)) ** 2 for (a, b), (l, r) in zip(footprint, g.P)
        )
        cap_p = 11 * (max_d2 / g.gap**2) ** 2 / scale**2
        lamp_d2 = H**2 + sum(
            max(abs(q - a), abs(q - b)) ** 2
            for q, (a, b) in zip(data["lamp"], footprint)
        )
        cap_l = (lamp_d2 / H**2) ** 2 / scale**2
        ceiling = 80 * int(1 / scale**2)
        bound = max(cap_p, cap_l, ceiling + 16 / scale**2)
        k = old.k * 16 / float(bound)
        return cls(
            old,
            core,
            center,
            scale,
            footprint,
            data["lamp"][:2],
            H,
            WallLamp(data),
            k,
            ceiling,
        )

    def copies(self, w):
        if not inside(w, self.footprint):
            return ()
        return tuple(
            tuple(
                c + sign * (v - o) / self.scale
                for c, v, o in zip(self.center, w, self.core)
            )
            for sign in (-1, 1)
        )

    def bulb_density(self, w):
        if not self.lit.visible(w):
            return 0.0
        return float(self.H) / (
            float(self.H**2 + sum((a - b) ** 2 for a, b in zip(w, self.lamp))) ** 1.5
        )

    def source(self, w, p, j):
        images = self.copies(w)
        if not images:
            return 0.0
        if p is None:
            flux = sum(
                self.bulb_density(v) * (1 - self.old.drive.wall_reflection(v, j))
                for v in images
            )
            return flux / (float(2 * self.scale**2) * self.bulb_density(w))
        h2 = self.old.g.gap**2
        local = h2 + sum((a - b) ** 2 for a, b in zip(w, p))
        total = sum(
            float(local / (h2 + sum((a - b) ** 2 for a, b in zip(v, p)))) ** 2
            * self.old.injection(v, p, j)
            for v in images
        )
        return total / float(2 * self.scale**2)

    def mixed(self, w, j):
        return sum(
            self.old.ceiling - self.old.same_window(v, j) for v in self.copies(w)
        ) / float(2 * self.scale**2)

    def local(self, w, j):
        b = self.mixed(w, j)
        # The half-size copy has four times its original area density.
        v = tuple(2 * x - o for x, o in zip(w, self.core))
        c = self.ceiling + b / 3 - 16 * self.mixed(v, j) / 3
        return b, c

    def scattering(self, w, incident, outgoing, j):
        old = self.old
        flags = tuple(old.is_port(w, d) for d in (incident, outgoing))
        if all(flags):
            _, c = self.local(w, j)
            return (
                self.strength**2
                * c
                / (old.reference(incident) * old.reference(outgoing))
            )
        if any(flags):
            a, b = (incident, outgoing) if flags[0] else (outgoing, incident)
            return self.strength * self.source(w, old.hit(w, b), j) / old.reference(a)
        return float(old.g.wall_rgb[j])

    def wall(self, w, direction, f, j):
        fw, fc = f(w), f(self.core)
        if self.old.is_port(w, direction):
            b, c = self.local(w, j)
            return self.strength * (fc * b + fw * c) / self.old.reference(direction)
        return fw * self.source(
            w, self.old.hit(w, direction), j
        ) + fc * self.old.drive.wall_reflection(w, j)

    def paper(self, p, f, j):
        return f(self.core) * self.old.drive.paper(p, j)


@dataclass(frozen=True)
class Plane:
    origin: tuple
    u: tuple
    v: tuple
    n: tuple

    @classmethod
    def pose(cls, origin, axis, tangent_half):
        x, y = axis
        if x * x + y * y != 1:
            raise ValueError("Nonunit horizontal axis")
        q = tangent_half
        sn, cs = 2 * q / (1 + q * q), (1 - q * q) / (1 + q * q)
        return cls(origin, (cs * x, cs * y, -sn), (-y, x, 0), (sn * x, sn * y, cs))

    def world(self, t):
        return tuple(
            a + t[0] * b + t[1] * c for a, b, c in zip(self.origin, self.u, self.v)
        )

    def f(self, w):
        return dot(self.n, sub(self.origin, (*w, 0)))

    def weight(self, t):
        return (self.origin[2] / self.world(t)[2]) ** 3

    def mass(self, pg, power):
        # Integrate (z0/z)^power over the exact in-plane polygon. power is 3 or 6 in height.
        b = self.u[2]
        if not b:
            return area2(pg) / 2
        z0 = self.origin[2]
        k = 3 * power
        total = 0
        for p, q in sides(pg):
            z = z0 + b * p[0]
            Z = z0 + b * q[0]
            if z == Z:
                val = z ** (1 - k) / (b * (1 - k))
            else:
                val = (Z ** (2 - k) - z ** (2 - k)) / ((Z - z) * b * (1 - k) * (2 - k))
            total += (q[1] - p[1]) * val
        return z0**k * total


@dataclass(frozen=True)
class Tilted:
    old: AffineWall
    plane: Plane
    cells: tuple
    sources: tuple
    alpha: float
    D: float
    cross_constant: float
    A: float
    U: np.ndarray
    cell_area: np.ndarray
    cell_flux: np.ndarray

    @classmethod
    def mount(cls, old, plane, material, sources):
        g = old.old.g
        if (
            min(plane.f(p) for p in product(*g.W)) <= 0
            or max(plane.f(p) - plane.n[2] * g.gap for p in product(*g.P)) >= 0
        ):
            raise ValueError(
                "The native faces must lie on opposite sides of this one-sided reflector"
            )
        polys = orient(tuple(pg for pg, _ in material))
        cells = tuple(zip(polys, (r for _, r in material)))
        for pg, r in cells:
            if not all(
                inside(plane.world(t), old.old.volume) and 0 < r <= 1 for t in pg
            ):
                raise ValueError(
                    "Reflector leaves the dark volume or its matte albedo exceeds one"
                )
        area_by_cell = np.array([float(r * plane.mass(pg, 2)) for pg, r in cells])
        S = tuple(tuple((x, y, 0) for x, y in rectangle(b)) for b in sources)
        flux_by_cell = np.array(
            [
                [float(r) * weighted_exchange(plane, src, pg) for src in S]
                for pg, r in cells
            ]
        )
        area = prod(b - a for a, b in g.W)
        center = plane.f(old.center)
        var = sum((a * (r - l)) ** 2 / 12 for a, (l, r) in zip(plane.n, g.W))
        D = old.ceiling * area * (center**2 + var)
        alpha = old.strength * float((g.gap / 2) ** 2 / plane.origin[2] ** 3)
        return cls(
            old,
            plane,
            cells,
            S,
            alpha,
            float(D),
            float(old.ceiling * area * center),
            float(area_by_cell.sum()),
            flux_by_cell.sum(axis=0),
            area_by_cell,
            flux_by_cell,
        )

    def settle(self, rate, base, gain):
        if not 0 <= gain <= 1:
            raise ValueError("Nonpassive gain")
        k = self.alpha
        return_rate = gain * k * k * self.A * self.D
        first = gain * k * (self.U @ rate + k * self.A * base)
        m = first / (1 - return_rate)
        return m, base + self.D * m, first * return_rate / (1 - return_rate)

    def point(self, t, rate, read, gain):
        for pg, r in self.cells:
            if all(
                cross(difference(b, a), difference(t, a)) >= 0 for a, b in sides(pg)
            ):
                break
        else:
            raise ValueError("Position outside the attached sheet")
        pose = self.plane
        weight = float(pose.weight(t))
        direct = sum(
            s * polygon_view(pose.world(t), tuple(-v for v in pose.n), source)
            for s, source in zip(rate, self.sources)
        )
        return float(r) * gain * (direct + self.alpha * weight * read)

    def project(self, cell, piece, camera):
        pg, r = self.cells[cell]
        if not all(
            all(cross(difference(b, a), difference(t, a)) >= 0 for a, b in sides(pg))
            for t in piece
        ):
            raise ValueError("Clip crosses a material cell")
        pose = self.plane
        scale = pose.f(camera) / pose.origin[2]
        if scale <= 0:
            raise ValueError("Camera behind the chosen face")
        area = float(scale * r * pose.mass(piece, 2))
        coeff = np.array(
            [
                float(scale * r) * weighted_exchange(pose, src, piece)
                for src in self.sources
            ]
        )
        return area, coeff

    def clip(self, prepared, rate, read, gain):
        a, c = prepared
        return gain * (c @ rate + self.alpha * a * read)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from scipy.integrate import dblquad

    from .conic_solid_angle import solid_angle
    from .native_wall_outline import compact_edges
    from .studio_lamp_certificate import scene

    data = scene()
    z = next(s["center"][2] for s in data["sheets"] if s["id"] == "north-wall")
    with mp.workdps(46):
        omega = solid_angle(compact_edges(), data["lamp"][:2], data["lamp"][2] - z)
    start = perf_counter_ns()
    old = AffineWall.freeze(data, omega)
    prep = (perf_counter_ns() - start) / 1e6
    tracemalloc.start()
    AffineWall.freeze(data, omega)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    g = old.old.g
    print(
        "frozen one-sided affine material/certification ms and bytes; k",
        prep,
        peak,
        old.strength,
    )
    sources = (g.W, ((Fr(13, 5), Fr(269, 100)), (Fr(19, 10), Fr(201, 100))))
    drives = np.array(
        [[old.old.wall_drive(box, j) for box in sources] for j in range(3)]
    )
    a, b, c, d = rectangle(((Fr(-3, 100), Fr(1, 40)), (Fr(-1, 50), Fr(1, 40))))
    cells = (((a, b, c), Fr(2, 3)), ((a, c, d), Fr(9, 10)))
    hidden = (Fr(-595, 1000), Fr(1864, 1000))
    camera = (Fr(261, 100), Fr(199, 100))

    def integral(pg, field):
        p, b, c = (np.array(t, float) for t in pg)
        u, v = b - p, c - p
        area = float(area2(pg))
        return dblquad(
            lambda y, x: area * (1 - x) * field(tuple(p + x * u + y * (1 - x) * v)),
            0,
            1,
            0,
            1,
            epsabs=1e-45,
            epsrel=2e-8,
        )[0]

    for axis, tilt, depth in (
        ((Fr(3, 5), Fr(4, 5)), Fr(1, 900), g.gap / 2),
        ((Fr(4, 5), Fr(-3, 5)), Fr(-1, 1150), 9 * g.gap / 16),
    ):
        p = Plane.pose((Fr(267, 100), Fr(2), depth), axis, tilt)
        start = perf_counter_ns()
        face = Tilted.mount(old, p, cells, sources)
        pg, _ = cells[0]
        mid = tuple(sum(t[j] for t in pg) / 3 for j in (0, 1))
        piece = tuple(tuple((q + v) / 2 for q, v in zip(t, mid)) for t in pg)
        clip = face.project(0, piece, camera)
        install = (perf_counter_ns() - start) / 1e6
        # Check the projective factor and every source/clip integral on the original physical face.
        physical = tuple(-n for n in p.n)
        for combined, src in zip(face.U, face.sources):

            def E(t, src=src, p=p, physical=physical):
                return float(p.weight(t)) * polygon_view(p.world(t), physical, src)

            direct = sum(float(rho) * integral(poly, E) for poly, rho in cells)
            assert np.isclose(combined, direct, rtol=4e-10, atol=1e-18)
        assert np.isclose(
            face.A,
            sum(
                float(rr) * integral(poly, lambda t, p=p: float(p.weight(t)) ** 2)
                for poly, rr in cells
            ),
            rtol=4e-15,
            atol=0,
        )
        fc = float(p.f(old.core))
        for j in range(3):
            # One source preimage is under the paper shadow, the other is lit.
            hit_w = tuple(
                o + old.scale * (x - y)
                for o, x, y in zip(old.core, (Fr(2), Fr(1, 4)), old.center)
            )
            assert old.lit.visible(hit_w)
            for w in (old.core, hit_w, hidden):
                mB, mC = old.local(w, j)
                assert mB >= 0 and mC >= 0
                ray = sub(p.world(mid), (*w, 0))
                other = sub((*hidden, g.gap), (*w, 0))
                coeff = old.scattering(w, ray, other, j)
                assert (
                    0
                    <= coeff
                    == old.scattering(w, other, ray, j)
                    <= float(g.wall_rgb[j])
                )
                K = float(ray[2] * p.f(w)) / (np.pi * float(dot(ray, ray)) ** 2)
                assert np.isclose(
                    K * coeff,
                    face.alpha
                    * float(p.weight(mid) * p.f(w))
                    * old.source(w, hidden, j),
                    rtol=4e-13,
                    atol=0,
                )
                # The recovered port-direction return includes true paper reflection and the local wall lobe.
                assert np.isclose(
                    old.wall(w, ray, p.f, j),
                    old.strength
                    * (fc * mB + float(p.f(w)) * mC)
                    / old.old.reference(ray),
                    rtol=1e-14,
                )
            # Check the paired affine first and compressed quadratic moment factors BEFORE integration.
            for w0 in (hidden, (Fr(-2), Fr(1, 4)), (Fr(3), Fr(3))):
                dual = tuple(
                    tuple(
                        o + s * old.scale * (x - y)
                        for o, x, y in zip(old.core, w0, old.center)
                    )
                    for s in (-1, 1)
                )
                local = tuple(
                    tuple((o + x) / 2 for o, x in zip(old.core, w)) for w in dual
                )
                assert sum(p.f(w) for w in dual) / 2 == p.f(old.core)
                assert (
                    sum(4 * p.f(v) ** 2 - p.f(w) ** 2 for v, w in zip(local, dual)) / 6
                    == p.f(old.core) ** 2
                )
            for name, rate, base in (
                ("bulb", np.zeros(2), fc * old.old.lamp[j]),
                ("uniform", np.array([1.0, 0]), fc * drives[j, 0]),
                (
                    "spatial",
                    np.array([0.35, 0.85]),
                    fc * (np.array([0.35, 0.85]) @ drives[j]),
                ),
                ("calibration", np.zeros(2), face.cross_constant),
            ):
                for gain in (0.33, 0.71):
                    m, read, extra = face.settle(rate, base, gain)
                    raw = np.linalg.solve(
                        [[1, -face.D], [-gain * face.A * face.alpha**2, 1]],
                        [base, gain * face.alpha * (face.U @ rate)],
                    )
                    assert np.allclose(raw, (read, m), rtol=3e-15, atol=0) and extra > 0
                    new = face.point(mid, rate, read, gain)
                    cp = face.clip(clip, rate, read, gain)
                    hp = m * old.paper(hidden, p.f, j)
                    if j == 0 and gain == 0.71:
                        if name == "bulb":
                            # Strict lower bound for the same matte point with an ordinary native wall.
                            # The extent and source visibility of this complete wall patch are certified.
                            Q = old.footprint
                            max_distance = old.H**2 + sum(
                                max(abs(x - a), abs(x - b)) ** 2
                                for x, (a, b) in zip(old.lamp, Q)
                            )
                            direct_min = float(old.H) / float(max_distance) ** 1.5
                            source = tuple((x, y, 0) for x, y in rectangle(Q))
                            lower = (
                                gain
                                * float(cells[0][1] * g.wall_rgb[j] * data["rgb"][j])
                                * direct_min
                                * polygon_view(p.world(mid), physical, source)
                            )
                            assert lower > new
                            print(
                                "original Lambertian point lower bound / coated point ratio",
                                lower,
                                lower / new,
                            )
                        # Integrate the settled field, including the physical pinhole image Jacobian.
                        fresh = integral(
                            piece,
                            lambda t, face=face, p=p, rate=rate, read=read, gain=gain: (
                                float(p.f(camera) * p.weight(t) / p.origin[2])
                                * face.point(t, rate, read, gain)
                            ),
                        )
                        assert np.isclose(cp, fresh, rtol=4e-10, atol=0)
                        print(
                            "tilt, drive, new point/clip, hidden paper increment, beyond first",
                            float(tilt),
                            name,
                            new,
                            cp,
                            hp,
                            extra,
                        )

        def update(face=face, clip=clip, p=p, fc=fc):
            rate = np.array([0.35, 0.85])
            m, read, _ = face.settle(rate, fc * (rate @ drives[0]), 0.71)
            return m * old.paper(hidden, p.f, 0), face.clip(clip, rate, read, 0.71)

        times = []
        for _ in range(251):
            start = perf_counter_ns()
            update()
            times.append((perf_counter_ns() - start) / 1000)
        tracemalloc.start()
        update()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(
            "pose/source/clip prepare ms; gain + two reads us/B",
            install,
            median(times),
            peak,
        )


if __name__ == "__main__":
    verify()
