"""Restore a certified fraction of real bulb-to-port scattering on every lit wall chord."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import pi

import numpy as np

from .disk_return_moments import val
from .native_affine_handoff import AffineWall, inside
from .polygon_radial_moments import conic_gap_moments
from .studio_lamp_certificate import rectangles


def distance(bounds, point):
    l, r = bounds
    return max(0, l - point, point - r), max(abs(l - point), abs(r - point))


@dataclass(frozen=True)
class EscapeGain:
    old: AffineWall
    center: tuple
    radius: Fr
    dark: tuple
    Jmax: Fr
    shape_moments: tuple
    coverage: tuple

    @classmethod
    def freeze(cls, data, edges, omega):
        old = AffineWall.freeze(data, omega)
        g = old.old.g
        U = old.old.volume
        center = tuple((l + r) / 2 for l, r in U[:2])
        rad = Fr(11, 50)
        dark = ((Fr(2), Fr(17, 5)), (Fr(5, 4), Fr(11, 4)))
        assert rectangles(data, dark)["window-above"] == "blocked"
        Jmax = old.H**2 + sum(distance(a, v)[1] ** 2 for a, v in zip(g.W, old.lamp))

        # Certify the new lobe on every lit wall point and every possible port ray.
        # The complement of the known dark rectangle contains the entire true conic aperture.
        def prove(box, depth):
            if all(l <= a < b <= r for (a, b), (l, r) in zip(box, dark)):
                return (0, depth)
            D = [
                rad**2 + sum(distance(row, c)[k] ** 2 for row, c in zip(box, center))
                for k in range(2)
            ]
            J = [
                old.H**2
                + sum(distance(row, c)[k] ** 2 for row, c in zip(box, old.lamp))
                for k in range(2)
            ]
            nearest = sum(
                max(0, a - t, l - b) ** 2 for (a, b), (l, t) in zip(box, U[:2])
            )
            farthest = sum(
                max(abs(a - t), abs(l - b)) ** 2 for (a, b), (l, t) in zip(box, U[:2])
            )
            zl, zh = U[2]
            low = (zl**2 * (1 + nearest / zh**2) / D[1]) ** 4 * (J[0] / Jmax) ** 3 / 4
            high = ((zl**2 + farthest) / D[0]) ** 4 * (J[1] / Jmax) ** 3 / 4
            if low >= Fr(1, 125) ** 2 and high <= Fr(19, 20) ** 2:
                return (1, depth)
            if depth >= 24:
                raise ArithmeticError(
                    ("Uncertified angular fraction", box, float(low), float(high))
                )
            k = max(range(2), key=lambda i: box[i][1] - box[i][0])
            # Align the coarse exclusion with the authored shadow certificate first.
            a, b = box[k]
            pivot = next((v for v in dark[k] if a < v < b), (a + b) / 2)
            children = [
                prove(
                    tuple(span if i == k else v for i, v in enumerate(box)), depth + 1
                )
                for span in ((a, pivot), (pivot, b))
            ]
            return sum(t[0] for t in children), max(t[1] for t in children)

        count = prove(g.W, 0)
        Kmin = U[2][0] ** 4 / (4 * (g.gap / 2) ** 2 * 8**4)
        lampcap = (
            old.H**2
            + sum(distance(row, l)[1] ** 2 for row, l in zip(old.footprint, old.lamp))
        ) ** 2 / (old.H**4 * old.scale**2)
        assert old.strength * float(lampcap / Kmin) < float(min(g.wall_rgb) / 20)
        moments = conic_gap_moments(edges, center, rad)
        factor = val(U[2][0] ** 4 * old.H / (2 * (g.gap / 2) ** 2)) / (val(Jmax) ** 1.5)
        from mpmath import pi as mp_pi

        return cls(
            old,
            center,
            rad,
            dark,
            Jmax,
            tuple(float(q * factor / mp_pi) for q in moments),
            count,
        )

    def lobe(self, w, j):
        if inside(w, self.dark):
            return 0.0
        g = self.old.old.g
        D = self.radius**2 + sum((a - b) ** 2 for a, b in zip(w, self.center))
        J = self.old.H**2 + sum((a - b) ** 2 for a, b in zip(w, self.old.lamp))
        return (
            float(
                g.wall_rgb[j]
                * self.old.old.volume[2][0] ** 4
                / (2 * (g.gap / 2) ** 2 * D**2)
            )
            * float(J / self.Jmax) ** 1.5
            / pi
        )

    def scattering(self, w, incident, outgoing, j):
        old = self.old.old
        base = self.old.scattering(w, incident, outgoing, j)
        a, b = (old.is_port(w, v) for v in (incident, outgoing))
        if a == b:
            return base
        port, other = (incident, outgoing) if a else (outgoing, incident)
        if old.hit(w, other) is not None:
            return base
        return base + self.lobe(w, j) / old.reference(port)

    def bulb(self, plane, j, intensity):
        m, x, y = self.shape_moments
        extra = float(intensity * self.old.old.g.wall_rgb[j]) * (
            float(plane.f(self.center)) * m
            - float(plane.n[0]) * x
            - float(plane.n[1]) * y
        )
        return (
            float(plane.f(self.old.core)) * self.old.old.lamp[j]
            + extra / self.old.strength
        )

    def wall_return(self, w, direction, f, j):
        v = self.old.wall(w, direction, f, j)
        old = self.old.old
        if not old.is_port(w, direction) and old.hit(w, direction) is None:
            v += float(f(w)) * self.lobe(w, j) / self.old.strength
        return v

    def preattachment_wall_edit(self, w, direction, j, intensity):
        old = self.old.old
        if not old.is_port(w, direction):
            return 0.0
        return (
            self.lobe(w, j)
            * float(intensity)
            * self.old.bulb_density(w)
            / old.reference(direction)
        )


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from flint import ctx
    from scipy.integrate import quad_vec

    from .conic_solid_angle import solid_angle
    from .native_affine_handoff import Plane, Tilted
    from .native_wall_outline import compact_edges
    from .rectangle_lamp_program import rectangle
    from .studio_lamp_certificate import scene
    from .tilted_polygon_exchange import sub

    data = scene()
    H = data["lamp"][2] - next(
        s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
    )
    with mp.workdps(48), ctx.workprec(180):
        edges = compact_edges()
        om = solid_angle(edges, data["lamp"][:2], H)
        start = perf_counter_ns()
        A = EscapeGain.freeze(data, edges, om)
        elapsed = (perf_counter_ns() - start) / 1e6
        tracemalloc.start()
        EscapeGain.freeze(data, edges, om)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
    old = A.old
    g = old.old.g
    print(
        "frozen gain + native geometry ms/B, certified boxes / max depth, moments",
        elapsed,
        peak,
        A.coverage,
        A.shape_moments,
    )
    a, b, c, d = rectangle(((Fr(-3, 100), Fr(1, 40)), (Fr(-1, 50), Fr(1, 40))))
    materials = (((a, b, c), Fr(2, 3)), ((a, c, d), Fr(9, 10)))
    hidden = (Fr(-595, 1000), Fr(1864, 1000))
    for ind, (axis, q, z) in enumerate(
        (
            ((Fr(3, 5), Fr(4, 5)), Fr(1, 900), g.gap / 2),
            ((Fr(4, 5), Fr(-3, 5)), Fr(-1, 1150), 9 * g.gap / 16),
        )
    ):
        pose = Plane.pose((Fr(267, 100), Fr(2), z), axis, q)
        face = Tilted.mount(old, pose, materials, ())
        pg, _ = materials[0]
        t = tuple(sum(p[j] for p in pg) / 3 for j in (0, 1))
        frag = tuple(tuple((u + v) / 2 for u, v in zip(p, t)) for p in pg)
        clip = face.project(0, frag, (Fr(261, 100), Fr(199, 100)))
        # Independent physical-area oracle over oriented fans of the original bulb aperture.
        # Both true Lambertian direct light and the added direction-dependent scattering use these rays.
        world = np.array(pose.world(t), float)
        lam = np.array(old.lamp, float)
        center = np.array(A.center, float)
        basept = np.array([-1.5, 1.0])
        normal = np.array(pose.n, float)
        s = float(g.gap / 2)
        refh = float(A.radius)

        def flux(w, world=world, lam=lam, normal=normal, s=s, center=center, refh=refh):
            xy = w[:2]
            ds = np.sum((world[:2] - xy) ** 2) + world[2] ** 2
            dl = float(H) ** 2 + np.sum((lam - xy) ** 2)
            fw = normal @ np.array([world[0] - xy[0], world[1] - xy[1], world[2]])
            K = world[2] * fw / (pi * ds**2)
            K0 = world[2] ** 4 / (pi * s * s * ds**2)
            h = (
                float(g.wall_rgb[0])
                * float(A.old.old.volume[2][0]) ** 4
                / (2 * pi * s * s * (np.sum((xy - center) ** 2) + refh * refh) ** 2)
                * (dl / float(A.Jmax)) ** 1.5
            )
            bare = float(data["rgb"][0]) * float(H) * K * float(g.wall_rgb[0]) / dl**1.5
            return np.array([bare, bare * h / (float(g.wall_rgb[0]) * K0)])

        physically = np.zeros(2)
        for num, den in edges:
            N = np.array(num, complex)
            D = np.array(den, float)
            dn = np.polynomial.polynomial.polyder(N)
            dd = np.polynomial.polynomial.polyder(D)

            def edge(u, N=N, D=D, dn=dn, dd=dd, basept=basept, flux=flux):
                ev = np.polynomial.polynomial.polyval
                Q = ev(u, D)
                z = ev(u, N) / Q
                dz = (ev(u, dn) - z * ev(u, dd)) / Q
                ray = np.array([z.real, z.imag]) - basept
                jac = ray[0] * dz.imag - ray[1] * dz.real
                return quad_vec(
                    lambda radial: radial * jac * flux(basept + radial * ray),
                    0,
                    1,
                    epsabs=5e-18,
                    epsrel=3e-9,
                )[0]

            physically += quad_vec(edge, 0, 1, epsabs=5e-17, epsrel=3e-9)[0]
        for j, I in enumerate(data["rgb"]):
            fresh = A.bulb(pose, j, I)
            prior = float(pose.f(old.core)) * old.old.lamp[j]
            for gain in (0.33, 0.71):
                rate = np.zeros(0)
                m, b0, extra = face.settle(rate, fresh, gain)
                original, _, _ = face.settle(rate, prior, gain)
                raw = np.linalg.solve(
                    [[1, -face.D], [-gain * face.alpha**2 * face.A, 1]], [fresh, 0]
                )
                assert np.allclose(raw, (b0, m), rtol=3e-15, atol=0) and extra > 0
                if j == 0 and gain == 0.71:
                    add = float(pose.weight(t)) * face.alpha * (fresh - prior)
                    assert np.isclose(add, physically[1], rtol=2e-8, atol=0)
                    print(
                        "pose, actual single-flight Lambertian/added/fraction; settled new point/clip/hidden/boost",
                        ind,
                        *physically,
                        physically[1] / physically[0],
                        face.point(t, rate, b0, gain),
                        face.clip(clip, rate, b0, gain),
                        m * old.paper(hidden, pose.f, j),
                        m / original,
                    )
                w = (Fr(1), Fr(1, 4))
                ray = sub(pose.world(t), (*w, 0))
                lamp = (*sub(old.lamp, w), old.H)
                coeff = A.scattering(w, ray, lamp, j)
                assert coeff == A.scattering(w, lamp, ray, j) and 0.008 * float(
                    g.wall_rgb[j]
                ) <= coeff <= float(g.wall_rgb[j])
                assert A.wall_return(w, lamp, pose.f, j) > old.wall(w, lamp, pose.f, j)
                assert A.preattachment_wall_edit(w, ray, j, I) > 0

        def update(face=face, pose=pose, clip=clip):
            base = A.bulb(pose, 0, data["rgb"][0])
            m, read, _ = face.settle(np.zeros(0), base, 0.71)
            return face.clip(clip, np.zeros(0), read, 0.71), m * old.paper(
                hidden, pose.f, 0
            )

        times = []
        for _ in range(251):
            start = perf_counter_ns()
            update()
            times.append((perf_counter_ns() - start) / 1000)
        tracemalloc.start()
        update()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print("new intensity/gain/hidden+clip us/B", median(times), peak)


if __name__ == "__main__":
    verify()
