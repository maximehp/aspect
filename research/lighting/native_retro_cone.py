"""Local exact high-gain feedback from a free tilted matte plane through a native wall retroreflector."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product

import numpy as np

from .native_affine_handoff import Tilted, inside
from .planar_gap_exchange import cross, difference, sides
from .tilted_polygon_exchange import dot


@dataclass(frozen=True)
class RetroCone:
    gain: object
    slope: int
    albedos: tuple

    @classmethod
    def freeze(cls, gain):
        old = gain.old
        g = old.old.g
        U = old.old.volume
        slope = 16
        box = tuple((l - slope * U[2][1], r + slope * U[2][1]) for l, r in U[:2])
        assert all(
            inside(p, g.W) and inside(p, gain.dark) and not inside(p, old.footprint)
            for p in product(*box)
        )
        assert box[0][0] > old.footprint[0][1]
        # On this entire bundle only the previous nonnegative same-port law survives.
        minK = U[2][0] ** 4 / (4 * (g.gap / 2) ** 2 * 8**4)
        used = (old.strength / float(minK)) ** 2 * old.ceiling
        slack = Fr(1, 10**8)
        assert used < float(slack * min(g.wall_rgb))
        return cls(gain, slope, tuple(float(r * (1 - slack)) for r in g.wall_rgb))

    def accepts(self, w, direction):
        x, y, z = direction
        return (
            self.gain.old.old.is_port(w, direction)
            and x * x + y * y <= self.slope**2 * z * z
        )

    def mount(self, pose, materials, sources):
        if pose.n[2] ** 2 <= self.slope**2 * (pose.n[0] ** 2 + pose.n[1] ** 2):
            raise ValueError(
                "The new face horizon cuts the supported retroreflection cone"
            )
        face = Tilted.mount(self.gain.old, pose, materials, sources)
        fraction = float(pose.n[2] * self.slope**2 / (1 + self.slope**2))
        return RetroFace(
            self,
            face,
            tuple(r * fraction for r in self.albedos),
            np.array([float(r) for _, r in face.cells]),
        )

    def wall_change(self, w, direction, response, j, panels):
        result = self.gain.wall_return(w, direction, response, j)
        if self.accepts(w, direction):
            for panel, field in panels:
                t = panel.hit(w, direction)
                if t is not None:
                    return result + self.albedos[j] * field(t)
        return result


@dataclass(frozen=True)
class RetroFace:
    old: RetroCone
    face: Tilted
    fractions: tuple
    materials: np.ndarray

    def weights(self, gain, j):
        if not 0 <= gain <= 1:
            raise ValueError("Nonpassive gain")
        return gain / (1 - gain * self.materials * self.fractions[j])

    def coefficients(self, rate, base, gain, j):
        f = self.face
        weights = self.weights(gain, j)
        lam = f.alpha**2 * (weights @ f.cell_area)
        first = f.alpha * (weights @ (f.cell_flux @ rate)) + lam * base
        return first, lam

    def settle(self, rate, base, gain, j):
        first, lam = self.coefficients(rate, base, gain, j)
        loop = lam * self.face.D
        m = first / (1 - loop)
        return m, base + self.face.D * m, first * loop / (1 - loop)

    def cell(self, t):
        for i, (pg, _) in enumerate(self.face.cells):
            if all(
                cross(difference(b, a), difference(t, a)) >= 0 for a, b in sides(pg)
            ):
                return i
        return None

    def hit(self, w, direction):
        p = self.face.plane
        denom = dot(p.n, direction)
        if denom <= 0:
            return None
        dist = p.f(w) / denom
        rel = tuple(x + dist * d - c for x, d, c in zip((*w, 0), direction, p.origin))
        t = dot(rel, p.u), dot(rel, p.v)
        return t if self.cell(t) is not None else None

    def point(self, t, rate, read, gain, j):
        idx = self.cell(t)
        if idx is None:
            raise ValueError("No reflector at requested point")
        return self.face.point(t, rate, read, self.weights(gain, j)[idx])

    def clip(self, prepared, i, rate, read, gain, j):
        return self.face.clip(prepared, rate, read, self.weights(gain, j)[i])


def verify():
    import tracemalloc
    from math import pi
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from flint import ctx
    from scipy.integrate import dblquad

    from .conic_solid_angle import solid_angle
    from .native_affine_handoff import Plane
    from .native_escape_gain import EscapeGain
    from .native_wall_outline import compact_edges
    from .rectangle_lamp_program import rectangle
    from .studio_lamp_certificate import scene

    data = scene()
    z = next(r["center"][2] for r in data["sheets"] if r["id"] == "north-wall")
    with mp.workdps(45), ctx.workprec(190):
        edges = compact_edges()
        omega = solid_angle(edges, data["lamp"][:2], data["lamp"][2] - z)
        enhanced = EscapeGain.freeze(data, edges, omega)
    start = perf_counter_ns()
    old = RetroCone.freeze(enhanced)
    prep = (perf_counter_ns() - start) / 1000
    basewall = enhanced.old.old
    g = basewall.g
    origins = (g.W, ((Fr(13, 5), Fr(269, 100)), (Fr(19, 10), Fr(201, 100))))
    supply = np.array([[basewall.wall_drive(b, j) for b in origins] for j in range(3)])
    a, b, c, d = rectangle(((Fr(-3, 100), Fr(1, 40)), (Fr(-1, 50), Fr(1, 40))))
    materials = (((a, b, c), Fr(2, 3)), ((a, c, d), Fr(9, 10)))
    print(
        "certified retro cone compile us, red/green/blue wall fractions",
        prep,
        old.albedos,
    )
    for axis, q, depth in (
        ((Fr(3, 5), Fr(4, 5)), Fr(1, 900), g.gap / 2),
        ((Fr(4, 5), Fr(-3, 5)), Fr(-1, 1150), 9 * g.gap / 16),
    ):
        plane = Plane.pose((Fr(267, 100), Fr(2), depth), axis, q)
        start = perf_counter_ns()
        panel = old.mount(plane, materials, origins)
        pg, r = materials[1]
        t = tuple(sum(v[j] for v in pg) / 3 for j in (0, 1))
        clip = panel.face.project(
            1,
            tuple(tuple((y + m) / 2 for y, m in zip(x, t)) for x in pg),
            (Fr(261, 100), Fr(199, 100)),
        )
        install = (perf_counter_ns() - start) / 1e6
        point = plane.world(t)
        w = point[:2]
        ray = (0, 0, 1)
        cap = old.slope

        # Independent solid-angle integral includes the actual tilted receiver cosine.
        def angular(y, x, plane=plane):
            return float(plane.n[2] + plane.n[0] * x + plane.n[1] * y) / (
                pi * (1 + x * x + y * y) ** 2
            )

        measure = dblquad(
            angular,
            -cap,
            cap,
            lambda x, cap=cap: -((cap * cap - x * x) ** 0.5),
            lambda x, cap=cap: (cap * cap - x * x) ** 0.5,
        )[0]
        assert np.isclose(measure, panel.fractions[0] / old.albedos[0], rtol=2e-11)
        for j in range(3):
            for name, rate, drive in (
                ("bulb", np.zeros(2), enhanced.bulb(plane, j, data["rgb"][j])),
                (
                    "uniform",
                    np.array([1.0, 0]),
                    float(plane.f(enhanced.old.core)) * supply[j, 0],
                ),
                (
                    "spatial",
                    np.array([0.35, 0.85]),
                    float(plane.f(enhanced.old.core))
                    * (np.array([0.35, 0.85]) @ supply[j]),
                ),
                ("calibration", np.zeros(2), panel.face.cross_constant),
            ):
                for gain in (0.33, 0.71, 1.0):
                    m, read, _ = panel.settle(rate, drive, gain, j)
                    face = panel.face
                    # Original two material-cell balances + native feedback, before any local elimination.
                    k = face.alpha
                    rhs = gain * (face.cell_flux @ rate + k * face.cell_area * drive)
                    mat = np.diag(
                        1 - gain * panel.materials * panel.fractions[j]
                    ) - gain * k * k * face.D * face.cell_area[:, None] * np.ones(
                        (1, len(materials))
                    )
                    raw = np.linalg.solve(mat, rhs)
                    assert np.isclose(k * sum(raw), m, rtol=3e-15, atol=0)
                    val = panel.point(t, rate, read, gain, j)
                    cp = panel.clip(clip, 1, rate, read, gain, j)
                    fc = lambda v, m=m, plane=plane: m * plane.f(v)

                    def output(t, panel=panel, rate=rate, read=read, gain=gain, j=j):
                        return panel.point(t, rate, read, gain, j)

                    reflected = old.wall_change(w, ray, fc, j, ((panel, output),))
                    assert np.isclose(
                        reflected,
                        enhanced.wall_return(w, ray, fc, j) + old.albedos[j] * val,
                        rtol=3e-14,
                    )
                    if gain == 1 and j == 0:
                        _, prior_read, _ = face.settle(rate, drive, gain)
                        prior = face.point(t, rate, prior_read, gain)
                        print(
                            "drive, bare local-loop multiplier/point ratio, point, clip, cap-wall increment, hidden paper increment",
                            name,
                            panel.fractions[j] * float(r),
                            val / prior,
                            val,
                            cp,
                            reflected,
                            m * enhanced.old.paper((-0.595, 1.864), plane.f, j),
                        )

        def update(panel=panel, clip=clip, plane=plane):
            rate = np.array([0.35, 0.85])
            drive = float(plane.f(enhanced.old.core)) * (rate @ supply[0])
            m, read, _ = panel.settle(rate, drive, 0.71, 0)
            return panel.clip(clip, 1, rate, read, 0.71, 0), m * enhanced.old.paper(
                (-0.595, 1.864), plane.f, 0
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
        print(
            "pose and clip ms, gain/lighting and two reads us / peak bytes",
            install,
            median(times),
            peak,
        )


if __name__ == "__main__":
    verify()
