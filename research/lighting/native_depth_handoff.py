"""A one-sided reciprocal wall response to an independently moved opaque Lambertian face."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import pi, prod

import numpy as np

from .bulk_rectangle_moments import gram
from .direct_native_reflector import DirectFace
from .native_wall_quadratic import Pair
from .spatial_native_bulk import square_mass
from .studio_lamp_certificate import ranges
from .tilted_polygon_exchange import dot
from .uniform_wall_exitance import WallLight


@dataclass(frozen=True)
class DepthChart:
    depth: Fr
    origin: tuple
    radius: Fr
    coat: float
    D: tuple
    normal: tuple = (0, 0, -1)

    def world(self, t):
        return (self.origin[0] + t[0], self.origin[1] + t[1], self.depth)


@dataclass(frozen=True)
class FrozenWall:
    g: Pair
    drive: WallLight
    shape: tuple
    volume: tuple
    k: float
    ceiling: int
    response: tuple
    lamp: np.ndarray

    @classmethod
    def compile(cls, data, omega):
        g = Pair.compile(data)
        beta, tilt = Fr(1, 20), Fr(-1, 20)
        drive = WallLight.compile(g, beta, tilt)
        h = g.gap
        volume = (
            (Fr(259, 100), Fr(281, 100)),
            (Fr(182, 100), Fr(218, 100)),
            (3 * h / 8, 5 * h / 8),
        )
        # Every space point is strictly east of the old straight-chord hull at its height.
        for z in volume[2]:
            assert (1 - z / h) * g.W[0][1] + z / h * g.P[0][1] < volume[0][0]
        sheets = {s["id"]: s for s in data["sheets"]}
        lim = ranges(sheets["window-above"])
        z0 = sheets["north-wall"]["center"][2]
        lamp = data["lamp"]
        for x, y, z in product(*volume):
            frac = (lim[0][0] - lamp[0]) / (x - lamp[0])
            assert 0 < frac < 1 and all(
                a < l + frac * (p - l) < b
                for l, p, (a, b) in ((lamp[1], y, lim[1]), (lamp[2], z + z0, lim[2]))
            )
            assert all(
                (x - a) ** 2 + (y - b) ** 2 + z**2 < 64 for a, b in product(*g.W)
            )
        # On these physical rays the horizontal reference-plane density is at least this bound.
        Kmin = volume[2][0] ** 4 / (4 * (h / 2) ** 2 * 8**4)
        ceiling = 16
        strength = Kmin * min(g.wall_rgb) / ceiling
        area = prod(b - a for a, b in g.W)
        return cls(
            g,
            drive,
            (1 + beta, 0, 0, tilt),
            volume,
            float(strength),
            ceiling,
            tuple(float(ceiling * area) for _ in g.wall_rgb),
            np.array([float(v) * float(omega) for v in data["rgb"]]),
        )

    def is_port(self, w, direction):
        if direction[2] <= 0:
            return False
        start, end = 0, None
        for p, k, (l, r) in zip((*w, 0), direction, self.volume):
            if not k:
                if p < l or p > r:
                    return False
                continue
            lo, hi = sorted(((l - p) / k, (r - p) / k))
            start = max(start, lo)
            end = hi if end is None else min(end, hi)
        return start <= end

    def reference(self, direction):
        return float(direction[2]) ** 4 / (
            pi * float(self.g.gap / 2) ** 2 * float(dot(direction, direction)) ** 2
        )

    def hit(self, w, direction):
        z = self.g.gap / direction[2]
        p = tuple(a + z * b for a, b in zip(w, direction))
        return p if all(l <= v <= r for v, (l, r) in zip(p, self.g.P)) else None

    def injection(self, w, p, j):
        return (
            self.drive.into_paper(w, p) if p is not None else 1.0
        ) - self.drive.wall_reflection(w, j)

    def same_window(self, w, j):
        pbox = tuple(
            (max(l, v - self.g.gap), min(r, v + self.g.gap))
            for (l, r), v in zip(self.g.P, w)
        )
        S = self.drive.wall_reflection(w, j)
        V = self.drive.transfer(*map(float, w))
        correction = 0.0
        if all(l < r for l, r in pbox):
            hh = square_mass(self.g.P, pbox, self.shape)
            hs = gram(self.g.W, self.g.P, self.g.W, pbox, self.g.gap)[0] @ np.array(
                self.shape, float
            )
            correction = (float(hh) - hs) / (4 * float(self.g.gap) ** 2)
        return self.ceiling - float(self.g.paper_rgb[j]) * ((1 - S) * V + correction)

    def scattering(self, w, incident, outgoing, j):
        """BRDF times pi, with both directions pointing away from the wall."""
        if incident[2] <= 0 or outgoing[2] <= 0:
            raise ValueError("Ray outside the native wall hemisphere")
        ports = [self.is_port(w, d) for d in (incident, outgoing)]
        if all(ports):
            return (
                self.k**2
                * self.same_window(w, j)
                / (self.reference(incident) * self.reference(outgoing))
            )
        if any(ports):
            port, other = (incident, outgoing) if ports[0] else (outgoing, incident)
            return (
                self.k * self.injection(w, self.hit(w, other), j) / self.reference(port)
            )
        return float(self.g.wall_rgb[j])

    def wall(self, w, direction, m):
        if direction[2] <= 0:
            raise ValueError("Ray outside the native wall hemisphere")
        if self.is_port(w, direction):
            return m * self.k * self.ceiling / self.reference(direction)
        p = self.hit(w, direction)
        return m * (self.drive.into_paper(w, p) if p is not None else 1.0)

    def paper(self, p, m, j):
        return m * self.drive.paper(p, j)

    def paper_clip(self, box, m, j):
        if not all(l <= a < b <= r for (a, b), (l, r) in zip(box, self.g.P)):
            raise ValueError("Clip outside the native paper")
        return float(prod(b - a for a, b in box)) * self.paper(
            tuple(float((a + b) / 2) for a, b in box), m, j
        )

    def wall_drive(self, box, j):
        if not all(l <= a < b <= r for (a, b), (l, r) in zip(box, self.g.W)):
            raise ValueError("Wall source outside the authored face")
        return float(self.g.paper_rgb[j]) * (
            gram(self.g.W, self.g.P, box, self.g.P, self.g.gap)[0]
            @ np.array(self.shape, float)
        )

    def attach(self, origin, depth, cells, sources):
        if not self.volume[2][0] <= depth <= self.volume[2][1] or not all(
            all(l <= q + o <= r for q, o, (l, r) in zip(t, origin, self.volume[:2]))
            for pg, _ in cells
            for t in pg
        ):
            raise ValueError(
                "Reflector outside the calibrated passive wall's visible volume"
            )
        # DirectFace's circular containment check is redundant inside this certified volume.
        radius = max(1 + sum(abs(v) for v in t) for pg, _ in cells for t in pg)
        chart = DepthChart(
            depth,
            origin,
            radius,
            self.k * float((self.g.gap / (2 * depth)) ** 2),
            self.response,
        )
        return DirectFace.attach(chart, cells, sources)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from scipy.integrate import dblquad

    from .conic_solid_angle import solid_angle
    from .native_wall_outline import compact_edges
    from .rectangle_lamp_program import rectangle
    from .studio_lamp_certificate import scene
    from .tilted_polygon_exchange import sub

    data = scene()
    wall = next(s for s in data["sheets"] if s["id"] == "north-wall")
    with mp.workdps(48):
        omega = solid_angle(
            compact_edges(), data["lamp"][:2], data["lamp"][2] - wall["center"][2]
        )
    start = perf_counter_ns()
    old = FrozenWall.compile(data, omega)
    compile_ms = (perf_counter_ns() - start) / 1e6
    tracemalloc.start()
    FrozenWall.compile(data, omega)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "frozen geometry/response ms, bytes, k and true RGB bulb",
        compile_ms,
        peak,
        old.k,
        old.lamp,
    )
    g = old.g
    rect = rectangle(((Fr(-1, 40), Fr(3, 100)), (Fr(-1, 50), Fr(1, 40))))
    a, b, c, d = rect
    mats = (((a, b, c), Fr(2, 3)), ((a, c, d), Fr(9, 10)))
    origins = (g.W, ((Fr(13, 5), Fr(267, 100)), (Fr(19, 10), Fr(201, 100))))
    t0 = perf_counter_ns()
    drives = np.array([[old.wall_drive(box, j) for box in origins] for j in range(3)])
    print(
        "prepare two independent wall-source moments, ms",
        (perf_counter_ns() - t0) / 1e6,
    )
    hidden = (Fr(-595, 1000), Fr(1864, 1000))
    clip_old = ((Fr(-60, 100), Fr(-58, 100)), (Fr(184, 100), Fr(187, 100)))
    w = tuple(map(float, hidden))
    # Independently integrate the return at a wall point where the entire four-centimetre
    # correction square crosses the real paper boundary. The compact part has no K.
    clipped = tuple(
        (max(float(l), v - float(g.gap)), min(float(r), v + float(g.gap)))
        for (l, r), v in zip(g.P, w)
    )
    oracle = dblquad(
        lambda y, x: (
            old.drive.shape((x, y)) * (old.drive.shape((x, y)) - g.wall_to_paper(x, y))
        ),
        *clipped[0],
        *clipped[1],
        epsabs=1e-14,
    )[0] / (4 * float(g.gap) ** 2)
    V = old.drive.transfer(*w)
    for j, rp in enumerate(g.paper_rgb):
        B = float(rp) * ((1 - old.drive.wall_reflection(w, j)) * V + oracle)
        assert np.isclose(
            old.same_window(hidden, j) + B, old.ceiling, rtol=2e-13, atol=0
        )
    for k, (position, depth) in enumerate(
        (
            ((Fr(267, 100), Fr(2)), 3 * g.gap / 8),
            ((Fr(267, 100), Fr(2)), 5 * g.gap / 8),
            ((Fr(11, 4), Fr(208, 100)), 7 * g.gap / 16),
        )
    ):
        start = perf_counter_ns()
        face = old.attach(position, depth, mats, origins)
        pg, _ = face.cells[0]
        mid = tuple(sum(v[i] for v in pg) / 3 for i in (0, 1))
        polygon = tuple(tuple((v + m) / 2 for v, m in zip(t, mid)) for t in pg)
        clip = face.prepare_clip(0, polygon)
        installation = (perf_counter_ns() - start) / 1e6
        p0 = face.old.world(mid)
        portdir = sub(p0, (*hidden, 0))
        pdir = (0, 0, g.gap)
        for j in range(3):
            K = float(depth) ** 2 / (pi * float(dot(portdir, portdir)) ** 2)
            assert np.isclose(
                K * old.scattering(hidden, portdir, pdir, j),
                face.old.coat * old.injection(hidden, hidden, j),
                rtol=3e-15,
                atol=0,
            )
            for incoming in (portdir, pdir, (0, 4, 1)):
                assert (
                    0
                    <= old.scattering(hidden, incoming, portdir, j)
                    == old.scattering(hidden, portdir, incoming, j)
                    <= float(g.wall_rgb[j])
                )
            for name, rate, base in (
                ("bulb", np.zeros(2), old.lamp[j]),
                ("uniform", np.array([1.0, 0]), drives[j, 0]),
                ("spatial", np.array([0.35, 0.85]), np.array([0.35, 0.85]) @ drives[j]),
                ("calibration", np.zeros(2), old.response[j]),
            ):
                for gain in (0.33, 0.71):
                    m, read, extra = face.settle(rate, base, gain, j)
                    raw = np.linalg.solve(
                        [
                            [1, -old.response[j]],
                            [-gain * face.area * face.old.coat**2, 1],
                        ],
                        [base, gain * face.old.coat * (face.flux @ rate)],
                    )
                    assert np.allclose(raw, (read, m), rtol=4e-15, atol=0) and extra > 0
                    new = face.point(mid, rate, read, gain)
                    cp = face.clip(clip, rate, read, gain)
                    hp = old.paper(hidden, m, j)
                    assert hp > 0 and old.wall(hidden, portdir, m) > 0
                    if j == 0 and gain == 0.71:
                        print(
                            "pose/drive, J, J clip, hidden P, beyond first",
                            k,
                            name,
                            new,
                            cp,
                            hp,
                            extra,
                        )
                    if name == "calibration":
                        assert np.isclose(
                            old.paper(hidden, 1 + m, j),
                            float(g.paper_rgb[j]) * old.drive.shape(hidden) * (1 + m),
                        )
            if j == 0:
                # Pointwise original reciprocal law in the free gap, including same-window scattering.
                V = old.drive.transfer(*w)
                S = old.drive.wall_reflection(w, j)
                # A general positive face returns m to both terms, regardless of its texture.
                assert np.isclose(
                    old.wall(hidden, portdir, 1),
                    old.k
                    * (
                        float(g.paper_rgb[j]) * ((1 - S) * V + oracle)
                        + old.same_window(hidden, j)
                    )
                    / old.reference(portdir),
                    rtol=2e-13,
                    atol=0,
                )

        def update(face=face, clip=clip):
            rate = np.array([0.35, 0.85])
            m, read, _ = face.settle(rate, rate @ drives[0], 0.71, 0)
            return old.paper_clip(clip_old, m, 0), face.clip(clip, rate, read, 0.71)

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
            "pose compile/clip ms, light or gain with two clip reads us/peak",
            installation,
            median(times),
            peak,
        )


if __name__ == "__main__":
    verify()
