"""Passive tilted transmitting disk connects the native cavity to postselected matte rectangles."""

import runpy
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import pi, prod
from pathlib import Path

from .native_wall_quadratic import Pair
from .prepared_bilinear_crossing import CornerField
from .studio_lamp_certificate import ranges, scene
from .tent_rectangle_endpoints import coupling
from .uniform_wall_exitance import mass


def certify_dark_sleeve(data, center, nx, nz, r):
    # The entire 0.20 m long, 0.10 m radius black sleeve fits in this box.
    # Rays from the actual lamp to every point cross the authored window-above.
    wall_z = next(s["center"][2] for s in data["sheets"] if s["id"] == "north-wall")
    blocker = next(s for s in data["sheets"] if s["id"] == "window-above")
    lim = ranges(blocker)
    for qx, qy, qz in product(
        (center[0] - r, center[0] + r + nx / 5),
        (center[1] - r, center[1] + r),
        (wall_z + center[2] - nx * r, wall_z + center[2] + nx * r + nz / 5),
    ):
        l = data["lamp"]
        f = (lim[0][0] - l[0]) / (qx - l[0])
        assert 0 < f < 1 and all(
            a < l[j] + f * (v - l[j]) < b
            for j, v, (a, b) in ((1, qy, lim[1]), (2, qz, lim[2]))
        )


@dataclass(frozen=True)
class Front:
    g: Pair
    center: tuple
    nx: object
    nz: object
    radius: object
    strength: float
    tent: tuple
    view: CornerField
    D: tuple
    terms: int

    @classmethod
    def freeze(cls, data):
        g = Pair.compile(data)
        center = (F(133, 50), F(2), g.gap / 2)
        nx, nz = F(228, 12997), F(12995, 12997)
        assert nx**2 + nz**2 == 1
        r = F(1, 10)
        # The entire disk is beyond a supporting plane of the old optical hull.
        # The sleeve extends farther outward, with zero reflecting albedo.
        old = [
            (x, y, z) for box, z in ((g.P, g.gap), (g.W, 0)) for x, y in product(*box)
        ]
        smin = min(nx * (center[0] - x) + nz * (center[2] - z) for x, y, z in old)
        zmin = g.gap / 2 - r * nx
        assert smin > 0 and zmin > 0
        assert all(
            sum((a - b) ** 2 for a, b in zip(p, center)) < (8 - r) ** 2 for p in old
        )
        certify_dark_sleeve(data, center, nx, nz, r)
        center2 = (F(-1, 5), F(11, 5))
        radii = (F(3, 10), F(1, 4))
        assert all(a <= v - k < v + k <= b for (a, b), v, k in zip(g.P, center2, radii))
        eps = F(1, 20)
        pieces = [(g.P, ((1, 0), (1, 0)), 1)]
        axes = []
        for c, k in zip(center2, radii):
            axes.append(
                (((c - k, c), (1 - c / k, 1 / k)), ((c, c + k), (1 + c / k, -1 / k)))
            )
        for xseg, yseg in product(*axes):
            pieces.append(((xseg[0], yseg[0]), (xseg[1], yseg[1]), eps))
        view = CornerField.compile(pieces, g.gap)
        old_mass = mass(
            tuple(tuple(map(float, l)) for l in g.P),
            tuple(tuple(map(float, l)) for l in g.W),
            float(g.gap),
        )
        weighted = coupling(center2, radii, g.W, g.gap)
        Ap, Aw = (prod(b - a for a, b in box) for box in (g.P, g.W))
        m1, m2 = prod(radii), 4 * prod(radii) / 9
        D = tuple(
            float(Aw / rw + (Ap + 2 * eps * m1 + eps**2 * m2) / rp)
            - 2 * (old_mass + float(eps) * weighted)
            for rp, rw in zip(g.paper_rgb, g.wall_rgb)
        )
        dmax = max((1 + eps) / min(g.paper_rgb), 1 / min(g.wall_rgb))
        area_bound = Ap * (1 + eps) / min(g.paper_rgb) + Aw / min(g.wall_rgb)
        # Integral of mu^-4 on the supported back cone is 8 in normalized cosine measure.
        lam = min(zmin * smin / (4 * 8**4 * 8 * dmax), 1 / (81 * area_bound)) / 2
        return cls(
            g,
            center,
            nx,
            nz,
            r,
            float(lam),
            (center2, radii, float(eps)),
            view,
            D,
            36,
        )

    def trial(self, p, paper=True):
        c, r, eps = self.tent
        return (
            1
            + eps
            * prod(
                max(0.0, 1 - abs(x - float(m)) / float(k)) for x, m, k in zip(p, c, r)
            )
            if paper
            else 1.0
        )

    def residual(self, p, paper, channel):
        if paper:
            return self.trial(p) / float(
                self.g.paper_rgb[channel]
            ) - self.g.wall_to_paper(*p)
        return 1 / float(self.g.wall_rgb[channel]) - self.view(*p)

    def kernel(self, local, p, paper):
        cx, cy, cz = map(float, self.center)
        nx, nz = float(self.nx), float(self.nz)
        tx, ty = local
        x, y, z = cx + nz * tx, cy + ty, cz - nx * tx
        pz = float(self.g.gap) if paper else 0.0
        dist2 = (x - p[0]) ** 2 + (y - p[1]) ** 2 + (z - pz) ** 2
        return abs(z - pz) * (nx * (cx - p[0]) + nz * (cz - pz)) / (pi * dist2**2)

    def front_lobe(self, local, p, paper, channel):
        return self.residual(p, paper, channel) / self.kernel(local, p, paper)

    def uniform(self, channel):
        return float(prod(b - a for a, b in self.g.W) / self.g.wall_rgb[channel])


@dataclass(frozen=True)
class Reflector:
    x: float
    y: float
    z: float
    sin: float
    cos: float
    box: tuple
    slope: float

    def moment(self, box, degree):
        (l, r), (b, t) = box
        ys = (t - b) * (1 + self.slope * (b + t) / 2)
        if self.sin == 0:
            return ys * (r - l) / self.z**degree
        n = degree - 1
        return (
            ys
            * ((self.z + self.sin * l) ** (-n) - (self.z + self.sin * r) ** (-n))
            / (self.sin * n)
        )

    def prepare(self, front):
        radius = float(front.radius)
        for u, v in product(*self.box):
            x, y, z = self.x + self.cos * u, self.y + v, self.z + self.sin * u
            assert x * x + y * y < radius**2 and 0 < z < 0.20
            # Every ray from the entire preceding disk is admitted.
            assert (radius + (x * x + y * y) ** 0.5) ** 2 < 8 * z * z
            assert self.cos * self.z - self.sin * self.x > abs(self.sin) * radius
            assert 0 < 1 + self.slope * v
        bar = pi * radius**2 * (self.cos * self.z - self.sin * self.x)
        return Attachment(front, self, bar, bar**2 / pi**2 * self.moment(self.box, 6))


@dataclass(frozen=True)
class Attachment:
    front: Front
    face: Reflector
    bar: float
    overlap: float

    def settle(self, drive, gain, channel):
        assert 0 <= gain and all(
            gain * (1 + self.face.slope * y) <= 1 for y in self.face.box[1]
        )
        lam = self.front.strength
        eta = gain * lam**2 * self.overlap
        den = 1 - eta * self.front.D[channel]
        assert den > 0
        return drive / den, eta * drive / den

    def new(self, p, read, gain):
        a = self.face
        return (
            gain
            * (1 + a.slope * p[1])
            * self.front.strength
            * self.bar
            * read
            / (pi * (a.z + a.sin * p[0]) ** 3)
        )

    def clip(self, box, read, gain):
        if not all(a <= l < r <= b for (a, b), (l, r) in zip(self.face.box, box)):
            raise ValueError("Clip extends beyond new reflector")
        return (
            self.front.strength * self.bar * gain * read * self.face.moment(box, 3) / pi
        )

    def disk_front(self, local, target, paper, read, gain, channel):
        a = self.face
        d = a.cos * a.z - a.sin * a.x + a.sin * local[0]
        return (
            self.front.strength**2
            * self.front.front_lobe(local, target, paper, channel)
            * read
            * gain
            * d
            * self.bar
            * self.face.moment(a.box, 6)
            / pi**2
        )

    def disk_back(self, mu, read):
        return self.front.strength * read / mu**4 if mu >= 1 / 3 else 0.0


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from scipy.integrate import dblquad

    data = scene()
    t0 = perf_counter_ns()
    f = Front.freeze(data)
    print(
        "freeze ms, strength, RGB return, weighted geometric endpoint count",
        (perf_counter_ns() - t0) / 1e6,
        f.strength,
        f.D,
        f.terms,
        flush=True,
    )
    tracemalloc.start()
    Front.freeze(data)
    _, freeze_peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    times = []
    for _ in range(31):
        t0 = perf_counter_ns()
        Front.freeze(data)
        times.append(perf_counter_ns() - t0)
    print(
        "native geometry and port preparation median us / traced bytes",
        median(times) / 1000,
        freeze_peak,
    )
    # Two independent receiver poses and textures, selected only after freezing.
    faces = (
        Reflector(
            0.012,
            -0.008,
            0.11,
            5 / 13,
            12 / 13,
            ((-0.026, 0.021), (-0.014, 0.024)),
            4.0,
        ),
        Reflector(
            -0.009,
            0.01,
            0.13,
            -7 / 25,
            24 / 25,
            ((-0.018, 0.029), (-0.021, 0.012)),
            -3.0,
        ),
    )
    # Original curved-aperture solid-angle construction and independent area oracle.
    lamp = runpy.run_path(
        str(Path(__file__).with_name("certified-channel-fixture.py"))
    )["native_lamp"]
    omega, oracle, curves, _ = lamp()
    assert abs(omega - oracle) < 3e-13 and curves == 3
    print("true lamp solid angle / separate area check", omega, oracle, flush=True)
    import mpmath as mp
    from flint import ctx

    from .native_wall_outline import compact_edges, solid_angle

    ctx.prec = 175
    with mp.workdps(45):
        start = perf_counter_ns()
        edges = compact_edges()
        print("native solid-angle contour ms", (perf_counter_ns() - start) / 1e6)
        start = perf_counter_ns()
        wall_z = next(s["center"][2] for s in data["sheets"] if s["id"] == "north-wall")
        angle = solid_angle(edges, data["lamp"][:2], data["lamp"][2] - wall_z)
        print(
            "algebraic contour angle / scalar endpoint ms",
            mp.nstr(angle, 18),
            (perf_counter_ns() - start) / 1e6,
        )
        assert abs(float(angle) - oracle) < 3e-13
        omega = float(angle)

    # Independently validate the physical matched drive and its native metric.
    for channel in range(3):
        val = 0
        for box, paper in ((f.g.P, True), (f.g.W, False)):
            c, r, _ = f.tent
            axes = [
                sorted(
                    {
                        float(a),
                        float(b),
                        *(float(z) for z in (m - k, m, m + k) if paper and a < z < b),
                    }
                )
                for (a, b), m, k in zip(box, c, r)
            ]
            from itertools import pairwise

            for xl, xr in pairwise(axes[0]):
                for yl, yr in pairwise(axes[1]):
                    val += dblquad(
                        lambda y, x, paper=paper, channel=channel: (
                            f.residual((x, y), paper, channel) * f.trial((x, y), paper)
                        ),
                        xl,
                        xr,
                        yl,
                        yr,
                        epsabs=2e-8,
                        epsrel=2e-8,
                    )[0]
        assert abs(val - f.D[channel]) < 3e-8
    print("independent original-area return integrals passed", flush=True)

    def check_face(s):
        start = perf_counter_ns()
        prepared = s.prepare(f)
        print("attach us", (perf_counter_ns() - start) / 1000)
        d0 = s.cos * s.z - s.sin * s.x
        B = ((-0.01, 0.01), (-0.009, 0.01))

        def check_gain(drive, gain):
            read, inc = prepared.settle(drive, gain, 0)
            # Independent fresh equations: integrate the actual back-side
            # secant lobe times the native plane kernel over the circular disk.
            from math import cos, sin

            def receive(u, v):
                z = s.z + s.sin * u

                def row(theta, r):
                    X, Y = r * cos(theta), r * sin(theta)
                    dist2 = (X - s.x - s.cos * u) ** 2 + (Y - s.y - v) ** 2 + z * z
                    mu = z / dist2**0.5
                    K = z * (d0 + s.sin * X) / (pi * dist2**2)
                    return K / mu**4 * r

                return dblquad(row, 0, float(f.radius), 0, 2 * pi, epsabs=1e-12)[0]

            uv = (0.007, 0.008)
            assert (
                abs(receive(*uv) - prepared.bar / (pi * (s.z + s.sin * uv[0]) ** 3))
                < 2e-13
            )
            # Re-assemble from actual native forward and reciprocal transfers.
            J = dblquad(
                lambda v, u: (
                    (1 + s.slope * v)
                    * (prepared.bar / (pi * (s.z + s.sin * u) ** 3)) ** 2
                ),
                *s.box[0],
                *s.box[1],
            )[0]
            fresh_eta = gain * f.strength**2 * J
            assert abs(inc / (fresh_eta * drive / (1 - fresh_eta * f.D[0])) - 1) < 2e-13
            clip = prepared.clip(B, read, gain)
            ref = dblquad(lambda v, u: prepared.new((u, v), read, gain), *B[0], *B[1])[
                0
            ]
            assert abs(clip / ref - 1) < 2e-13
            # The front-side BTDF reconstructed at two different disk points.
            for local in ((0.0, 0.0), (0.033, -0.014)):
                p = (-0.20, 2.2)

                def back(v, u, local=local):
                    z = s.z + s.sin * u
                    dx, dy = local[0] - s.x - s.cos * u, local[1] - s.y - v
                    dist2 = dx * dx + dy * dy + z * z
                    mu = z / dist2**0.5
                    K = z * (d0 + s.sin * local[0]) / (pi * dist2**2)
                    return K / mu**4 * prepared.new((u, v), read, gain)

                incident = dblquad(back, *s.box[0], *s.box[1])[0]
                physical = f.strength * f.front_lobe(local, p, True, 0) * incident
                assert (
                    abs(
                        physical / prepared.disk_front(local, p, True, read, gain, 0)
                        - 1
                    )
                    < 2e-13
                )
            print(
                "drive / gain / new / wall increment / tent peak / clip",
                drive,
                gain,
                prepared.new(uv, read, gain),
                inc,
                inc * f.trial((-0.2, 2.2)),
                clip,
            )

        for drive in (f.uniform(0), omega * float(data["rgb"][0]), f.D[0]):
            for gain in (0.35, 0.7):
                check_gain(drive, gain)

        # The second term is much smaller than one unit in binary64. Resolve
        # the repeated feedback explicitly using the same analytic expression.
        import mpmath as mp

        with mp.workdps(70):
            gain = mp.mpf(7) / 10
            _read, m = prepared.settle(mp.mpf(omega) * float(data["rgb"][0]), gain, 0)
            eta = gain * mp.mpf(f.strength**2) * prepared.overlap
            first = eta * mp.mpf(omega) * float(data["rgb"][0])
            repeated = first * eta * f.D[0] / (1 - eta * f.D[0])
            assert abs((m - first) / repeated - 1) < mp.mpf("1e-46")
            print(
                "true lamp repeated part above first absolute increment",
                mp.nstr(repeated, 12),
            )

        def queries():
            read, inc = prepared.settle(omega * float(data["rgb"][0]), 0.7, 0)
            return (
                prepared.new((0.007, 0.008), read, 0.7),
                inc * f.trial((-0.2, 2.2)),
                prepared.clip(B, read, 0.7),
            )

        times = []
        for _ in range(301):
            t0 = perf_counter_ns()
            queries()
            times.append(perf_counter_ns() - t0)
        tracemalloc.start()
        queries()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print("settle + three reads us/B", median(times) / 1000, peak, flush=True)

    for s in faces:
        check_face(s)


if __name__ == "__main__":
    verify()
