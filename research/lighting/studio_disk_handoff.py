"""The mixed-wall exact fields under the authored +24 degree studio aperture."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from time import perf_counter

import mpmath as mp

from .disk_mixed_wall import prepare, profile, resolved
from .disk_return_moments import lamp_angle, val
from .studio_lamp_certificate import ranges, read, rectangles, scene, window_edge
from .tilted_mirror_handoff import Mirror


def disk_segment(g, slope):
    """Solid angle at the lamp of a disk segment below the radial projected window edge."""
    ox, oy = (val(a) - val(b) for a, b in zip(g.center, g.light))
    b = mp.hypot(ox, oy)
    R, H = val(g.radius), val(g.height)
    s = val(slope)
    tx, ty = 1 / mp.hypot(1, s), s / mp.hypot(1, s)
    # The projected vertical west-window edge passes through the lamp projection.
    # Its radial Green flux vanishes identically, even for a noncentral cut.
    d = -ox * ty + oy * tx
    assert abs(d) < R
    half = mp.acos(d / R)
    theta = mp.atan2(-tx, ty) - mp.atan2(oy, ox)
    q = (b + R) ** 2
    k = H**2 + q
    n, m = 4 * b * R / q, 4 * b * R / k

    def arc(theta):
        t = theta / 2
        turns = mp.floor((t + mp.pi / 2) / mp.pi)
        a = t - mp.pi * turns
        phase = turns * mp.pi + mp.atan2((b - R) * mp.sin(a), (b + R) * mp.cos(a))
        return (
            t
            - phase
            - H
            / mp.sqrt(k)
            * (mp.ellipf(t, m) + (R**2 - b**2) / q * mp.ellippi(n, t, m))
        ).real

    return arc(theta + half) - arc(theta - half)


@dataclass(frozen=True)
class FrontVisibility:
    geometry: object
    window_slope: Fr
    overlays: tuple
    shadows: tuple

    @classmethod
    def prepare(cls, data, g, mirror):
        from .studio_lamp_certificate import outside

        blockers = rectangles(data, g.paper, "print-paper")
        assert {k for k, v in blockers.items() if v == "needs clipping"} == {
            "window-above",
            "print-clay",
            "print-ink",
        }
        assert set(blockers.values()) == {
            "clear",
            "receiving endpoint",
            "needs clipping",
        }
        edge = window_edge(data, g.paper, "print-paper")
        bounds = {s["id"]: ranges(s) for s in data["sheets"]}
        z = bounds["north-wall"][2][0]
        overlays = tuple(
            (bounds[k][2][0] - z, bounds[k][:2]) for k in ("print-clay", "print-ink")
        )
        shadows = tuple(
            tuple(
                tuple(
                    l + (g.height - g.gap) / (g.height - depth) * (v - l) for v in ends
                )
                for l, ends in zip(g.light, box)
            )
            for depth, box in overlays
        )
        # Every candidate mirror-to-emitting-surface chord stays in this near-wall prism.
        ex = tuple(
            g.center[0] - mirror.nx * mirror.distance + mirror.down * e
            for e in mirror.e_bounds
        )
        ey = tuple(g.center[1] + y for y in mirror.y_bounds)
        ez = tuple(
            z + mirror.down * mirror.distance + mirror.nx * e for e in mirror.e_bounds
        )
        from itertools import product

        vertices = [
            *product(ex, ey, ez),
            *product(*g.paper, (z + g.gap,)),
            *product(*((v - g.radius, v + g.radius) for v in g.center), (z,)),
        ]
        for k, box in bounds.items():
            if k not in ("north-wall", "print-paper", "print-clay", "print-ink"):
                assert outside(vertices, box)
        for solid in data["boxes"]:
            widths = [
                sum(abs(axis[i]) * h for axis, h in zip(solid["axes"], solid["half"]))
                + Fr(1, 1000)
                for i in range(3)
            ]
            assert outside(
                vertices, tuple((v - h, v + h) for v, h in zip(solid["center"], widths))
            )
        return cls(g, edge, overlays, shadows)

    @staticmethod
    def inside(point, box):
        return all(a <= v <= b for v, (a, b) in zip(point, box))

    def front(self, point, g):
        lx, ly = g.light
        if point[1] >= ly + self.window_slope * (point[0] - lx) or any(
            self.inside(point, s) for s in self.shadows
        ):
            return 0
        height = val(g.height - g.gap)
        return (
            val(g.paper_gain * g.intensity)
            * height
            / (height**2 + sum(val(a - b) ** 2 for a, b in zip(point, g.light)))
            ** mp.mpf("1.5")
        )

    def reflected(self, mirror, e, y, d, g, mirror_out, k, additional_disks=()):
        """Complete outgoing field on the one-sided rectangle. All chart coordinates can be exact."""
        assert (
            mirror.e_bounds[0] <= e <= mirror.e_bounds[1]
            and mirror.y_bounds[0] <= y <= mirror.y_bounds[1]
        )
        s, c = mirror.nx, mirror.down
        dot = s * d[0] - c * d[2]
        if dot <= 0:
            return 0
        vx, vy, vz = 2 * s * dot - d[0], -d[1], -2 * c * dot - d[2]
        if vz >= 0:
            return 0
        mx = g.center[0] - s * mirror.distance + c * e
        my = g.center[1] + y
        mz = c * mirror.distance + s * e

        def hit(z):
            t = (z - mz) / vz
            return mx + t * vx, my + t * vy

        p = hit(g.gap)
        # Only overlays strictly between the mirror and the candidate can intercept the ray.
        # In this fixture both overlay planes are above the paper and below the whole mirror.
        if any(z < mz and self.inside(hit(z), box) for z, box in self.overlays):
            return 0
        if self.inside(p, g.paper):
            return k * self.front(p, g)
        w = hit(0)
        for center, radius, out in (
            (g.center, g.radius, mirror_out),
            *additional_disks,
        ):
            if sum((a - b) ** 2 for a, b in zip(w, center)) <= radius**2:
                return out
        return 0


def verify():
    import math

    from scipy.integrate import dblquad

    from .disk_return_moments import moments

    data = scene()
    sheets = {s["id"]: s for s in data["sheets"]}
    boundary = ranges(sheets["window-above"])
    lx, ly, _ = data["lamp"]
    slope = (boundary[1][0] - ly) / (boundary[0][0] - lx)
    ox = Fr(-597, 1000)
    edge_y = ly + slope * (ox - lx)
    center = (ox, edge_y + Fr(3, 1000))
    geometry, blocked, checks = read(center, data, window_cut=True)
    assert (
        checks["window-above"] == "needs clipping"
        and blocked["window-above"] == "blocked"
    )
    mirror = Mirror(
        Fr(1, 10),
        Fr(4, 5),
        Fr(3, 5),
        (Fr(-7, 1000), Fr(1, 125)),
        (Fr(-11, 1000), Fr(1, 100)),
    )
    assert slope == window_edge(
        data, tuple((v - geometry.radius, v + geometry.radius) for v in center)
    )
    front = FrontVisibility.prepare(data, geometry, mirror)

    def clear(p):
        return p[1] < edge_y + slope * (p[0] - center[0])

    with mp.workdps(43):
        t0 = perf_counter()
        omega = disk_segment(geometry, slope)
        t1 = perf_counter()
        full = lamp_angle(center, geometry.radius, geometry.light, geometry.height)
        R = float(geometry.radius)
        angle = math.atan(float(slope)) - math.pi / 2
        distance = float(center[1] - edge_y) / math.hypot(1, float(slope))
        half = math.acos(distance / R)

        def raw(r, a):
            x = float(center[0] - lx) + r * math.cos(a)
            y = float(center[1] - ly) + r * math.sin(a)
            H = float(geometry.height)
            return r * H / (H * H + x * x + y * y) ** 1.5

        independent = dblquad(
            raw,
            angle - half,
            angle + half,
            lambda a: distance / math.cos(a - angle),
            R,
            epsabs=1e-18,
            epsrel=1e-12,
        )[0]
        assert abs(float(omega) - independent) < 1e-17
        print(
            "authored gap",
            geometry.gap,
            "centre y",
            float(center[1]),
            "visible / full angle",
            mp.nstr(omega / full, 16),
            "source initialization ms",
            1000 * (t1 - t0),
            flush=True,
        )
        native = prepare(geometry)
        pieces, norm, zg, rate, _, _, _ = native
        _, z2 = moments(geometry.paper, geometry.center, geometry.gap, geometry.radius)
        area = mp.pi * val(geometry.radius) ** 2
        mirror.certify(geometry)
        assert mirror.y_bounds[1] < Fr(1, 50)
        geometric = mirror.exchange()
        for channel in range(3):
            # A specified wavelength-dependent coating uses the same geometric proof.
            g = replace(
                geometry,
                paper_gain=sheets["print-paper"]["color"][channel],
                wall_gain=sheets["north-wall"]["color"][channel],
                intensity=data["rgb"][channel],
            )
            q = val(g.paper_gain * g.wall_gain)
            beta = q * rate * norm / (1 + q * rate * zg)
            ag = norm - beta * zg
            response = q * rate / (1 - q * rate * (zg - rate * area * ag))
            frozen = (pieces, norm, zg, rate, beta, ag, response)
            direct = response * val(g.intensity) * omega
            for k in (mp.mpf("0.7"), mp.mpf("0.35")):
                amp = direct / (
                    1 - response * k * val(g.wall_gain) * rate * ag * geometric
                )
                mirror_out = k * val(g.wall_gain) * rate * ag * amp
                # Fresh three-amplitude physical reference on a,z and the mirror aperture.
                gram = mp.matrix(
                    [
                        [norm - 2 * beta * zg + beta**2 * z2, zg - beta * z2],
                        [zg - beta * z2, z2],
                    ]
                )
                coupling = q * mp.matrix([[-(rate**2) * area, rate], [rate, 0]])
                F = mp.eye(3)
                F[:2, :2] = mp.eye(2) - coupling * gram
                F[0, 2] = -q * rate * geometric
                F[2, 0], F[2, 1] = (
                    -k * val(g.wall_gain) * rate * v for v in (gram[0, 0], gram[0, 1])
                )
                supply = mp.matrix([q * rate * val(g.intensity) * omega, 0, 0])
                fresh = mp.lu_solve(F, supply)
                assert max(
                    abs(a - b) for a, b in zip(fresh, (amp, amp * beta, mirror_out))
                ) < mp.mpf("1e-37")
                normal = (mirror.nx, Fr(0), -mirror.down)
                assert (
                    front.reflected(mirror, 0, 0, normal, g, mirror_out, k)
                    == mirror_out
                )
                assert (
                    front.reflected(
                        mirror, 0, 0, (-normal[0], 0, -normal[2]), g, mirror_out, k
                    )
                    == 0
                )
                # Choose a ray by its actual first hit on an exposed paper-front strip.
                target = (g.paper[0][0] + Fr(1, 100), g.paper[1][0] + Fr(1, 100))
                v = (
                    target[0] - center[0] + mirror.nx * mirror.distance,
                    target[1] - center[1],
                    g.gap - mirror.down * mirror.distance,
                )
                dot = mirror.nx * v[0] - mirror.down * v[2]
                direction = (
                    2 * mirror.nx * dot - v[0],
                    -v[1],
                    -2 * mirror.down * dot - v[2],
                )
                observed = front.reflected(mirror, 0, 0, direction, g, mirror_out, k)
                assert observed == k * front.front(target, g) and observed > 0
                wall = []
                for sign in (-1, 1):
                    p = (center[0], center[1] + sign * g.radius / 2)
                    extra = mirror_out * mirror.view_factor(0, sign * val(g.radius) / 2)
                    _, radiance = resolved(
                        frozen,
                        center,
                        p,
                        center,
                        g.intensity,
                        g,
                        omega,
                        clear(p),
                        amp,
                        extra,
                    )
                    wall.append(radiance)
                clip = (
                    mirror_out
                    * val(mirror.down)
                    * val(g.radius) ** 2
                    * (mp.pi / 6 + mp.sqrt(3) / 4)
                )
                print(
                    "channel / mirror",
                    channel,
                    k,
                    "hidden paper / old lit and dark wall / clip",
                    *[mp.nstr(a, 16) for a in (amp * profile(0, 0, g), *wall, clip)],
                    flush=True,
                )
    return geometry


if __name__ == "__main__":
    verify()
