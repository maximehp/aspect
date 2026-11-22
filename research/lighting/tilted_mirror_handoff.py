"""A postselected finite, tilted plane mirror returning the mixed wall's unselected light."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from time import perf_counter

import mpmath as mp

from .disk_mixed_wall import native_crossing, prepare, profile
from .disk_return_moments import centre, footprint, lamp_angle, radius, val
from .native_lamp_edges import height, lamp
from .shuttered_artwork import P, h, rho_w


@dataclass(frozen=True)
class Mirror:
    distance: Fr
    nx: Fr
    down: Fr
    e_bounds: tuple
    y_bounds: tuple

    def certify(self, geometry=None):
        from .disk_mixed_wall import nominal

        geometry = nominal if geometry is None else geometry
        radius, centre, h, P = (
            geometry.radius,
            geometry.center,
            geometry.gap,
            geometry.paper,
        )
        height, lamp = geometry.height, geometry.light
        l, s, c = self.distance, self.nx, self.down
        assert s * s + c * c == 1 and l > s * radius
        # A specular B--mirror--B point is a convex average of two orthogonal
        # projections of disk points on the mirror. Their full ellipse fits.
        e0, e1 = self.e_bounds
        y0, y1 = self.y_bounds
        assert e0 <= -c * radius < c * radius <= e1 and y0 <= -radius < radius <= y1
        mx = (-s * l + c * e0, -s * l + c * e1)
        mz = (c * l + s * e0, c * l + s * e1)
        H = Fr(h)
        assert mz[0] > H
        # All B--mirror chords miss the opaque paper at height h.
        edge = Fr(P[0][0]) - centre[0]
        dx = (-radius - mx[1], radius - mx[0])
        assert mx[1] + (mz[1] - H) * dx[1] / mz[0] < edge
        # Reflection in viewing directions is 2nn^T-I. The reflected reverse
        # pencil from B also misses the front paper; no front--mirror--B path.
        a = 2 * s * s - 1
        b = 2 * s * c
        xmax = a * dx[1] + b * mz[1]
        down = b * dx[0] - a * mz[1]
        assert min(a, b, down) > 0 and mx[1] + (mz[1] - H) * xmax / down < edge
        # Every reflected reverse pencil from the paper front misses it again.
        slope = (mz[1] - H) / (edge - mx[1])
        assert (
            b - a * slope > 0
            and mx[1] + (mz[1] - H) * (a + b * slope) / (b - a * slope) < edge
        )
        # Direct lamp cones to both the wall disk and front paper lie to its right.
        assert -radius + mz[1] / height * (lamp[0] - centre[0] + radius) > mx[1]
        assert edge + (mz[1] - H) / (height - H) * (lamp[0] - Fr(P[0][0])) > mx[1]
        assert s * (lamp[0] - centre[0] + s * l) - c * (height - c * l) < 0

    def view_factor(self, wx, wy, disk_radius=radius):
        # Unit virtual disk, obtained by reflecting the actual circle in the mirror.
        l, s, c = map(val, (self.distance, self.nx, self.down))
        R = val(disk_radius)
        px, pz = 1 - 2 * s * s, 2 * s * c
        X, Y, Z = -2 * l * s - wx, -wy, 2 * l * c
        a = X * X + Y * Y + Z * Z + R * R
        b, t = 2 * R * (X * px + Z * pz), 2 * R * Y
        delta = mp.sqrt(a * a - b * b - t * t)
        return (R * R * px - (R * X * b + R * Y * px * t) / (a + delta)) / delta

    def exchange(self, disk_radius=radius):
        l, s, c = map(val, (self.distance, self.nx, self.down))
        R = val(disk_radius)
        root = mp.hypot(l, R * c)
        a = 4 * l * (l + root) + 2 * R**2
        b = 4 * R * s * (l + root)
        d = mp.sqrt(a * a - b * b)
        return (
            mp.pi
            * R**2
            * (2 * R**2 * (1 - 2 * s * s) / d + 4 * l * R * s * b / (d * (a + d)))
        )


@dataclass(frozen=True)
class AttachedMirror:
    old: tuple
    mirror: Mirror
    reflectance: object
    amplitude: object

    @classmethod
    def attach(cls, old, mirror, gain):
        mirror.certify()
        _, _, _, rate, _, ag, response = old
        extra = response * gain * val(rho_w) * rate * ag * mirror.exchange()
        return cls(old, mirror, gain, 30 * lamp_angle() * response / (1 - extra))

    def paper(self, point):
        return self.amplitude * profile(
            *(val(v) - val(o) for v, o in zip(point, centre))
        )

    def pedestal(self):
        return val(rho_w) * self.old[3] * self.amplitude * self.old[5]

    def wall(self, point, intercept):
        pieces, _, _, rate, beta, _, _ = self.old
        w = tuple(val(v) - val(o) for v, o in zip(point, centre))
        if sum(v * v for v in w) > val(radius) ** 2:
            return mp.mpf(0)
        p = tuple(val(v) - val(o) for v, o in zip(intercept, centre))
        lobe = 0
        if all(val(a) <= val(v) <= val(b) for v, (a, b) in zip(intercept, P)):
            K = val(h) ** 2 / (
                mp.pi * (val(h) ** 2 + sum((a - b) ** 2 for a, b in zip(p, w))) ** 2
            )
            lobe = rate * (profile(*p) - beta * footprint(intercept)) / K
        d = (
            30
            * val(height)
            / (
                val(height) ** 2
                + sum((val(a) - val(b)) ** 2 for a, b in zip(point, lamp))
            )
            ** mp.mpf("1.5")
        )
        extra = self.reflectance * self.pedestal() * self.mirror.view_factor(*w)
        return (
            val(rho_w)
            * lobe
            * (d + self.amplitude * native_crossing(*w, pieces) + extra)
            + (1 - lobe) * self.pedestal()
        )

    def normal_clip(self):
        return (
            self.reflectance
            * self.pedestal()
            * val(self.mirror.down)
            * val(radius) ** 2
            * (mp.pi / 6 + mp.sqrt(3) / 4)
        )


def verify():
    from math import cos, pi, sin

    from scipy.integrate import dblquad

    with mp.workdps(42):
        frozen = prepare()
        mirror = Mirror(
            Fr(1, 10),
            Fr(4, 5),
            Fr(3, 5),
            (Fr(-7, 1000), Fr(1, 125)),
            (Fr(-11, 1000), Fr(1, 100)),
        )
        mirror.certify()
        R = float(radius)

        def integrated(r, theta):
            return r * float(
                mirror.view_factor(mp.mpf(r * cos(theta)), mp.mpf(r * sin(theta)))
            )

        geometric = dblquad(integrated, 0, 2 * pi, 0, R, epsabs=1e-15)[0]
        measured = mirror.exchange()
        assert abs(float(measured) - geometric) < 1e-17
        # Independent *area* law on the virtual disk, away from its axis.
        s, c, l = map(float, (mirror.nx, mirror.down, mirror.distance))
        for wx, wy in ((0, 0), (R / 3, -R / 2)):

            def raw(r, theta, wx=wx, wy=wy):
                dx = -2 * l * s + r * (1 - 2 * s * s) * cos(theta) - wx
                dy = r * sin(theta) - wy
                dz = 2 * l * c + 2 * s * c * r * cos(theta)
                source = -(2 * s * c * dx + (1 - 2 * c * c) * dz)
                return r * dz * source / (pi * (dx * dx + dy * dy + dz * dz) ** 2)

            physical = dblquad(raw, 0, 2 * pi, 0, R, epsabs=1e-15)[0]
            assert abs(physical - float(mirror.view_factor(wx, wy))) < 1e-15
        print(
            "mirror-dressed full disk exchange",
            mp.nstr(measured, 19),
            "area check",
            geometric,
        )
        for g in (mp.mpf("0.7"), mp.mpf("0.35")):
            t = perf_counter()
            attached = AttachedMirror.attach(frozen, mirror, g)
            micro = (perf_counter() - t) * 1e6
            old_P = frozen[-1] * 30 * lamp_angle() * profile(0, 0)
            A, Y = mp.lu_solve(
                mp.matrix(
                    [
                        [1, -frozen[-1] * measured],
                        [-g * val(rho_w) * frozen[3] * frozen[5], 1],
                    ]
                ),
                mp.matrix([frozen[-1] * 30 * lamp_angle(), 0]),
            )
            assert abs(A - attached.amplitude) + abs(
                Y - g * attached.pedestal()
            ) < mp.mpf("1e-38")
            print(
                "gain",
                g,
                "old paper change",
                mp.nstr(attached.paper(centre) - old_P, 16),
                "old wall",
                mp.nstr(attached.wall(centre, centre), 18),
                "mirror radiance / clipped integral",
                mp.nstr(Y, 15),
                mp.nstr(attached.normal_clip(), 15),
                "attachment arithmetic and certificate us",
                micro,
                flush=True,
            )


if __name__ == "__main__":
    verify()
