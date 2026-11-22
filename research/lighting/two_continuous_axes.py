"""Two independent infinite-rank continuous angular scatterers on one paper material."""

from dataclasses import dataclass
from time import perf_counter
from types import SimpleNamespace

import mpmath as mp
import sympy as sp

from .axial_source_moments import AxialMoments
from .continuous_paper_return import Fields, Source
from .disk_return_moments import val
from .paired_native_windows import intersection
from .paired_wall_orbits import Orbit, area
from .studio_lamp_certificate import scene
from .surface_geometry import x, y


def polynomial(t):
    return 2 * t / 3 - t * t / 2 - t**3 / 6


def anti(t):
    return t * t / 3 - t**3 / 6 - t**4 / 24


def weight_integral(a, b):
    return b + b * b / 2 - a - a * a / 2


@dataclass(frozen=True)
class Response:
    first: Source
    second: AxialMoments
    ly: object
    eta: object
    hx: object
    hy: object
    cx: object
    cy: object

    @property
    def geometry(self):
        return self.first.geometry

    @classmethod
    def prepare(cls, old, kind, shadow=(), box=()):
        first = Source.prepare(old, kind, shadow, box)
        swapped = SimpleNamespace(
            U=old.U[::-1],
            light=old.light[::-1],
            radius=old.radius,
            H=old.H,
            power=old.power,
            rw=old.rw,
            line=old.line.xreplace({x: y, y: x}),
        )
        second = AxialMoments.compile(
            swapped,
            "ramp_swap" if kind == "ramp" else kind,
            shadow[::-1],
            box[::-1] or None,
        )

        def pair(moments):
            _, m1, m2, m3, _ = moments.total
            return 2 * m1 / 3 - m2 / 2 - m3 / 6

        hx, hy = pair(first.axial), pair(second)
        eta = val(sp.Rational(17, 90))
        lx, ly = first.lam, first.lam / 2
        cx = lx * (hx + eta * ly * hy) / (1 - lx * ly * eta**2)
        cy = ly * (hy + eta * cx)
        return cls(first, second, ly, eta, hx, hy, cx, cy)

    def direct(self, w):
        return self.first.direct(w)

    def weighted(self, w):
        from .paired_wall_orbits import inside

        if not inside(w, self.geometry.U):
            return 0
        t, s = tuple(val(v - a) / val(b - a) for v, (a, b) in zip(w, self.geometry.U))
        return (
            self.first.weighted(w)
            + self.ly * (1 + t) * self.second.field(s)
            + self.first.lam * (1 + s) * polynomial(t) * self.cy
            + self.ly * (1 + t) * polynomial(s) * self.cx
        )

    def cross_terms(self, region):
        U = self.geometry.U
        (a, b), (c, d) = tuple(
            tuple(val(v - l) / val(h - l) for v in axis)
            for axis, (l, h) in zip(region, U)
        )
        ar = val(area(U))
        return (
            self.ly * ar * weight_integral(a, b) * (anti(d) - anti(c)),
            self.first.lam * ar * weight_integral(c, d) * (anti(b) - anti(a)),
        )

    def integral(self, region, independent=False):
        U = self.geometry.U
        (a, b), (c, d) = tuple(
            tuple(val(v - l) / val(h - l) for v in axis)
            for axis, (l, h) in zip(region, U)
        )
        result = self.first.integral(region) + self.ly * val(area(U)) * weight_integral(
            a, b
        ) * (self.second.field_primitive(d) - self.second.field_primitive(c))
        if independent:
            return result
        xw, yw = self.cross_terms(region)
        return result + xw * self.cx + yw * self.cy


def verify():
    from fractions import Fraction as Fr

    old = Orbit(scene())
    assert (
        Fr(3, 2 * 2048)
        * Fr(3, 7)
        * 81
        * Fr(22, 7) ** 2
        / min(a * b for a, b in zip(old.cavity.paper_rgb, old.cavity.wall_rgb))
        + Fr(81, 800)
        < 1
    )
    U = old.U
    one = Response.prepare(old, "unit", box=U)
    frozen = 1 / (1 - old.kappa * one.integral(U))
    R = sp.Rational
    V = ((R(-603, 1000), R(-594, 1000)), (R(1959, 1000), R(1968, 1000)))
    D = ((R(-633, 1000), R(-622, 1000)), (R(1975, 1000), R(1984, 1000)))
    two = Response.prepare(old, "unit", box=V)
    bases = (one, two)
    boxes = (U, V)
    gram = mp.matrix([[s.integral(box) for s in bases] for box in boxes])
    assert mp.norm(gram - gram.T) < mp.mpf("1e-40")
    h = old.cavity.gap
    gamma = val(h) ** 2 / (
        2
        * mp.pi
        * val(
            h * h + sum(max((a - b) ** 2 for a in d for b in v) for d, v in zip(D, V))
        )
        ** 2
    )
    sd = tuple(
        tuple(l + old.H / (old.H - h) * (v - l) for v in row)
        for l, row in zip(old.light, D)
    )
    shift = (R(30, 1000), -R(16, 1000))
    clip = intersection(
        ((R(-631, 1000), R(-623, 1000)), (R(1976, 1000), R(1983, 1000))),
        tuple(tuple(v - a for v in row) for row, a in zip(V, shift)),
    )
    cosine = val(h) / mp.sqrt(val(h * h + sum(z * z for z in shift)))
    for kind in ("unit", "ramp", "lamp"):
        start = perf_counter()
        drive = Response.prepare(old, kind, sd)
        incoming = mp.matrix([drive.integral(box) for box in boxes])
        print(
            "source",
            kind,
            "two-axis primitive pieces",
            len(drive.first.axial.segments),
            len(drive.second.segments),
            "source and both ports ms",
            1000 * (perf_counter() - start),
            flush=True,
        )
        for k in (mp.mpf(".70"), mp.mpf(".35")):
            kd = k * old.rw * gamma**2 * val(area(D))
            coeffs = (old.kappa, kd)
            m0 = frozen * incoming[0]
            new = (incoming[1] + old.kappa * gram[1, 0] * m0) / (
                1 - kd * (gram[1, 1] + old.kappa * gram[1, 0] * frozen * gram[0, 1])
            )
            m = m0 + frozen * kd * gram[0, 1] * new
            fields = Fields(drive, bases, (m, new), coeffs, gamma, k, D, V)
            # Independent simultaneous balance keeps both axial cross moments and both
            # area moments. It never inserts the already reduced two-axis response.
            lx, ly = drive.first.lam, drive.ly
            A = mp.eye(4)
            A[0, 1], A[1, 0] = -lx * drive.eta, -ly * drive.eta
            for j, (s, co) in enumerate(zip(bases, coeffs)):
                A[0, j + 2], A[1, j + 2] = -lx * co * s.hx, -ly * co * s.hy
            for i, box in enumerate(boxes):
                c1, c2 = drive.cross_terms(box)
                A[2 + i, 0], A[2 + i, 1] = -c1, -c2
                for j, (s, co) in enumerate(zip(bases, coeffs)):
                    A[2 + i, 2 + j] -= co * s.integral(box, True)
            fresh = mp.lu_solve(
                A,
                mp.matrix(
                    [
                        lx * drive.hx,
                        ly * drive.hy,
                        *[drive.integral(box, True) for box in boxes],
                    ]
                ),
            )
            assert abs(fresh[2] - m) + abs(fresh[3] - new) < mp.mpf("1e-40")
            assert abs(
                fresh[0]
                - drive.cx
                - sum(d * c * v.cx for d, c, v in zip((m, new), coeffs, bases))
            ) < mp.mpf("1e-40")
            q = tuple((a + b) / 2 for a, b in clip)
            obs = (
                val(area(clip))
                * cosine
                * fields.new_face(q, tuple(a + b for a, b in zip(q, shift)))
            )
            w = (old.center[0], old.center[1] + R(1, 250))
            print(
                "gain",
                k,
                "W / P / clipped new field",
                *[
                    mp.nstr(v, 14)
                    for v in (fields.wall(w), fields.paper(old.center, w), obs)
                ],
                flush=True,
            )
        # Verify swapped axial moments against original-coordinate physical area moments.
        z = old.center[1] + R(1, 700)
        s = val(z - U[1][0]) / val(U[1][1] - U[1][0])
        for j, mj in enumerate(drive.second.at(s)):
            wt = ((y - U[1][0]) / (2 * old.radius)) ** j * (
                1 + (x - U[0][0]) / (2 * old.radius)
            )
            expected = old.spatial((U[0], (U[1][0], z)), wt, kind, sd) / val(area(U))
            assert abs(expected - mj) < mp.mpf("1e-35")


if __name__ == "__main__":
    with mp.workdps(55):
        verify()
