"""A bounded continuous paper scattering law with an exact infinite-rank response."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from time import perf_counter

import mpmath as mp
import sympy as sp

from .axial_source_moments import AxialMoments
from .disk_return_moments import val
from .paired_native_windows import intersection
from .paired_wall_orbits import Orbit, area, inside
from .studio_lamp_certificate import scene
from .surface_geometry import x, y


@dataclass(frozen=True)
class Source:
    geometry: object
    kind: str
    shadow: tuple
    box: tuple
    axial: object
    lam: object

    @classmethod
    def prepare(cls, old, kind, shadow=(), box=()):
        return cls(
            old,
            kind,
            shadow,
            box,
            AxialMoments.compile(old, kind, shadow, box or None),
            mp.mpf(3) / (2048 * 7),
        )

    def weighted(self, w):
        old = self.geometry
        if not inside(w, old.U):
            return 0
        t, s = ((val(v - a) / val(b - a)) for v, (a, b) in zip(w, old.U))
        return self.lam * (1 + s) * self.axial.field(t)

    def direct(self, w):
        return (
            int(inside(w, self.box))
            if self.box
            else self.geometry.local_drive(w, self.kind, self.shadow)
        )

    def integral(self, region):
        old = self.geometry
        base = intersection(self.box, region) if self.box else region
        direct = old.spatial(
            base, sp.S.One, "unit" if self.box else self.kind, self.shadow
        )
        (a, b), (c, d) = tuple(
            tuple(val(v - l) / val(h - l) for v in axis)
            for axis, (l, h) in zip(region, old.U)
        )
        return direct + self.lam * val(area(old.U)) * (
            d + d * d / 2 - c - c * c / 2
        ) * (self.axial.field_primitive(b) - self.axial.field_primitive(a))


@dataclass(frozen=True)
class Fields:
    source: Source
    indicators: tuple
    moments: tuple
    coeffs: tuple
    gamma_d: object
    k: object
    D: tuple
    V: tuple

    def returned(self, w):
        return self.source.weighted(w) + sum(
            c * m * p.weighted(w)
            for c, m, p in zip(self.coeffs, self.moments, self.indicators)
        )

    def wall(self, w):
        # The tested fully continuous material is absorbing outside its active ray domain.
        direct = self.source.direct(w)
        return (
            direct
            + self.returned(w)
            + sum(
                c * m * p.direct(w)
                for c, m, p in zip(self.coeffs, self.moments, self.indicators)
            )
        )

    def paper(self, p, w):
        old = self.source.geometry
        if not inside(p, old.U) or not inside(w, old.U):
            return 0
        density = old.kernel(p, w)
        return self.returned(w) / (
            old.rw * val(area(old.U)) * density
        ) + old.rp * old.gamma**2 * self.moments[0] / (2 * density)

    def new_face(self, p, w):
        return (
            self.k
            * self.gamma_d**2
            * self.moments[1]
            / self.source.geometry.kernel(p, w)
            if inside(p, self.D) and inside(w, self.V)
            else 0
        )


def verify():
    old = Orbit(scene())
    # The pure continuous lobe has pointwise native fraction <= lambda * (3/7) * 81*pi^2/q;
    # the independent diffuse term adds at most (9/20)^2/2.
    assert (
        Fr(1, 2048)
        * Fr(3, 7)
        * 81
        * Fr(22, 7) ** 2
        / min(a * b for a, b in zip(old.cavity.paper_rgb, old.cavity.wall_rgb))
        + Fr(81, 800)
        < 1
    )
    U = old.U
    native = Source.prepare(old, "unit", box=U)
    frozen = 1 / (1 - old.kappa * native.integral(U))
    R = sp.Rational
    D = ((R(-633, 1000), R(-622, 1000)), (R(1975, 1000), R(1984, 1000)))
    V = ((R(-603, 1000), R(-594, 1000)), (R(1959, 1000), R(1968, 1000)))
    assert not intersection(D, old.cavity.P) and intersection(V, U) == V
    indic = Source.prepare(old, "unit", box=V)
    indicators = (native, indic)
    gram = mp.matrix([[ind.integral(box) for ind in indicators] for box in (U, V)])
    assert mp.norm(gram - gram.T) < mp.mpf("1e-36")
    h = old.cavity.gap
    far = sum(max((u - v) ** 2 for u in a for v in b) for a, b in zip(V, D))
    gamma = val(h) ** 2 / (2 * mp.pi * val(h * h + far) ** 2)
    sd = tuple(
        tuple(l + old.H / (old.H - h) * (d - l) for d in ends)
        for ends, l in zip(D, old.light)
    )
    shift = (R(30, 1000), -R(16, 1000))
    clip = intersection(
        ((R(-631, 1000), R(-623, 1000)), (R(1976, 1000), R(1983, 1000))),
        tuple(tuple(v - s for v in axis) for axis, s in zip(V, shift)),
    )
    camera = val(h) / mp.sqrt(val(h * h + sum(v * v for v in shift)))
    probe = (old.center[0], old.center[1] + R(1, 250))
    for kind in ("unit", "ramp", "lamp"):
        bare = Source.prepare(old, kind)
        old_m = frozen * bare.integral(U)
        start = perf_counter()
        drive = Source.prepare(old, kind, sd)
        supply = mp.matrix([drive.integral(box) for box in (U, V)])
        print(
            kind,
            "mounted source/endpoints ms",
            1000 * (perf_counter() - start),
            "axial pieces",
            len(drive.axial.segments),
            flush=True,
        )
        # Independent 2D polygon-endpoint calculation of every cumulative lamp moment at an interior cut.
        xx = old.center[0] + R(1, 700)
        xxn = val(xx - U[0][0]) / val(2 * old.radius)
        cut = ((U[0][0], xx), U[1])
        for j, moment in enumerate(drive.axial.at(xxn)):
            weight = ((x - U[0][0]) / (2 * old.radius)) ** j * (
                1 + (y - U[1][0]) / (2 * old.radius)
            )
            check = old.spatial(cut, weight, kind, sd) / val(area(U))
            assert abs(moment - check) < mp.mpf("1e-32"), (moment, check)
        for k in (mp.mpf(".70"), mp.mpf(".35")):
            kd = k * old.rw * gamma**2 * val(area(D))
            m0 = frozen * supply[0]
            new = (supply[1] + old.kappa * gram[1, 0] * m0) / (
                1 - kd * (gram[1, 1] + old.kappa * gram[1, 0] * frozen * gram[0, 1])
            )
            m = m0 + kd * frozen * gram[0, 1] * new
            fresh = mp.lu_solve(mp.eye(2) - gram * mp.diag((old.kappa, kd)), supply)
            assert mp.norm(fresh - mp.matrix([m, new])) < mp.mpf("1e-36")
            fields = Fields(
                drive, indicators, (m, new), (old.kappa, kd), gamma, k, D, V
            )
            d = tuple((a + b) / 2 for a, b in clip)
            w = tuple(a + b for a, b in zip(d, shift))
            read = val(area(clip)) * camera * fields.new_face(d, w)
            assert abs(
                fields.wall(probe)
                - drive.direct(probe)
                - kd * new * inside(probe, V)
                - old.rw
                * val(area(U))
                * old.kernel(old.center, probe)
                * fields.paper(old.center, probe)
            ) < mp.mpf("1e-36")
            print(
                kind,
                k,
                "old moment change / hidden W / P / clip",
                *[
                    mp.nstr(v, 14)
                    for v in (
                        m - old_m,
                        fields.wall(probe),
                        fields.paper(old.center, probe),
                        read,
                    )
                ],
                flush=True,
            )
    # Independently test the underlying physical Green lobe on a genuinely varying source.
    # Pick a manufactured polynomial source *for this check only*, in addition to the three physical loads.
    rate = mp.mpf(1) / 2048
    root = mp.sqrt(rate)
    t = mp.mpf(".37")

    def G(x, z):
        return (
            mp.sinh(root * min(x, z))
            * mp.sinh(root * (1 - max(x, z)))
            / (root * mp.sinh(root))
        )

    def u(t):
        return t * (1 - t) / 2 + (t - t**4) / 12  # -u'' = 1+t^2

    direct = mp.quad(lambda z: G(t, z) * (1 + z * z + rate * u(z)), [0, t, 1])
    assert abs(direct - u(t)) < mp.mpf("1e-38")


if __name__ == "__main__":
    with mp.workdps(55):
        verify()
