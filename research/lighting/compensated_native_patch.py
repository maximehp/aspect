"""A fully Lambertian paper region plus a reciprocal companion gives a rank-one wall return."""

import runpy
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from time import perf_counter

import mpmath as mp

from .disk_return_moments import val
from .native_wall_quadratic import Pair
from .paired_wall_orbits import area, inside
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import scene

native = runpy.run_path(
    Path(__file__).resolve().parents[2] / "scripts/check-finite-cavity.py"
)
c = F(3, 2)


def kernel(p, w, h):
    return val(h * h) / (
        mp.pi * val(h * h + sum((a - b) ** 2 for a, b in zip(p, w))) ** 2
    )


def radial(power, box, o, gap):
    """Area of (h^2+r^2)^-power, including rectangles away from the pole."""
    h = val(gap)
    pg = rectangle(box)
    total = 0
    for p, q in zip(pg, pg[1:] + pg[:1]):
        dx, dy = (b - a for a, b in zip(p, q))
        length = abs(dx) + abs(dy)
        ex, ey = dx / length, dy / length
        d = val(ey * (p[0] - o[0]) - ex * (p[1] - o[1]))
        if not d:
            continue
        t = val(ex * (p[0] - o[0]) + ey * (p[1] - o[1]))
        v = h * h + d * d

        def endpoint(t, v=v):
            J = mp.atan(t / mp.sqrt(v)) / mp.sqrt(v)
            primitive = J / h ** (2 * (power - 1))
            for k in range(2, power):
                J = (t / (v + t * t) ** (k - 1) + (2 * k - 3) * J) / (2 * (k - 1) * v)
                primitive += J / h ** (2 * (power - k))
            return primitive

        total += d * (endpoint(t + val(length)) - endpoint(t)) / (2 * (power - 1))
    return total


def crossing(p, q, W, h):
    if p == q:
        return val(h) ** 4 * radial(4, W, p, h) / mp.pi**2
    z = lambda point: mp.mpc(*map(val, point))
    return native["wall_eliminated"](z(p), z(q), [z(v) for v in rectangle(W)], val(h))


def direct(w, spatial):
    X, Y = map(val, w)
    return 1 + X / 8 + Y / 16 + X * Y / 64 if spatial else mp.mpf(1)


def one_leg(p, W, h, spatial):
    """Exact four-corner act on this source, including its mixed spatial term."""
    H = val(h)
    px, py = map(val, p)
    f = direct(p, spatial)
    bx, by, bxy = (
        (1 / mp.mpf(8) + py / 64, 1 / mp.mpf(16) + px / 64, 1 / mp.mpf(64))
        if spatial
        else (0, 0, 0)
    )
    result = 0
    for i, j in product((0, 1), repeat=2):
        u, v = val(W[0][i] - p[0]), val(W[1][j] - p[1])
        ru, rv = mp.hypot(H, u), mp.hypot(H, v)
        av, au = mp.atan(v / ru) / ru, mp.atan(u / rv) / rv
        result += (-1) ** (i + j) * (
            f * (u * av + v * au)
            - H * H * (bx * av + by * au + bxy * mp.log(H * H + u * u + v * v) / 2)
        )
    return result / (2 * mp.pi)


@dataclass(frozen=True)
class Sheet:
    domain: tuple
    pole: tuple
    h: object
    patch: tuple
    pair: tuple
    effective: object

    @classmethod
    def compile(cls, domain, pole, h):
        a, b = pole
        d = h / 24
        pair = ((a - d, a + d), (b - d, b + d))
        patch = ((a - d, a), (b - d, b + d))
        assert all(inside(v, domain) for v in rectangle(pair))
        effective = val(c * area(patch)) + val(h) ** 8 / 16 * (
            radial(4, domain, pole, h) - radial(4, pair, pole, h)
        )
        return cls(domain, pole, h, patch, pair, effective)

    def mate(self, p):
        return 2 * self.pole[0] - p[0], p[1]

    def density(self, p, v, w):
        if inside(p, self.patch):
            return mp.mpf(1)
        g = kernel(self.pole, w, self.h) * kernel(self.pole, v, self.h)
        den = kernel(p, w, self.h) * kernel(p, v, self.h)
        if inside(p, self.pair):
            a = self.mate(p)
            return (val(c) * g - kernel(a, w, self.h) * kernel(a, v, self.h)) / den
        r = 1 / (
            16 * (1 + sum((z - u) ** 2 for z, u in zip(p, self.pole)) / self.h**2) ** 4
        )
        return val(r) * g / den

    def radiance(self, p, w, gain, mass, incident):
        if inside(p, self.patch):
            return gain * incident(p)
        g = kernel(self.pole, w, self.h)
        k = kernel(p, w, self.h)
        if inside(p, self.pair):
            a = self.mate(p)
            return gain * (val(c) * g * mass - kernel(a, w, self.h) * incident(a)) / k
        r = 1 / (
            16 * (1 + sum((z - u) ** 2 for z, u in zip(p, self.pole)) / self.h**2) ** 4
        )
        return gain * val(r) * g * mass / k

    def clip(self, box, gain, mass):
        assert all(inside(v, self.domain) for v in rectangle(box))
        assert any(a[1] <= b[0] or b[1] <= a[0] for a, b in zip(box, self.pair))
        # Normal camera inside the gap: w=p, K_p(p)=1/(pi*h^2). The same exterior
        # paper field integrates as h^12/(16*(h^2+|p-o|^2)^6).
        return gain * mass * val(self.h) ** 12 * radial(6, box, self.pole, self.h) / 16


@dataclass(frozen=True)
class Fields:
    W: tuple
    sheets: tuple
    gains: tuple
    alpha: tuple
    masses: tuple
    spatial: bool

    def wall(self, w):
        return direct(w, self.spatial) + sum(
            a * m * kernel(sheet.pole, w, sheet.h)
            for a, m, sheet in zip(self.alpha, self.masses, self.sheets)
        )

    def incident(self, p):
        h = self.sheets[0].h
        return one_leg(p, self.W, h, self.spatial) + sum(
            a * m * crossing(p, s.pole, self.W, h)
            for a, m, s in zip(self.alpha, self.masses, self.sheets)
        )

    def surface(self, index, p, w):
        return self.sheets[index].radiance(
            p, w, self.gains[index], self.masses[index], self.incident
        )


def verify():
    from scipy.integrate import dblquad

    old = Pair.compile(scene())
    h = old.gap
    W = old.W
    rw, rp = val(old.wall_rgb[0]), val(old.paper_rgb[0])
    o = (F(-597, 1000), F(2))
    p = Sheet.compile(old.P, o, h)
    area_d = ((F(-650, 1000), F(-622, 1000)), (F(1973, 1000), F(2001, 1000)))
    od = (F(-636, 1000), F(1988, 1000))
    d = Sheet.compile(area_d, od, h)
    assert not any(inside(v, old.P) for v in rectangle(area_d))
    # The largest log ratio in A or B is 2*(sqrt(2)/24)<1/8 and exp(1/8)<8/7.
    assert (c - F(64, 49)) * F(49, 64) > 0 and (c - F(49, 64)) * F(64, 49) < 1
    assert all(direct(w, True) > 0 for w in rectangle(W))

    def check_native(pole, other):
        # Only the independent reference samples the physical area.
        import math

        hs = float(h) ** 2

        def integrand(y, x):
            return hs**2 / (
                math.pi**2
                * (hs + (x - float(pole[0])) ** 2 + (y - float(pole[1])) ** 2) ** 2
                * (hs + (x - float(other[0])) ** 2 + (y - float(other[1])) ** 2) ** 2
            )

        # Split the reference at its two concentrated peaks, including far borders.
        cuts = [
            sorted({float(a), float(b), float(pole[i]), float(other[i])})
            for i, (a, b) in enumerate(W)
        ]
        from itertools import pairwise

        return sum(
            dblquad(integrand, l, r, bot, top, epsabs=2e-9)[0]
            for l, r in pairwise(cuts[0])
            for bot, top in pairwise(cuts[1])
        )

    start = perf_counter()
    g00 = crossing(o, o, W, h)
    old_ms = (perf_counter() - start) * 1000
    start = perf_counter()
    g01, g11 = crossing(o, od, W, h), crossing(od, od, W, h)
    join_ms = (perf_counter() - start) * 1000
    assert abs(check_native(o, od) - g01) < 2e-8
    print(
        "native patch area / effective area / old Gram / attachment geometry ms",
        *[
            mp.nstr(v, 12)
            for v in (val(area(p.patch)), p.effective, d.effective, old_ms, join_ms)
        ],
    )
    a0 = rw * rp * p.effective
    R0 = 1 / (1 - a0 * g00)
    print(
        "old exact return gain; material bound on compensator",
        mp.nstr(a0 * g00, 14),
        float((c - F(64, 49)) * F(49, 64)),
        float((c - F(49, 64)) * F(64, 49)),
    )
    pa = (o[0] - h / 48, o[1] + h / 72)
    pb = p.mate(pa)
    q = (od[0] - h / 36, od[1] - h / 60)
    out = (F(-64, 100), F(201, 100))
    for v, w in ((rectangle(W)[0], out), (o, od), (rectangle(W)[2], rectangle(W)[3])):
        assert abs(
            kernel(pa, v, h) * kernel(pa, w, h)
            + p.density(pb, v, w) * kernel(pb, v, h) * kernel(pb, w, h)
            - val(c) * kernel(o, v, h) * kernel(o, w, h)
        ) < mp.mpf("1e-38")
    tracebound = val(area(old.P)) / (3 * mp.pi * val(h) ** 2)
    margin = min(p[0] - w[0] for p, w in zip(old.P, W))
    margin = min(margin, *(w[1] - p[1] for p, w in zip(old.P, W)))
    print(
        "certified rank multiplier for native fraction",
        mp.nstr(tracebound * (1 - val(h * h / (h * h + margin * margin)) ** 3), 15),
    )
    clip = ((F(-649, 1000), F(-645, 1000)), (F(1975, 1000), F(1981, 1000)))
    for spatial in (False, True):
        b0, b1 = (one_leg(z, W, h, spatial) for z in (o, od))
        for k in (mp.mpf(".70"), mp.mpf(".35")):
            a1 = rw * k * d.effective
            m1 = (b1 + g01 * a0 * R0 * b0) / (1 - a1 * (g11 + g01**2 * a0 * R0))
            m0 = R0 * (b0 + g01 * a1 * m1)
            fresh = mp.lu_solve(
                mp.matrix([[1 - g00 * a0, -g01 * a1], [-g01 * a0, 1 - g11 * a1]]),
                mp.matrix([b0, b1]),
            )
            assert mp.norm(fresh - mp.matrix([m0, m1])) < mp.mpf("1e-37")
            f = Fields(W, (p, d), (rp, k), (a0, a1), (m0, m1), spatial)
            start = perf_counter()
            La = f.surface(0, pa, out)
            Lb = f.surface(0, pb, out)
            Ld = f.surface(1, q, out)
            dt = (perf_counter() - start) * 1000
            assert abs(
                La * kernel(pa, out, h)
                + Lb * kernel(pb, out, h)
                - rp * val(c) * kernel(o, out, h) * m0
            ) < mp.mpf("1e-37")
            obs = d.clip(clip, k, m1)
            print(
                "spatial",
                spatial,
                "gain",
                k,
                "wall / native / companion / new native / nonuniform clip",
                *[mp.nstr(v, 13) for v in (f.wall(out), La, Lb, Ld, obs)],
                "three paper reads ms",
                round(dt, 3),
                flush=True,
            )


if __name__ == "__main__":
    with mp.workdps(45):
        verify()
