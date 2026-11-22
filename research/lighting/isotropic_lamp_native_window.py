"""Full isotropic studio lamp through a bounded angular coating with a wide bare window."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from time import perf_counter

import mpmath as mp
from flint import ctx

from .compensated_native_patch import Sheet, c, crossing, kernel, one_leg, radial
from .cosine_lamp_native_patch import Lamp, area_reference, two
from .disk_return_moments import val
from .native_wall_quadratic import Pair
from .paired_wall_orbits import area, inside
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import rectangles, scene

ratio = 8
down = (0, 0, -1)


@dataclass(frozen=True)
class Filter:
    wall: tuple
    dark: tuple
    light: tuple
    H: object
    lower_squared: object

    @classmethod
    def compile(cls, data, pair, lamp):
        # The first dark rectangle is strictly inside the physical paper-cast
        # shadow. The second is behind the opaque west sheet and contains the
        # independent camera crop on the new face.
        dark = (
            ((F(-54, 100), F(110, 100)), (F(100, 100), F(285, 100))),
            ((F(-638, 1000), F(-624, 1000)), (F(1994, 1000), F(2001, 1000))),
        )
        sh = tuple(
            tuple(l + lamp.H / (lamp.H - lamp.h) * (z - l) for z in row)
            for row, l in zip(pair.P, lamp.light)
        )
        assert all(inside(p, sh) for p in rectangle(dark[0]))
        assert rectangles(data, dark[1])["window-above"] == "blocked"
        far = max(
            sum((a - b) ** 2 for a, b in zip(w, lamp.light)) for w in rectangle(pair.W)
        )
        low = lamp.H**2 / (lamp.H**2 + far)
        assert c * F(64, 49) / (ratio * low) < 1
        return cls(pair.W, dark, tuple(lamp.light), lamp.H, low)

    def value(self, w):
        if not inside(w, self.wall) or any(inside(w, r) for r in self.dark):
            return mp.mpf(1)
        return val(self.H) / mp.sqrt(
            val(self.H**2 + sum((a - b) ** 2 for a, b in zip(self.light, w)))
        )

    def profile(self, p, w, h):
        return kernel(p, w, h) / self.value(w)


@dataclass(frozen=True)
class Coated:
    sheet: Sheet
    optic: Filter

    @classmethod
    def compile(cls, domain, o, h, optic):
        base = Sheet.compile(domain, o, h)
        (l, r), v = base.pair
        cut = l + (r - l) / (ratio + 1)
        a = ((l, cut), v)
        effective = val(c * area(a)) + val(optic.lower_squared) * (
            base.effective - val(c * area(base.patch))
        )
        return cls(Sheet(domain, o, h, a, base.pair, effective), optic)

    def mate(self, p):
        cut = self.sheet.patch[0][1]
        return cut - (p[0] - cut) / ratio, p[1]

    def radiance(self, p, w, gain, mass, weighted_incident):
        s = self.sheet
        b = self.optic.value(w)
        if inside(p, s.patch):
            return gain * b * weighted_incident(p)
        g = self.optic.profile(s.pole, w, s.h)
        K = kernel(p, w, s.h)
        if inside(p, s.pair):
            mate = self.mate(p)
            return (
                gain
                * (
                    val(c) * g * mass
                    - b * kernel(mate, w, s.h) * weighted_incident(mate)
                )
                / (ratio * K)
            )
        r = self.optic.lower_squared / (
            16 * (1 + sum((a - z) ** 2 for a, z in zip(p, s.pole)) / s.h**2) ** 4
        )
        return gain * val(r) * g * mass / K


def weighted_gram(p, q, gap, optic):
    first = (*map(val, p), val(gap))
    second = (*map(val, q), val(gap))
    d = mp.mpc(*(val(z - y) for z, y in zip(p, optic.light)))
    h = val(gap)
    coeff = {
        (0, 0): h * abs(d) ** 2,
        (1, 0): h * d.conjugate(),
        (0, 1): h * d,
        (1, 1): h,
    }

    def extra(box):
        if p == q:
            # |u+d|^2 = |u|^2 + |d|^2 + 2 u.d. Integrate the odd part by
            # the gradient of D^-3; all four straight edges have rational endpoints.
            total = radial(3, box, p, gap) + (abs(d) ** 2 - h * h) * radial(
                4, box, p, gap
            )
            pg = rectangle(box)
            for a, b in zip(pg, pg[1:] + pg[:1]):
                dx, dy = (v - u for v, u in zip(b, a))
                length = abs(dx) + abs(dy)
                ex, ey = dx / length, dy / length
                tx = val(ex * (a[0] - p[0]) + ey * (a[1] - p[1]))
                dn = val(ey * (a[0] - p[0]) - ex * (a[1] - p[1]))
                v = h * h + dn * dn

                def J(t, v=v):
                    j = mp.atan(t / mp.sqrt(v)) / mp.sqrt(v)
                    for k in (2, 3):
                        j = (t / (v + t * t) ** (k - 1) + (2 * k - 3) * j) / (
                            2 * (k - 1) * v
                        )
                    return j

                total -= (
                    (d.real * val(ey) - d.imag * val(ex))
                    * (J(tx + val(length)) - J(tx))
                    / 3
                )
            return h**4 / mp.pi**2 * total
        return two(
            first,
            second,
            down,
            down,
            [mp.mpc(*map(val, z)) for z in rectangle(box)],
            source_profile=(2, coeff),
        )

    return (
        crossing(p, q, optic.wall, gap)
        + (extra(optic.wall) - sum(extra(r) for r in optic.dark)) / val(optic.H) ** 2
    )


@dataclass(frozen=True)
class Source:
    lamp: Lamp
    optic: Filter

    def direct(self, w, added=True):
        # On every directly lit ray optic.value is H/sqrt(D).
        return self.lamp.direct(w, added) / self.optic.value(w)

    def weighted_source(self, p, added):
        l = self.lamp
        return l.crossing(p, l.native) + (l.crossing(p, l.blocked) if added else 0)

    def port(self, p, edges):
        l = self.lamp
        first = (*map(val, l.light), val(l.H))
        second = (*map(val, p), val(l.h))
        return (
            l.intensity
            * l.albedo
            * mp.pi
            / val(l.H)
            * two(
                first,
                second,
                down,
                down,
                [],
                arcs=edges,
                source_profile=(1, {(0, 0): 1}),
                signed_chain=True,
            )
        )


@dataclass(frozen=True)
class Fields:
    source: Source
    shapes: tuple
    gains: tuple
    alpha: tuple
    mass: tuple
    added: bool

    def wall(self, w):
        return self.source.direct(w, self.added) + sum(
            a * m * s.optic.profile(s.sheet.pole, w, s.sheet.h)
            for a, m, s in zip(self.alpha, self.mass, self.shapes)
        )

    def weighted_incident(self, p):
        return self.source.weighted_source(p, self.added) + sum(
            a * m * crossing(p, s.sheet.pole, s.optic.wall, s.sheet.h)
            for a, m, s in zip(self.alpha, self.mass, self.shapes)
        )

    def paper(self, i, p, w):
        return self.shapes[i].radiance(
            p, w, self.gains[i], self.mass[i], self.weighted_incident
        )

    def normal_clip(self, i, clip):
        shape = self.shapes[i]
        assert any(
            all(inside(p, box) for p in rectangle(clip)) for box in shape.optic.dark
        )
        return val(shape.optic.lower_squared) * shape.sheet.clip(
            clip, self.gains[i], self.mass[i]
        )


def verify():
    data = scene()
    pair = Pair.compile(data)
    o = (F(1, 4), F(194, 100))
    od = (F(-636, 1000), F(1988, 1000))
    D = ((F(-650, 1000), F(-622, 1000)), (F(1973, 1000), F(2001, 1000)))
    h = pair.gap
    with ctx.workprec(220):
        l = Lamp.compile(data, pair, D)
    opt = Filter.compile(data, pair, l)
    p, d = Coated.compile(pair.P, o, h, opt), Coated.compile(D, od, h, opt)
    source = Source(l, opt)
    rw, rp = l.albedo, val(pair.paper_rgb[0])
    alpha0 = rw * rp * p.sheet.effective
    st = perf_counter()
    g00, g01, g11 = (
        weighted_gram(a, b, h, opt) for a, b in ((o, o), (o, od), (od, od))
    )
    print(
        "global window lower factor / three Gram entries / seconds",
        float(opt.lower_squared),
        *[mp.nstr(z, 11) for z in (g00, g01, g11)],
        perf_counter() - st,
        flush=True,
    )
    R0 = 1 / (1 - alpha0 * g00)

    @cache
    def port(z):
        start = perf_counter()
        raw = source.port(z, l.native)
        delta = source.port(z, l.blocked)
        print(
            "first port actual bulb / mounting change / seconds",
            mp.nstr(raw, 13),
            mp.nstr(delta, 13),
            perf_counter() - start,
            flush=True,
        )
        return raw, delta

    raw, delta = port(o)
    b0 = raw + delta
    b1 = sum(port(od))
    # The independent reference handles radial exponents directly in physical area.
    refs = area_reference(l, ((o, 1), (od, 1)))
    errors = [
        abs(v[0] - ref / float(l.H**2)) for v, ref in zip((port(o), port(od)), refs)
    ]
    assert max(errors) < 1e-9, errors
    clip = ((F(-634, 1000), F(-626, 1000)), (F(1995, 1000), F(2000, 1000)))
    lo, hi = p.sheet.patch[0]
    pa = ((lo + hi) / 2, o[1] + h / 72)
    qb = ((d.sheet.patch[0][0] + d.sheet.patch[0][1]) / 2, od[1] - h / 60)
    # A disk centred at any point in A fits inside the certified shadow rectangle.
    margin = min(
        min(a[0] - b[0], b[1] - a[1]) for a, b in zip(p.sheet.patch, opt.dark[0])
    )
    bare = margin**2 / (margin**2 + h**2)
    assert bare > F(997, 1000)
    print(
        "A: native angular measure lower / pair measure / actual bare rectangle at probe",
        float(bare),
        float(bare**2),
        float(one_leg(pa, opt.dark[0], h, False)),
        "independent source errors",
        *[float(z) for z in errors],
        flush=True,
    )
    w = (F(0), F(2))
    for gain in (mp.mpf(".70"), mp.mpf(".35")):
        a1 = rw * gain * d.sheet.effective
        m1 = (b1 + g01 * alpha0 * R0 * b0) / (1 - a1 * (g11 + alpha0 * g01**2 * R0))
        m0 = R0 * (b0 + a1 * g01 * m1)
        fresh = mp.lu_solve(
            mp.matrix([[1 - g00 * alpha0, -g01 * a1], [-g01 * alpha0, 1 - g11 * a1]]),
            mp.matrix([b0, b1]),
        )
        assert mp.norm(fresh - mp.matrix([m0, m1])) < mp.mpf("1e-34")
        field = Fields(source, (p, d), (rp, gain), (alpha0, a1), (m0, m1), True)
        oldfield = Fields(source, (p,), (rp,), (alpha0,), (R0 * raw,), False)
        U = field.weighted_incident(pa)
        L = p.radiance(pa, w, rp, m0, lambda _, U=U: U)
        back = (hi + ratio * (hi - pa[0]), pa[1])
        C = p.radiance(back, w, rp, m0, lambda _, U=U: U)
        assert abs(
            L * kernel(pa, w, h)
            + ratio * C * kernel(back, w, h)
            - rp * val(c) * m0 * opt.profile(o, w, h)
        ) < mp.mpf("1e-34")
        print(
            "gain / shadowed W / paper / companion / new / new clip / old W change",
            *[
                mp.nstr(z, 15)
                for z in (
                    gain,
                    field.wall(w),
                    L,
                    C,
                    field.paper(1, qb, w),
                    field.normal_clip(1, clip),
                    field.wall(w) - oldfield.wall(w),
                )
            ],
            flush=True,
        )


if __name__ == "__main__":
    with mp.workdps(45):
        verify()
