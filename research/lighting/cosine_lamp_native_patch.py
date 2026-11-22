"""A cosine-emitting point source at the studio lamp with the certified native aperture."""

import runpy
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import pairwise
from pathlib import Path
from time import perf_counter

import mpmath as mp
from flint import arb_poly, ctx

from .compensated_native_patch import Sheet, crossing, kernel
from .disk_return_moments import val
from .native_wall_quadratic import Pair
from .paired_wall_orbits import inside
from .rectangle_lamp_program import rectangle
from .region_optics import _clip
from .studio_lamp_certificate import WallLamp, rectangles, scene, window_edge
from .surface_geometry import x, y

here = Path(__file__).resolve().parent
arrangement = runpy.run_path(here / "cavity-lamp-periods.py")
two = runpy.run_path(here / "two-pole-aperture.py")["_wall_kernel"]


def midpoint(ball):
    r = ball.mid().fmpq()
    return mp.mpf(int(r.p)) / int(r.q)


def native_edges():
    data = arrangement["native_aperture"]()
    edges = []
    # Oppositely oriented copies are legitimate signed boundary terms. No
    # branch is removed by a distance or fitted silhouette classification.
    for tri, bands in arrangement["branches"](data):
        for X, Y, W, line, sign in arrangement["CONIC"]["edges"](tri, 2, bands):
            if line:
                a, b = (
                    mp.mpc(midpoint(X(v) / W(v)), midpoint(Y(v) / W(v)))
                    for v in (-sign, sign)
                )
                if a != b:
                    edges.append(((a, b - a), (mp.mpf(1),)))
            else:
                v = arb_poly([-sign, 2 * sign])
                xx, yy, ww = X(v), Y(v), W(v)
                z = tuple(
                    mp.mpc(midpoint(xx[i]), midpoint(yy[i]))
                    for i in range(max(len(xx), len(yy)))
                )
                edges.append((z, tuple(midpoint(a) for a in ww.coeffs())))
    return tuple(edges)


@dataclass(frozen=True)
class Lamp:
    light: tuple
    H: object
    h: object
    intensity: object
    albedo: object
    native: tuple
    blocked: tuple
    cut: tuple
    visibility: object

    @classmethod
    def compile(cls, data, pair, D, contour=native_edges):
        light = data["lamp"][:2]
        wall = next(s for s in data["sheets"] if s["id"] == "north-wall")
        H = data["lamp"][2] - wall["center"][2]
        h = pair.gap
        cut = tuple(
            tuple(l + (z - l) * H / (H - h) for z in axis) for l, axis in zip(light, D)
        )
        audit = rectangles(data, cut)
        assert {s for s, v in audit.items() if v != "clear"} == {
            "north-wall",
            "window-above",
        }
        slope = window_edge(data, cut)
        lit = _clip(rectangle(cut), light[1] + slope * (x - light[0]) - y)
        edges = []
        for a, b in zip(lit, lit[1:] + lit[:1]):
            zz = lambda p: mp.mpc(*map(val, p))
            edges.append(((zz(b), zz(a) - zz(b)), (mp.mpf(1),)))
        return cls(
            light,
            H,
            h,
            val(data["rgb"][0]),
            val(pair.wall_rgb[0]),
            contour(),
            tuple(edges),
            cut,
            WallLamp(data),
        )

    def direct(self, w, mounted):
        if not self.visibility.visible(w) or (mounted and inside(w, self.cut)):
            return 0
        return self.intensity * self.albedo * mp.pi * kernel(self.light, w, self.H)

    def crossing(self, p, edges):
        first = (*map(val, self.light), val(self.H))
        second = (*map(val, p), val(self.h))
        down = (0, 0, -1)
        return (
            self.intensity
            * self.albedo
            * mp.pi
            * two(first, second, down, down, [], arcs=edges, signed_chain=True)
        )


def area_reference(lamp, receivers, angular_weight=None):
    """Independent area quadrature of the native lamp/cosine-kernel products."""
    import numpy as np
    from scipy.integrate import quad_vec

    z, weights = np.polynomial.legendre.leggauss(72)
    total = np.zeros(len(receivers))
    dom = arrangement["DOMAIN"]
    for tri, bands in arrangement["branches"](arrangement["native_aperture"]()):
        pts = np.array(tri, float)[:, :2]
        du, dv = pts[1] - pts[0], pts[2] - pts[0]
        jac = abs(du[0] * dv[1] - du[1] * dv[0])
        for low, high, spans in bands:
            if not spans:
                continue
            l, r = [float(dom["root_value"](t)) for t in (low, high)]
            for left, right in spans:

                def section(s, left=left, right=right, du=du, dv=dv, pts=pts, jac=jac):
                    a, b = [
                        float(dom["branch_value"](side, mp.mpf(s)))
                        for side in (left, right)
                    ]

                    def integrate(lo, hi):
                        u = (lo + hi) / 2 + (hi - lo) * z / 2
                        xy = pts[0] + u[:, None] * du + s * dv
                        dl = (
                            np.sum((xy - np.array(lamp.light, float)) ** 2, axis=1)
                            + float(lamp.H) ** 2
                        )
                        values = []
                        for q, power in receivers:
                            dp = (
                                np.sum((xy - np.array(q, float)) ** 2, axis=1)
                                + float(lamp.h) ** 2
                            )
                            density = (
                                float(lamp.albedo * lamp.intensity)
                                * float(lamp.H) ** 2
                                * float(lamp.h) ** 2
                                / (np.pi * dl**power * dp**2)
                            )
                            if angular_weight is not None:
                                density *= angular_weight(xy, dl)
                            values.append((hi - lo) * jac / 2 * (weights @ density))
                        return np.array(values)

                    # Split at closest projected points for the sharply peaked checks.
                    bases = pts[0] + s * dv
                    breaks = sorted(
                        {
                            a,
                            b,
                            *(
                                max(
                                    a,
                                    min(
                                        b, (np.array(q, float) - bases) @ du / (du @ du)
                                    ),
                                )
                                for q, power in receivers
                            ),
                        }
                    )
                    return sum(integrate(l0, r0) for l0, r0 in pairwise(breaks))

                total += quad_vec(section, l, r, epsabs=2e-13, epsrel=2e-11)[0]
    return total


def verify():
    import numpy as np
    from scipy.integrate import dblquad

    data = scene()
    pair = Pair.compile(data)
    h = pair.gap
    o = (F(-597, 1000), F(2))
    od = (F(-636, 1000), F(1988, 1000))
    D = ((F(-650, 1000), F(-622, 1000)), (F(1973, 1000), F(2001, 1000)))
    old, new = Sheet.compile(pair.P, o, h), Sheet.compile(D, od, h)
    start = perf_counter()
    with ctx.workprec(220):
        lamp = Lamp.compile(data, pair, D)
    print(
        "full actual aperture records / fillet arcs / supplemental shadow edges / geometry ms",
        len(lamp.native),
        sum(len(w) > 1 for _, w in lamp.native),
        len(lamp.blocked),
        (perf_counter() - start) * 1000,
        flush=True,
    )

    @cache
    def incident(p):
        start = perf_counter()
        raw = lamp.crossing(p, lamp.native)
        delta = lamp.crossing(p, lamp.blocked)
        print(
            "source physical coordinates / bare first crossing / shadow change / ms",
            *(float(v) for v in p),
            mp.nstr(raw, 15),
            mp.nstr(delta, 15),
            round((perf_counter() - start) * 1000, 2),
            flush=True,
        )
        return raw, delta

    # Independent verification integrates just the removed physical illumination
    # in native wall coordinates, and separately checks the whole aperture below.
    audit = window_edge(data, lamp.cut)
    (l, r), (b, t) = tuple(tuple(map(float, axis)) for axis in lamp.cut)
    lx, ly = map(float, lamp.light)
    H = float(lamp.H)

    def check(p):
        px, py = map(float, p)

        def density(y, x):
            f = (
                float(lamp.albedo * lamp.intensity)
                * H
                * H
                / (H * H + (x - lx) ** 2 + (y - ly) ** 2) ** 2
            )
            return (
                f
                * float(h * h)
                / (np.pi * (float(h * h) + (x - px) ** 2 + (y - py) ** 2) ** 2)
            )

        return dblquad(
            density,
            l,
            r,
            b,
            lambda x: max(b, min(t, ly + float(audit) * (x - lx))),
            epsabs=1e-13,
        )[0]

    g00, g01, g11 = (crossing(a, b, pair.W, h) for a, b in ((o, o), (o, od), (od, od)))
    a0 = lamp.albedo * val(pair.paper_rgb[0]) * old.effective
    R0 = 1 / (1 - g00 * a0)
    raw, delta = incident(o)
    independently = area_reference(lamp, ((o, 2), (od, 2)))
    assert (
        max(abs(raw - independently[0]), abs(incident(od)[0] - independently[1])) < 1e-9
    )
    print(
        "full physical area errors",
        *(float(n - i) for n, i in zip((raw, incident(od)[0]), independently)),
        flush=True,
    )
    assert abs(delta + check(o)) < mp.mpf("1e-12")
    old_mass = R0 * raw
    b0 = raw + delta
    b1 = sum(incident(od))
    ordinary = (o[0] - h / 48, o[1] + h / 72)
    extra = (od[0] - h / 36, od[1] - h / 60)
    w = (F(-64, 100), F(201, 100))
    clip = ((F(-649, 1000), F(-645, 1000)), (F(1975, 1000), F(1981, 1000)))
    for gain in (mp.mpf(".70"), mp.mpf(".35")):
        a1 = lamp.albedo * gain * new.effective
        m1 = (b1 + g01 * a0 * R0 * b0) / (1 - a1 * (g11 + g01**2 * a0 * R0))
        m0 = R0 * (b0 + g01 * a1 * m1)
        fresh = mp.lu_solve(
            mp.matrix([[1 - g00 * a0, -g01 * a1], [-g01 * a0, 1 - g11 * a1]]),
            mp.matrix([b0, b1]),
        )
        assert mp.norm(fresh - mp.matrix([m0, m1])) < mp.mpf("1e-35")

        def native_read(p, m0=m0, a1=a1, m1=m1):
            return (
                sum(incident(p))
                + a0 * m0 * crossing(p, o, pair.W, h)
                + a1 * m1 * crossing(p, od, pair.W, h)
            )

        Lp = old.radiance(ordinary, w, val(pair.paper_rgb[0]), m0, native_read)
        Ld = new.radiance(extra, w, gain, m1, native_read)
        Lw = (
            lamp.direct(w, True)
            + a0 * m0 * kernel(o, w, h)
            + a1 * m1 * kernel(od, w, h)
        )
        print(
            "third gain / delta old moment / wall / native paper / new native / new clip",
            *[
                mp.nstr(v, 14)
                for v in (gain, m0 - old_mass, Lw, Lp, Ld, new.clip(clip, gain, m1))
            ],
            flush=True,
        )


if __name__ == "__main__":
    with mp.workdps(45):
        verify()
