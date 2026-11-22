"""An independent emission pattern on the frozen isotropic-lamp paper optics."""

from dataclasses import dataclass
from fractions import Fraction as F
from statistics import median
from time import perf_counter_ns

import mpmath as mp
from flint import ctx

from .cosine_lamp_native_patch import Lamp, area_reference, two
from .disk_return_moments import val
from .isotropic_lamp_native_window import (
    Coated,
    Fields,
    Filter,
    Source,
    down,
    weighted_gram,
)
from .native_wall_outline import compact_edges
from .native_wall_quadratic import Pair
from .studio_lamp_certificate import scene


@dataclass(frozen=True)
class AngularSource(Source):
    straight: object
    skew: object

    def direct(self, w, added=True):
        X, Y = (val(z - l) for z, l in zip(w, self.lamp.light))
        D = val(self.lamp.H) ** 2 + X**2 + Y**2
        return super().direct(w, added) * (
            self.straight + self.skew * (3 * X + 4 * Y) ** 2 / (25 * D)
        )

    def action(self, p, edges, power):
        l = self.lamp
        H = val(l.H)
        g = mp.mpc(3, -4) / 10
        # (straight*D + skew*(3X+4Y)^2/25) in the lamp's complex chart.
        poly = {
            (0, 0): self.straight * H**2,
            (1, 1): self.straight + 2 * self.skew * abs(g) ** 2,
            (2, 0): self.skew * g * g,
            (0, 2): self.skew * g.conjugate() ** 2,
        }
        value = two(
            (*map(val, l.light), H),
            (*map(val, p), val(l.h)),
            down,
            down,
            [],
            arcs=edges,
            source_profile=(power, poly),
            signed_chain=True,
        )
        return l.intensity * l.albedo * mp.pi * (H if power == 3 else 1 / H) * value

    def weighted_source(self, p, added):
        arcs = self.lamp.native + (self.lamp.blocked if added else ())
        return self.action(p, arcs, 3)

    def port(self, p, edges):
        return self.action(p, edges, 2)


def verify():
    import tracemalloc

    import numpy as np

    data = scene()
    pair = Pair.compile(data)
    h = pair.gap
    o = (F(1, 4), F(194, 100))
    od = (F(-636, 1000), F(1988, 1000))
    D = ((F(-650, 1000), F(-622, 1000)), (F(1973, 1000), F(2001, 1000)))
    with ctx.workprec(220):
        lamp = Lamp.compile(data, pair, D, compact_edges)
    opt = Filter.compile(data, pair, lamp)
    p, d = Coated.compile(pair.P, o, h, opt), Coated.compile(D, od, h, opt)
    old = Source(lamp, opt)
    skew = AngularSource(lamp, opt, 0, 1)
    a, j = mp.mpf(".625"), mp.mpf(".875")
    fresh_drive = AngularSource(lamp, opt, a, j)
    arcs = lamp.native + lamp.blocked
    rp, rw, gain = val(pair.paper_rgb[0]), lamp.albedo, mp.mpf(".70")
    alpha = (rp * rw * p.sheet.effective, gain * rw * d.sheet.effective)
    G = mp.matrix(
        [
            [weighted_gram(o, o, h, opt), weighted_gram(o, od, h, opt)],
            [0, weighted_gram(od, od, h, opt)],
        ]
    )
    G[1, 0] = G[0, 1]
    A = mp.eye(2) - G * mp.diag(alpha)

    def column(source):
        return mp.lu_solve(A, mp.matrix([source.port(z, arcs) for z in (o, od)]))

    t = perf_counter_ns()
    m0 = column(old)
    iso_ms = (perf_counter_ns() - t) / 1e6
    t = perf_counter_ns()
    m1 = column(skew)
    skew_ms = (perf_counter_ns() - t) / 1e6
    assert abs(m0[0] * m1[1] - m0[1] * m1[0]) > mp.mpf("1e-8")

    def gains(a, j):
        return tuple(a * v + j * u for v, u in zip(m0, m1))

    times = []
    for _ in range(101):
        begin = perf_counter_ns()
        mix = gains(a, j)
        times.append(perf_counter_ns() - begin)
    tracemalloc.start()
    gains(a, j)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    fresh = column(fresh_drive)
    assert mp.norm(fresh - mp.matrix(mix)) < mp.mpf("1e-32")
    print(
        "contour terms / old and new spatial preparation ms / two-intensity update us and bytes",
        len(arcs),
        round(iso_ms, 3),
        round(skew_ms, 3),
        median(times) / 1000,
        peak,
        flush=True,
    )
    fields = tuple(
        Fields(s, (p, d), (rp, gain), alpha, m, True)
        for s, m in zip((old, skew, fresh_drive), (m0, m1, fresh))
    )
    l, r = p.sheet.patch[0]
    pa = ((l + r) / 2, o[1] + h / 72)
    w = (F(0), F(2))
    clip = ((F(-634, 1000), F(-626, 1000)), (F(1995, 1000), F(2000, 1000)))
    for name, read in (
        ("W", lambda f: f.wall(w)),
        ("old native window", lambda f: f.paper(0, pa, w)),
        ("new clip", lambda f: f.normal_clip(1, clip)),
    ):
        results = [read(f) for f in fields]
        assert abs(a * results[0] + j * results[1] - results[2]) < mp.mpf("1e-32")
        print(
            name,
            "isotropic / skew alone / mixed",
            *[mp.nstr(v, 15) for v in results],
            flush=True,
        )
    lx, ly = map(float, lamp.light)
    refs = area_reference(
        lamp,
        ((o, 1), (od, 1), (pa, 2)),
        lambda xy, dl: (3 * (xy[:, 0] - lx) + 4 * (xy[:, 1] - ly)) ** 2 / (25 * dl),
    )
    vals = [skew.port(z, lamp.native) * val(lamp.H**2) for z in (o, od)] + [
        skew.weighted_source(pa, False)
    ]
    assert np.max(np.abs(np.asarray(vals, float) - refs)) < 1e-9
    print(
        "independent skew physical area errors",
        *[float(v - r) for v, r in zip(vals, refs)],
        flush=True,
    )


if __name__ == "__main__":
    with mp.workdps(45):
        verify()
