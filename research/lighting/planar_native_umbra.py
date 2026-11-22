"""All planar blockers join the native unfiltered bulk before selecting the collector."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product

import mpmath as mp
import numpy as np

from .conic_solid_angle import first_moments, solid_angle
from .cosine_lamp_native_patch import arrangement
from .native_paper_umbra import Umbra, area
from .native_paper_umbra import exchange as box_exchange
from .native_wall_outline import compact_edges, world
from .native_wall_quadratic import Pair
from .planar_gap_exchange import (
    area2,
    boundary,
    cross,
    difference,
    exchange,
    orient,
    sides,
    view,
)
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import scene


@dataclass(frozen=True)
class PlanarShadow:
    lit: tuple
    border: tuple
    area: Fr
    gap: Fr

    @classmethod
    def compile(cls, g, data):
        row = data["row"]
        raw = row["cells"] + [c["poly"] for c in row["curvedCells"]]
        lit = orient(tuple(tuple(world(p)[:2] for p in pg) for pg in raw))
        assert all(
            all(l <= z <= r for z, (l, r) in zip(p, g.W)) for pg in lit for p in pg
        )
        dark = boundary((rectangle(g.W), *(p[::-1] for p in lit)))
        return cls(lit, dark, area(g.W) - sum(area2(p) / 2 for p in lit), g.gap)

    def contains(self, pos):
        p = tuple(map(Fr, pos))
        return not any(
            all(cross(difference(b, a), difference(p, a)) >= 0 for a, b in sides(poly))
            for poly in self.lit
        )

    def view(self, x, y):
        return view(self.border, (x, y), float(self.gap))

    def exchange(self, box):
        return exchange(self.border, boundary([rectangle(box)]), self.gap)


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx
    from scipy.integrate import dblquad

    data = scene()
    g = Pair.compile(data)
    geom = arrangement["native_aperture"]()
    with ctx.workprec(200), mp.workdps(48):
        t = perf_counter_ns()
        dark = PlanarShadow.compile(g, geom)
        cold = (perf_counter_ns() - t) / 1e6
        times = []
        for _ in range(21):
            t = perf_counter_ns()
            D = dark.exchange(g.P)
            times.append((perf_counter_ns() - t) / 1e6)
        tracemalloc.start()
        dark.exchange(g.P)
        _, pk = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        assert np.isclose(
            D, exchange(boundary([rectangle(g.P)]), dark.border, g.gap), rtol=5e-14
        )
        for box in (
            g.P,
            ((Fr(-607, 1000), Fr(-587, 1000)), (Fr(37, 20), Fr(187, 100))),
        ):
            physical = dblquad(
                lambda y, x: dark.view(x, y),
                *map(float, box[0]),
                *map(float, box[1]),
                epsabs=1e-10,
                epsrel=1e-10,
            )[0]
            assert abs(physical - dark.exchange(box)) < 3e-11
        # A direct fractional separation proof places the entire lit near-square outside the bulk.
        probe = ((Fr(-607, 1000), Fr(-587, 1000)), (Fr(37, 20), Fr(187, 100)))
        assert any(
            all(
                all(cross(difference(b, a), difference(v, a)) >= 0 for a, b in sides(p))
                for v in product(*probe)
            )
            for p in dark.lit
        )
        c = Umbra.compile(data, dark)
        old = Umbra.compile(data)
        bulk = (0.25, 1.94)
        assert dark.contains(bulk)
        src_edges = compact_edges(geom)
        omega = solid_angle(src_edges, c.light[:2], c.height)
        first = first_moments(src_edges, c.light[:2], c.height)
        sources = c.source_moments(omega, first)
        for mode, source in enumerate(sources):
            b = c.bridge
            res = b.response(*source)
            print(
                "lamp / two channels / absolute hidden active and native bulk",
                mode,
                source,
                c.field((-0.595, 1.864), True, res, 0),
                res[0],
            )
        print(
            "planar lit cells / native dark boundary edges / area / retained / extra original exchange / construction and polygon exchange ms / peak",
            len(dark.lit),
            len(dark.border),
            float(dark.area),
            c.retention,
            float(c.retention - old.retention) * float(box_exchange(g.W, g.P, g.gap)),
            cold,
            median(times),
            pk,
        )


if __name__ == "__main__":
    verify()
