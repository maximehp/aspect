"""Finite native angular support permits a contiguous ordinary wall patch in the real lamp."""

from fractions import Fraction as Fr
from itertools import product
from statistics import median

import mpmath as mp
import numpy as np
from flint import ctx

from .clipped_lamp_moments import LampMoments
from .native_angular_strength import timed
from .native_wall_outline import aperture, compact_edges
from .native_wall_quadratic import rectangle_field
from .ordinary_bulb_wall_patch import Coating, Frozen, density, dot
from .planar_gap_exchange import exchange, sides
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, mids
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import scene
from .two_ordinary_bulb_patches import Core, Pair


def corners(c):
    return [
        tuple(z + s * u + t * v for z, u, v in zip(c.o, c.u, c.v))
        for s, t in ((-c.d, -c.d), (c.d, -c.d), (c.d, 0), (-c.d, 0))
    ]


def verify():
    import resource

    from scipy.integrate import dblquad

    data = scene()
    with mp.workdps(55), ctx.workprec(270):
        geom = arrangement["native_aperture"]()
        prep = aperture(geom)
        L = LampMoments.compile(compact_edges(prepared=prep), data)
        old = Coating.compile(data, geom, prep, L)
        singles = [Frozen.compile(old, j) for j in range(3)]
        o = (Fr(1), Fr(".57"))
        width = Fr(".155")
        N = box(("-.652", "-.625"), ("2.028", "2.055"))
        clip = tuple(((a + t) / 2, (b + t) / 2) for t, (a, b) in zip(mids(N), N))
        queries = [
            tuple(map(Fr, p))
            for p in (("-.597", "1.885"), (".25", "1.94"), ("1", "1.05"), ("1", ".965"))
        ]
        P = old.geom.P
        pe = tuple(sides(rectangle(P)))
        for d in (old.geom.gap / 26, Fr(".045"), Fr(".09")):
            pair, edit = timed(
                Pair.add, old, data, L, o=o, half_width=width, patch_half_width=d
            )
            c = pair.coatings[1]
            pg = corners(c)
            bare = exchange(sides(pg), pe, c.geom.gap)
            reverse = exchange(pe, sides(pg), c.geom.gap)
            assert np.isclose(bare, reverse, rtol=2e-4, atol=1e-14)
            view = rectangle_field(P, c.geom.gap)

            def physical(t, s, c=c, view=view):
                w = [
                    float(z) + s * float(u) + t * float(v)
                    for z, u, v in zip(c.o, c.u, c.v)
                ]
                return float(dot(c.u, c.u)) * view(*w)

            # Independent area check also supplies a stable check on tiny far-field polygon flux.
            ref = dblquad(physical, -float(d), float(d), -float(d), 0, epsabs=1e-16)[0]
            assert np.isclose(bare, ref, rtol=3e-5, atol=1e-13), (bare, ref)
            print(
                "ordinary area m², unmodified P exchange, polygon/area relative, source/return factors, material edit ms",
                float(c.volume),
                ref,
                (bare - ref) / ref,
                c.source_factor,
                c.native_factor,
                edit,
                flush=True,
            )
            a = tuple(z - d * v / 2 for z, v in zip(c.o, c.v))
            b = c.mate(a)
            assert c.label(a) == "ordinary" and c.label(b) == "companion"
            for j, f0 in enumerate(singles):
                f, ft = timed(Core.update, f0, pair)
                n, nt = timed(f.mount, N)
                for gain, (rates, e) in product(
                    (0.35, 0.73),
                    (([float(data["rgb"][j]), 0], 0.0), ([11.0, 9.0], 0.015)),
                ):
                    s = n.settle(rates, gain, e)
                    G = np.vstack((f.old.albedo * f.G, gain * n.gram))
                    V = np.hstack((np.eye(2), np.eye(2)))
                    direct = np.linalg.solve(
                        np.eye(4) - (G * f.alpha) @ V,
                        G @ (f.rw * pair.source @ rates)
                        + np.r_[np.zeros(2), e * n.views],
                    )
                    assert np.allclose(direct[2:], s.new_m, rtol=2e-14, atol=0)
                    assert np.allclose(V @ direct, s.mass, rtol=2e-14, atol=0)
                    if j == 0 and gain == 0.73 and not e:
                        q = queries[-1]
                        na, ta = timed(s.wall, a, q)
                        nb, tb = timed(s.wall, b, q)
                        left = (
                            density(a, q, c.geom.gap) * na
                            + density(b, q, c.geom.gap) * nb
                        )
                        right = (
                            f.rw
                            * density(c.o, q, c.geom.gap)
                            * (
                                c.source_factor * c.lamp(a, rates)
                                + c.native_factor * s.mass[1]
                            )
                        )
                        assert np.isclose(left, right, rtol=1e-13)
                        assert (
                            s.wall(b, (Fr(3), Fr(3))) == 0
                        )  # An escaping direction outside the companion's lamp cone.
                        assert 0 < s.wall(b, None)
                        out = np.array([s.point(q) for q in queries])
                        T = f.rw * (pair.source @ rates)
                        print(
                            "source fractions, 4 hidden, new/clip/increment, ordinary/companion and ms",
                            [
                                pair.g(q) @ T / x
                                for q, x in zip(
                                    queries,
                                    [0.2161692219, 0.00014048512488, 0.006784653009],
                                )
                            ],
                            out,
                            s.point(mids(N)),
                            s.region(clip, True),
                            s.point(queries[0], True),
                            na,
                            nb,
                            ta,
                            tb,
                            flush=True,
                        )
                        print(
                            "true direct+indirect ordinary, fresh native/attach ms",
                            f.rw * c.lamp(a, rates),
                            na - f.rw * c.lamp(a, rates),
                            ft,
                            nt,
                        )
                        print(
                            "scalar/point/clip ms",
                            *[
                                median(timed(fun, *args)[1] for _ in range(101))
                                for fun, args in (
                                    (n.settle, (rates, gain, e)),
                                    (s.point, (q,)),
                                    (s.region, (clip, True)),
                                )
                            ],
                        )
        print(
            "fresh checks, peak RSS",
            36,
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
