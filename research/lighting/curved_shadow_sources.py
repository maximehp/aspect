"""Spatially independent physical bulb edits after freezing native fields and the moving shadow."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from statistics import median

import mpmath as mp
import numpy as np
from flint import ctx

from .clipped_lamp_moments import LampMoments
from .convex_lamp_moments import ConvexLamp
from .convex_shadow_port import Source
from .disk_return_moments import val
from .native_angular_strength import timed
from .native_wall_outline import aperture, compact_edges
from .ordinary_bulb_wall_patch import Coating, Frozen
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, mids
from .rectangle_lamp_program import rectangle
from .shadowed_matte_port import Native, Region
from .studio_lamp_certificate import scene
from .two_ordinary_bulb_patches import Core, Pair


@dataclass(frozen=True)
class Profile:
    lamp: tuple
    linear: tuple
    square: tuple
    normalization: object
    whole: float

    @classmethod
    def prepare(cls, source, rect, sign, moments):
        mid = mids(rect)
        lamp = source.chart.lamp
        u = sign * Fr(2, 5) / (rect[0][1] - rect[0][0])
        v = sign * Fr(4, 5) / (rect[1][1] - rect[1][0])
        a = 1 + u * (lamp[0] - mid[0]) + v * (lamp[1] - mid[1])
        coeff = tuple(map(val, (a * a, 2 * a * u, 2 * a * v, 2 * u * v, u * u, v * v)))
        factor = moments[0] / sum(x * y for x, y in zip(coeff, moments))
        return cls(lamp, (a, u, v), coeff, factor, float(moments[0]))

    def action(self, moments):
        if len(moments) != 6:
            raise ValueError("This source requires the six quadratic moments")
        return float(
            self.normalization * sum(x * y for x, y in zip(self.square, moments))
        )

    def value(self, w):
        a, u, v = self.linear
        return float(
            self.normalization
            * val((a + u * (w[0] - self.lamp[0]) + v * (w[1] - self.lamp[1])) ** 2)
        )


def fixture_geometry(angle_degrees=24):
    data = scene(angle_degrees=angle_degrees)
    geom = arrangement["native_aperture"](angle_degrees=angle_degrees)
    prep = aperture(geom)
    L = LampMoments.compile(compact_edges(prepared=prep), data)
    old = Coating.compile(data, geom, prep, L)
    pair = Pair.add(
        old,
        data,
        L,
        o=(Fr(1), Fr(".57")),
        half_width=Fr(".155"),
        patch_half_width=Fr(".09"),
    )
    S = Source(ConvexLamp.freeze(L), old.bulb, data)
    w = box(("-2.490", "-2.470"), ("1.314", "1.354"))
    H = old.bulb.position[2] - old.bulb.wall_z
    ratio = (H - old.geom.gap) / H

    def back(p):
        return tuple(l + ratio * (x - l) for x, l in zip(p, old.bulb.position))

    D = tuple(
        tuple(l + ratio * (x - l) for x in b) for l, b in zip(old.bulb.position, w)
    )
    r = Region.compile(
        pair,
        L,
        data,
        slot=D,
        receiver=box(("-.609", "-.580"), ("1.325", "1.350")),
        clipped_lamp=S,
    )
    pg = tuple(
        (Fr("-2.48") + Fr(u), Fr("1.335") + Fr(v))
        for u, v in (("-.004", "-.002"), (".004", "-.001"), (".001", ".003"))
    )
    return S, w, r, tuple(map(back, pg))


def fixture():
    S, w, r, poly = fixture_geometry()
    old = r.pair.coatings[0]
    f = Native.freeze(r, Core.update(Frozen.compile(old, 0), r.pair))
    N = f.attach(poly)
    return S, w, r, f, N


def verify():
    import resource

    with mp.workdps(55), ctx.workprec(270):
        S, w, r, f, N = fixture()
        old = r.pair.coatings[0]
        q = mids(r.R)
        whole, geom_ms = timed(S.moments, rectangle(w))

        def edit():
            profiles = [Profile.prepare(S, w, s, whole) for s in (1, -1)]
            return N.with_profiles(f.add_profiles(profiles))

        upgraded, update = timed(edit)
        T = upgraded.native
        assert (
            T.response is f.response
            and upgraded.G is N.G
            and upgraded.moments is N.moments
        )
        assert np.linalg.matrix_rank(T.baseline) == 3 and np.all(
            T.baseline[:, 2] == T.baseline[:, 3]
        )
        assert not np.isclose(
            upgraded.removed[2], upgraded.removed[3], rtol=1e-4, atol=0
        )
        print(
            "new global rank, omega and spatial shadow actions, whole/reset/median repeated edit ms",
            np.linalg.matrix_rank(T.baseline),
            upgraded.removed,
            geom_ms,
            update,
            median(timed(edit)[1] for _ in range(101)),
        )
        center = tuple(sum(a) / 3 for a in zip(*N.poly))
        clip = tuple((min(a), max(a) - Fr(".001")) for a in zip(*N.poly))
        states = []
        for weights in ((0, 0, 30.0, 0), (0, 0, 0, 30.0), (30.0, 11.0, 7.0, 13.0)):
            for gain in (0.35, 0.73):
                s = upgraded.settle(weights, gain, 0.0)
                force = f.old.rw * T.region.actions @ weights
                force[2] -= f.old.rw * r.C * (upgraded.removed @ weights)
                G = np.vstack((f.old.old.albedo * f.G, gain * N.G))
                Y = np.hstack((np.eye(3), np.eye(3)))
                direct = np.linalg.solve(np.eye(6) - (G * f.alpha) @ Y, G @ force)
                assert np.allclose(Y @ direct, s.mass, rtol=1e-14, atol=0)
                if gain == 0.73:
                    states.append(s)
                    print(
                        "lamp rates, native probe/change, new point/clip",
                        weights,
                        s.point(q),
                        s.point(q, True),
                        s.point(center),
                        s.region(clip, True),
                    )
        a, b = states[:2]
        assert np.array_equal(a.T0, b.T0)
        assert a.point(q) != b.point(q) and a.region(clip, True) != b.region(clip, True)
        # The changed intensity at an exposed wall point is also an absolute physical read.
        w0 = (Fr("-2.48"), Fr("1.347"))
        assert old.bulb.lit(w0)
        assert a.wall(w0, q) != b.wall(w0, q)
        print(
            "equal pre-install native fields, after-install hidden/clip differences, wall values, peak RSS",
            a.point(q) - b.point(q),
            a.region(clip, True) - b.region(clip, True),
            a.wall(w0, q),
            b.wall(w0, q),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
