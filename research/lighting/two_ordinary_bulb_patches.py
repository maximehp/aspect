"""Add a second illuminated ordinary wall patch while retaining the first native response."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product

import mpmath as mp
import numpy as np

from .clipped_lamp_moments import LampMoments
from .native_paper_umbra import area, inside
from .native_wall_outline import aperture, compact_edges
from .native_wall_quadratic import rectangle_field
from .ordinary_bulb_wall_patch import Coating, Face, Frozen, density
from .ordinary_paper_angular_wall import square
from .planar_gap_exchange import guarded_view, sides
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, meet, mids
from .rectangle_lamp_program import rectangle
from .studio_lamp_certificate import scene
from .two_pole_height_derivatives import gram


@dataclass(frozen=True)
class Pair:
    coatings: tuple
    zone: tuple
    weights: np.ndarray
    source: np.ndarray

    @classmethod
    def add(
        cls,
        old,
        data,
        L,
        *,
        o=(Fr(1), Fr(".925")),
        half_width=Fr(".08"),
        patch_half_width=None,
    ):
        zone = square(o, half_width)
        # The rest of the original wall retains exactly its original BRDF.
        assert not meet(zone, square(old.o, 4 * old.d)) and not meet(zone, old.edit)
        c = Coating.local(
            data,
            L,
            old.geom,
            old.bulb,
            old.slot,
            o,
            zone,
            patch_half_width=patch_half_width,
        )
        base = old.strengths[0][1]
        mass = base**2 * float(area(zone))
        lamp = base * float(L.region(zone))
        for r, w in old.strengths[1:]:
            part = meet(zone, square(old.o, r))
            if part:
                mass += (w * w - base * base) * float(area(part))
                lamp += (w - base) * float(L.region(part))
            base = w
        # Column two admits bulb rays hitting the new physical region alone.
        source = np.array(
            [[old.lamp_actions[0] - lamp, 0], [c.lamp_actions[0], c.lamp_actions[0]]]
        )
        return cls(
            (old, c), zone, np.array([old.effective - mass, c.effective]), source
        )

    def views(self, b):
        h = self.coatings[0].geom.gap
        poly = rectangle(b)
        return np.array([guarded_view(sides(poly), c.o, h) for c in self.coatings])

    def matrix(self, b, old=None):
        a, c = self.coatings
        h = a.geom.gap
        g00 = gram(a.o, a.o, b, h) if old is None else old
        cross = gram(a.o, c.o, b, h)
        return np.array([[g00, cross], [cross, gram(c.o, c.o, b, h)]])

    def g(self, p):
        return np.array([density(p, c.o, c.geom.gap) for c in self.coatings])


@dataclass(frozen=True)
class Core:
    pair: Pair
    old: Face
    rw: float
    G: np.ndarray
    alpha: np.ndarray
    baseline: np.ndarray
    V: np.ndarray

    @classmethod
    def update(cls, single, pair):
        G = pair.matrix(single.native.box, old=single.native.gram)
        alpha = single.rw * pair.weights
        D = np.eye(2) - alpha[:, None] * single.native.albedo * G
        sol = np.linalg.solve(
            D, np.column_stack((single.rw * pair.source, np.diag(alpha)))
        )
        return cls(pair, single.native, single.rw, G, alpha, sol[:, :2], sol[:, 2:])

    def mount(self, b):
        if meet(b, self.pair.coatings[0].slot) != b:
            raise ValueError("The new matte shape lies outside the fixed optical slot")
        return Mount(self, b, self.pair.views(b), self.pair.matrix(b))


@dataclass(frozen=True)
class Mount:
    core: Core
    box: tuple
    views: np.ndarray
    gram: np.ndarray

    def settle(self, rates, gain, emission):
        if not 0 <= gain <= 1 or emission < 0 or any(k < 0 for k in rates):
            raise ValueError("Invalid source or gain")
        c = self.core
        T0 = c.baseline @ rates
        n = np.linalg.solve(
            np.eye(2) - gain * self.gram @ c.V,
            emission * self.views + gain * self.gram @ T0,
        )
        T = T0 + c.V @ n
        return Fields(
            self, tuple(rates), gain, emission, T, T0, c.old.albedo * c.G @ T + n, n
        )


@dataclass(frozen=True)
class Fields:
    mount: Mount
    rates: tuple
    gain: float
    emission: float
    T: np.ndarray
    T0: np.ndarray
    mass: np.ndarray
    new_m: np.ndarray

    def point(self, p, change=False):
        m = self.mount
        c = m.core
        if inside(c.old.box, p):
            return c.old.albedo * c.pair.g(p) @ (self.T - self.T0 if change else self.T)
        if inside(m.box, p):
            return self.emission + self.gain * c.pair.g(p) @ self.T
        return 0.0

    def region(self, b, new):
        m = self.mount
        c = m.core
        clip = meet(m.box if new else c.old.box, b)
        if not clip:
            return 0.0
        return (self.emission * float(area(clip)) if new else 0.0) + (
            self.gain if new else c.old.albedo
        ) * (c.pair.views(clip) @ self.T)

    def ordinary_input(self, w):
        m = self.mount
        c = m.core
        total = self.emission * rectangle_field(m.box, c.pair.coatings[0].geom.gap)(
            *map(float, w)
        )
        for o, T in zip(c.pair.coatings, self.T):
            h = o.geom.gap
            total += T * (
                c.old.albedo * gram(o.o, w, c.old.box, h)
                + self.gain * gram(o.o, w, m.box, h)
            )
        return total

    def wall(self, w, p):
        m = self.mount
        f = m.core
        j = int(inside(f.pair.zone, w))
        c = f.pair.coatings[j]
        lamp = c.lamp(w, [self.rates[0] + j * self.rates[1], 0])
        return c.outgoing(w, p, lamp, self.mass[j], self.ordinary_input, f.rw)


def verify():
    import resource
    from statistics import median

    from flint import ctx

    from .native_angular_strength import timed

    data = scene()
    with ctx.workprec(270), mp.workdps(55):
        geom = arrangement["native_aperture"]()
        prep = aperture(geom)
        L = LampMoments.compile(compact_edges(prepared=prep), data)
        old = Coating.compile(data, geom, prep, L)
        pair, edit = timed(Pair.add, old, data, L)
        assert np.linalg.det(pair.source) > 0
        print(
            "changed wall area, ordinary patch areas mm², wall edit ms, two physical sources",
            float(area(pair.zone)),
            [float(c.volume) * 1e6 for c in pair.coatings],
            edit,
            pair.source,
            flush=True,
        )
        placements = [
            box(("-.652", "-.625"), ("2.028", "2.055")),
            box(("-.639", "-.618"), ("2.032", "2.058")),
        ]
        pts = [
            tuple(map(Fr, p))
            for p in (("-.597", "1.885"), (".25", "1.94"), ("1", "1.05"), ("1", ".965"))
        ]
        for j in range(3):
            one = Frozen.compile(old, j)
            f, t = timed(Core.update, one, pair)
            assert np.linalg.det(f.G) > 0 and np.linalg.det(f.baseline) > 0
            for b in placements:
                N, install = timed(f.mount, b)
                p = mids(b)
                clip = tuple(((a + t) / 2, (c + t) / 2) for (a, c), t in zip(b, p))
                for gain, (rates, emission) in product(
                    (0.35, 0.73),
                    (([float(data["rgb"][j]), 0], 0.0), ([11.0, 9.0], 0.015)),
                ):
                    s = N.settle(rates, gain, emission)
                    # A distinct four-mass system has no eliminated native block.
                    G = np.vstack((f.old.albedo * f.G, gain * N.gram))
                    Y = np.column_stack((np.eye(2), np.eye(2)))
                    direct = np.linalg.solve(
                        np.eye(4) - (G * f.alpha) @ Y,
                        G @ (f.rw * pair.source @ rates)
                        + np.r_[np.zeros(2), emission * N.views],
                    )
                    assert np.allclose(Y @ direct, s.mass, rtol=5e-15, atol=0)
                    assert np.allclose(direct[2:], s.new_m, rtol=5e-15, atol=0)
                    fresh = f.rw * pair.source @ rates + f.alpha * (Y @ direct)
                    assert np.isclose(
                        s.region(clip, True),
                        emission * float(area(clip)) + gain * pair.views(clip) @ fresh,
                        rtol=3e-15,
                    )
                    if j == 0 and gain == 0.73 and not emission:
                        if b == placements[0]:
                            base = one.settle(one.attach(b, 1), rates, gain, 0)
                            new = [s.point(v) for v in pts]
                            past = [base.read(v) for v in pts]
                            mask = N.settle([0, 30.0], gain, 0)
                            obs = np.array(
                                [[s.point(v), mask.point(v)] for v in (pts[0], pts[-1])]
                            )
                            assert np.linalg.det(obs) > 0
                            print(
                                "one/two native hidden fields",
                                past,
                                new,
                                "second lamp alone",
                                [mask.point(v) for v in pts],
                                flush=True,
                            )
                            for c in pair.coatings:
                                A = tuple(z - c.d * v / 2 for z, v in zip(c.o, c.v))
                                B = c.mate(A)
                                receiver = c.o if inside(f.old.box, c.o) else pts[-1]
                                na, ta = timed(s.wall, A, receiver)
                                nc, tb = timed(s.wall, B, receiver)
                                left = na * density(
                                    A, receiver, c.geom.gap
                                ) + nc * density(B, receiver, c.geom.gap)
                                idx = int(inside(pair.zone, A))
                                right = (
                                    f.rw
                                    * density(c.o, receiver, c.geom.gap)
                                    * (1.25 * c.lamp(A, rates) + 1.5 * s.mass[idx])
                                )
                                assert np.isclose(left, right, rtol=1e-13)
                                print(
                                    "native/companion/full recovery ms",
                                    idx,
                                    na,
                                    nc,
                                    ta,
                                    tb,
                                )
                            updates = [
                                timed(N.settle, rates, gain, 0)[1] for _ in range(251)
                            ]
                            ptime = [timed(s.point, pts[0])[1] for _ in range(101)]
                            ctime = [timed(s.region, clip, True)[1] for _ in range(101)]
                            print(
                                "native extension, mount, gain, point, clip ms",
                                t,
                                install,
                                median(updates),
                                median(ptime),
                                median(ctime),
                            )
                        print(
                            "new point/clip/hidden increment",
                            s.point(p),
                            s.region(clip, True),
                            s.point(pts[0], True),
                            flush=True,
                        )
        print(
            "fresh systems, peak RSS",
            24,
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
