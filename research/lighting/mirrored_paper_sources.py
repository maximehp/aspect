"""Independent paper emission edits with identical native masses and different ordinary wall images."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr

import numpy as np

from .planar_gap_exchange import area2, cross, difference
from .polynomial_native_projection import evaluated_pole, polynomial_area
from .quadratic_polygon_exchange import (
    affine,
    rational,
    reference,
    whole_projection,
)
from .rectangle_lamp_program import rectangle
from .shadowed_matte_port import Fields, cut, in_polygon
from .weighted_native_gram import chart


@dataclass(frozen=True)
class Source:
    poly: tuple
    frame: tuple
    intensity: object
    mass: np.ndarray

    @classmethod
    def prepare(cls, region, sign):
        a, b = (c.o for c in region.pair.coatings)
        d = difference(b, a)
        n = (-d[1], d[0])
        length2 = sum(x * x for x in d)

        def world(t, s):
            return tuple(z + Fr(t) * u + sign * Fr(s) * v for z, u, v in zip(a, d, n))

        poly = tuple(
            world(t, s)
            for t, s in ((".035", ".008"), (".064", ".010"), (".042", ".023"))
        )
        if area2(poly) < 0:
            poly = poly[::-1]
        assert all(
            in_polygon(rectangle(region.pair.coatings[0].geom.P), p) for p in poly
        )
        assert not cut(poly, region.R)
        frame = chart(poly)
        center, scale = frame
        x = affine((center[0] - a[0], scale[0], 0))
        y = affine((center[1] - a[1], 0, scale[1]))
        t = (rational(d[0]) * x + rational(d[1]) * y) / rational(length2)
        s = (rational(n[0]) * x + rational(n[1]) * y) / rational(sign * length2)
        shape = (
            1 + 12 * (t - rational(Fr(".046"))) + 18 * (s - rational(Fr(".014")))
        ) ** 2
        h = region.pair.coatings[0].geom.gap
        mass = np.array(
            [evaluated_pole([shape], poly, frame, w, h)[0] for w in (a, b)] + [0.0]
        )
        return cls(poly, frame, shape, mass)

    def point(self, p):
        if not in_polygon(self.poly, p):
            return 0.0
        c, s = self.frame
        return float(
            self.intensity(*(rational((z - k) / v) for z, k, v in zip(p, c, s)))
        )

    def view(self, w, h):
        return evaluated_pole([self.intensity], self.poly, self.frame, w, h)[0]

    def crop(self, receiver, h, check=False):
        terms = self.intensity.to_dict()
        keys = tuple(terms)
        if check:
            row = reference(self.poly, receiver, h, self.frame, keys)
        else:
            row, _ = whole_projection(self.poly, receiver, h, self.frame, keys)
        return sum(float(c) * s for c, s in zip(terms.values(), row))


@dataclass(frozen=True)
class State(Fields):
    source: Source
    strength: float

    def mass_change(self):
        return super().mass_change() + self.source.mass * self.strength

    def ordinary_input(self, w, change=False):
        h = self.mount.native.region.pair.coatings[0].geom.gap
        return super().ordinary_input(w, change) + self.strength * self.source.view(
            w, h
        )

    def point(self, p, change=False):
        return super().point(p, change) + self.strength * self.source.point(p)

    def region(self, b, new):
        base = super().region(b, new)
        return (
            base
            if new
            else base
            + self.strength
            * polynomial_area(
                self.source.intensity, cut(self.source.poly, b), self.source.frame
            )
        )


def illuminate(mount, profile, strength, rates, gain, emission):
    if strength < 0:
        raise ValueError("Paper emission strength must be nonnegative")
    f = mount.native
    original = f.baseline @ rates
    dark = f.shadow * (mount.removed @ rates) + f.response @ (strength * profile.mass)
    n = np.linalg.solve(
        np.eye(3) - gain * mount.G @ f.response,
        emission * mount.v + gain * mount.G @ (original + dark),
    )
    T = original + dark + f.response @ n
    mass = f.old.old.albedo * f.G @ T + n + strength * profile.mass
    return State(
        mount, rates, gain, emission, T, original, dark, n, mass, profile, strength
    )


def verify():
    import resource

    import mpmath as mp
    from flint import ctx

    from .curved_shadow_sources import fixture
    from .native_angular_strength import timed
    from .radial_hidden_paper import mids

    with mp.workdps(55), ctx.workprec(270):
        _, _, r, f, mount = fixture()
        (plus, minus), prep = timed(
            lambda: tuple(Source.prepare(r, s) for s in (1, -1))
        )
        # Independent endpoint evaluations of the two physically authored profiles.
        assert np.allclose(plus.mass, minus.mass, rtol=1e-14, atol=0)
        minus = replace(minus, mass=plus.mass)
        a, b = (c.o for c in r.pair.coatings)
        line = difference(b, a)
        print(
            "source area, common masses, complete source preparation ms",
            float(area2(plus.poly) / 2),
            plus.mass,
            prep,
        )
        for c in r.pair.coatings:

            def crop(t, v, c=c):
                return tuple(
                    k + c.d * (Fr(t) * i + Fr(v) * j) for k, i, j in zip(c.o, c.u, c.v)
                )

            receiver = tuple(
                crop(t, v)
                for t, v in (
                    ("-.1", "-.85"),
                    (".35", "-.70"),
                    (".3", "-.29"),
                    ("-.04", "-.34"),
                )
            )
            assert all(c.label(w) == "ordinary" for w in receiver)
            signs = [cross(line, difference(w, a)) for w in receiver]
            assert min(signs) > 0 or max(signs) < 0
            rows, tm = timed(
                lambda receiver=receiver, c=c: np.array(
                    [s.crop(receiver, c.geom.gap) for s in (plus, minus)]
                )
            )
            checks = np.array(
                [s.crop(receiver, c.geom.gap, True) for s in (plus, minus)]
            )
            assert np.allclose(rows, checks, rtol=1e-9, atol=0), (rows, checks)
            contrast = rows[0] - rows[1]
            assert contrast * float(signs[0]) > 0
            w = tuple(sum(i) / len(receiver) for i in zip(*receiver))
            for rates, gain, emission, power in (
                ((30.0, 0.0), 0.73, 0.0, 5.0),
                ((10.0, 4.0), 0.41, 0.02, 1.0),
            ):
                sp, sm = (
                    illuminate(mount, s, power, rates, gain, emission)
                    for s in (plus, minus)
                )
                assert np.array_equal(sp.T, sm.T) and np.array_equal(sp.n, sm.n)
                force = f.old.rw * r.actions @ rates
                force[2] -= f.old.rw * r.C * (mount.removed @ rates)
                built = np.vstack((f.old.old.albedo * f.G, gain * mount.G))
                Y = np.hstack((np.eye(3), np.eye(3)))
                direct = np.linalg.solve(
                    np.eye(6) - (built * f.alpha) @ Y,
                    built @ force + np.r_[power * plus.mass, emission * mount.v],
                )
                assert np.allclose(Y @ direct, sp.mass, rtol=1e-14, atol=0)
                q = mids(r.R)
                wp, wm = (s.wall(w, q) for s in (sp, sm))
                expected = (
                    f.old.rw
                    * power
                    * (plus.view(w, c.geom.gap) - minus.view(w, c.geom.gap))
                )
                assert np.isclose(wp - wm, expected, rtol=2e-8, atol=1e-16)
                print(
                    "patch, power, wall values, wall crop difference, fresh regional rows ms",
                    c.o,
                    power,
                    wp,
                    wm,
                    f.old.rw * power * contrast,
                    tm,
                )
        print("process RSS", resource.getrusage(0).ru_maxrss)


if __name__ == "__main__":
    verify()
