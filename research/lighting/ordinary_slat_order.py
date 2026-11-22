"""Whole-paper order certificates for a finite rigid slat edit in the unmodified ordinary cavity."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import inf, nextafter

from flint import arb, ctx

from .native_wall_outline import dom, world
from .optimal_native_mixing import intersect
from .planar_gap_exchange import area2, cross, difference, sides
from .projected_polygon_exchange import clip, halfplanes
from .rounded_slat_actions import Shadow, fan, position, real


def hull(points):
    pts = sorted(set(points))

    def chain(seq):
        out = []
        for q in seq:
            while (
                len(out) >= 2
                and cross(difference(out[-1], out[-2]), difference(q, out[-1])) <= 0
            ):
                out.pop()
            out.append(q)
        return out[:-1]

    return tuple(chain(pts) + chain(reversed(pts)))


def envelopes(sh):
    # Every corner is contained in the triangle of its three true projected
    # positive-weight controls. Dyadic boxes enclose those exact coordinates.
    outer = []
    contacts = []
    org = sh.bulb.origin
    for seg in sh.contour:
        candidates = [seg.point(arb(0)), seg.point(arb(1))]
        if len(seg.W) > 1:
            candidates.append((seg.N[0] + seg.N[1] / 2) / (seg.W[0] + seg.W[1] / 2))
        else:
            contacts.extend(candidates)
        for z in candidates:
            ranges = []
            for t, c in zip((z.real, z.imag), org):
                l, r = map(
                    Fr,
                    (
                        nextafter(float(t.lower()), -inf),
                        nextafter(float(t.upper()), inf),
                    ),
                )
                assert real(l) < t < real(r)
                ranges.append((c + l, c + r))
            outer.extend(product(*ranges))
    center = tuple(
        sum(Fr(float(getattr(z, s))) for z in contacts) / len(contacts)
        for s in ("real", "imag")
    )
    inner = []
    for z in contacts:
        # The rational points only construct a sufficient enclosure. The exact
        # finite ray predicate certifies their entire convex hull lies in the shadow.
        uv = tuple(
            (a + 4095 * Fr(float(v))) / 4096 for a, v in zip(center, (z.real, z.imag))
        )
        assert dom["blocked"](sh.bulb.legs[0], *uv)
        inner.append(tuple(x + y for x, y in zip(uv, org)))
    return hull(inner), hull(outer)


def subtract(poly, mask):
    # Disjoint open pieces classified by the first violated facet.
    out = []
    for (nx, ny), c in halfplanes(mask):
        exterior = clip(poly, (-c, nx, ny))
        if exterior and area2(exterior) > 0:
            out.append(exterior)
        poly = clip(poly, (c, -nx, -ny))
        if not poly or not area2(poly):
            break
    return out


@dataclass(frozen=True)
class Patch:
    poly: tuple
    bounds: tuple
    mass: arb

    @classmethod
    def make(cls, poly, sh):
        p = tuple(position(x, sh.bulb.origin) for x in poly)
        measure = sum(fan(a, b, sh.H) for a, b in sides(p))
        if not measure > 0:
            raise ArithmeticError("Expected positive spherical area")
        return cls(poly, tuple((min(x), max(x)) for x in zip(*poly)), measure)

    def distance(self, receiver, far):
        if far:
            return max(
                sum(max(abs(p - l), abs(p - r)) ** 2 for p, (l, r) in zip(q, receiver))
                for q in self.poly
            )
        return sum(
            max(l0 - r1, l1 - r0, 0) ** 2
            for (l0, r0), (l1, r1) in zip(self.bounds, receiver)
        )


def changes(cells, inside, outside, sh):
    # A guaranteed subset of new exposure, or a superset of lost exposure.
    return tuple(
        Patch.make(q, sh)
        for cell in cells
        for q in subtract(intersect(cell, inside), outside)
    )


def bound(rows, receiver, h):
    return sum(
        f.mass / real(h * h + f.distance(receiver, True)) ** 2 for f in rows[0]
    ) - sum(f.mass / real(h * h + f.distance(receiver, False)) ** 2 for f in rows[1])


@dataclass(frozen=True)
class Published:
    gained: tuple
    lost: tuple
    possible_gain: tuple
    definite_loss: tuple
    before: object
    after: object

    @classmethod
    def prepare(cls, cells, before, after):
        i, o = envelopes(before)
        j, k = envelopes(after)
        return cls(
            changes(cells, i, k, before),
            changes(cells, k, i, before),
            changes(cells, o, j, before),
            changes(cells, j, o, before),
            before,
            after,
        )

    def supply(self, receiver, h, rw):
        lower = bound((self.gained, self.lost), receiver, h)
        upper = -bound((self.definite_loss, self.possible_gain), receiver, h)
        factor = real(rw * h * h) / arb.pi()
        return lower * factor, upper * factor

    def lost_threshold(self, rw):
        # Minimum lost direct radiance on the wall per unit intensity.
        H = self.after.H
        return min(
            real(rw)
            * H
            / (
                H * H
                + max(abs(position(p, self.after.bulb.origin)) ** 2 for p in f.poly)
            )
            ** arb("1.5")
            for f in self.lost
        )


def minimum_return(paper, wall, h):
    clearance = min(d for (p, q), (a, b) in zip(paper, wall) for d in (p - a, b - q))
    radius = min(clearance, min(r - l for l, r in paper) / 4)
    return (radius * radius / (radius * radius + h * h)) ** 2 / 4


def sampled_check(pose0, pose1, g, checks):
    """Independent verification only, original direct visibility and two finite diffuse balances."""
    import importlib.util
    from pathlib import Path

    import numpy as np
    from scipy import fft

    spec = importlib.util.spec_from_file_location(
        "strip_reference", Path(__file__).with_name("cavity-strip-studio.py")
    )
    strip = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(strip)
    step = 0.01
    nx, ny = (round(float(r - l) / step) for l, r in g.W)
    x, y = (float(l) + (np.arange(n) + 0.5) * step for (l, _), n in zip(g.W, (nx, ny)))
    X, Y = np.meshgrid(x, y, indexing="ij")

    def direct(angle):
        data = strip.studio(angle)
        lx, ly, lz = data["lightPosition"]
        H = lz - next(
            v["center"][2] for v in data["rectangles"] if v["id"] == "north-wall"
        )
        result = np.zeros_like(X)
        for dx, dy in product((-0.375, -0.125, 0.125, 0.375), repeat=2):
            xx, yy = X + dx * step, Y + dy * step
            result += (
                strip.clear_wall(xx, yy, data)
                * float(g.wall_rgb[0])
                * H
                / (H * H + (xx - lx) ** 2 + (yy - ly) ** 2) ** 1.5
                / 16
            )
        return result

    e0, e1 = direct(pose0), direct(pose1)
    dims = tuple(fft.next_fast_len(2 * n - 1) for n in (nx, ny))
    xx, yy = [step * np.minimum(np.arange(n), n - np.arange(n)) for n in dims]
    h = float(g.gap)
    transform = fft.rfftn(
        (step * h) ** 2 / (np.pi * (h * h + xx[:, None] ** 2 + yy[None, :] ** 2) ** 2)
    )

    def act(a):
        return fft.irfftn(fft.rfftn(a, s=dims) * transform, s=dims)[:nx, :ny]

    def inside(b):
        return (
            (X > float(b[0][0]))
            & (X < float(b[0][1]))
            & (Y > float(b[1][0]))
            & (Y < float(b[1][1]))
        )

    active = inside(g.P)
    for slot, gain, crop, lower, maximum in checks:
        mat = active * float(g.paper_rgb[0])
        attached = inside(slot) if slot else np.zeros_like(active)
        mat[attached] = gain

        def fresh(e, mat=mat):
            supply = mat * act(e)
            p = supply.copy()
            for _ in range(150):
                new = supply + mat * float(g.wall_rgb[0]) * act(act(p))
                if np.max(abs(new - p)) < 1e-15:
                    return new, e + float(g.wall_rgb[0]) * act(new)
                p = new
            raise AssertionError("Independent discrete system did not settle")

        p0, w0 = fresh(e0)
        p1, w1 = fresh(e1)
        delta = p1 - p0
        strongloss = e0 - e1 > 0.0005
        assert np.min(delta[active]) > float(lower) and np.max(delta) < float(maximum)
        assert np.all((w1 - w0)[strongloss] < 0) and np.min((w1 - w0)[e0 == e1]) > 0
        if slot:
            assert np.min(delta[attached]) > 0
        print(
            "independent settled paper min/max, new face min, clip integral, wall min/max",
            delta[active].min(),
            delta[active].max(),
            delta[attached].min() if slot else None,
            delta[inside(crop)].sum() * step**2 if crop else None,
            (w1 - w0).min(),
            (w1 - w0).max(),
            flush=True,
        )


def verify():
    import resource

    import mpmath as mp

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .radial_hidden_paper import box
    from .slat_source_reuse import Static
    from .studio_lamp_certificate import rectangles, scene

    with mp.workdps(65), ctx.workprec(320):
        S, _, r, _ = fixture_geometry()
        st = Static.freeze(S.data)
        cells = tuple(
            tuple(world(p)[:2] for p in cell) for cell in st.polygons["cells"]
        )
        g = r.pair.coatings[1].geom
        h = g.gap
        rp, rw = g.paper_rgb[0], g.wall_rgb[0]
        q = rp * rw
        for a, b in ((23, 25), (-46, 24)):
            d0, d1 = scene(angle_degrees=a), scene(angle_degrees=b)
            earlier, l0 = timed(Shadow.prepare, d0)
            later, l1 = timed(Shadow.prepare, d1)
            f, geometry = timed(Published.prepare, cells, earlier, later)
            (low, upper), query = timed(f.supply, g.P, h, rw)
            assert low > 0 and sum(p.mass for p in f.definite_loss) > 0
            m = minimum_return(g.P, g.W, h)
            lower = real(rp) * low / (1 - real(q * m))
            limit = real(rp) * upper / (1 - real(q))
            lost = f.lost_threshold(rw)
            assert real(rw) * limit < lost
            print(
                "angle, gain at least, loss at least / at most, patch counts",
                a,
                b,
                float(sum(x.mass for x in f.gained)),
                float(sum(x.mass for x in f.definite_loss)),
                float(sum(x.mass for x in f.lost)),
                [
                    len(row)
                    for row in (f.gained, f.lost, f.possible_gain, f.definite_loss)
                ],
                flush=True,
            )
            print(
                "whole ordinary paper first and full bounds, minimum lost direct, contour, four polygons, bounds ms",
                float(real(rp) * low),
                float(lower),
                float(limit),
                float(lost),
                l0 + l1,
                geometry,
                query,
            )
            checks = [(None, 0, None, lower, limit)]
            # Choose an ordinary shape and crop only after the optical comparison was frozen.
            J = box(("-.81", "-.65"), ("2.07", "2.23"))
            clipbox = box(("-.79", "-.71"), ("2.10", "2.18"))
            H = r.H
            footprint = tuple(
                tuple(l + (v - l) * H / (H - h) for v in axis)
                for l, axis in zip(earlier.bulb.origin, J)
            )
            for data in (d0, d1):
                assert any(
                    v == "blocked"
                    for k, v in rectangles(data, footprint).items()
                    if k != "north-wall"
                )
            (jlo, jhi), post = timed(f.supply, J, h, rw)
            assert jlo > 0
            for gain in (Fr(".35"), Fr(".70")):
                # Both coplanar receiving faces see the same wall. Their union's
                # projected row mass is at most one even with independent gains.
                maximum = max(real(rp) * upper, real(gain) * jhi) / (
                    1 - real(max(rp, gain) * rw)
                )
                assert real(rw) * maximum < lost
                new_lower = real(gain) * jlo
                clip_lower = (
                    real(
                        (clipbox[0][1] - clipbox[0][0])
                        * (clipbox[1][1] - clipbox[1][0])
                    )
                    * new_lower
                )
                print(
                    "postselected gain, new face and clipped lower bounds, maximum returning wall change, check ms",
                    float(gain),
                    float(new_lower),
                    float(clip_lower),
                    float(real(rw) * maximum),
                    post,
                )
                checks.append((J, float(gain), clipbox, lower, maximum))
            sampled_check(a, b, g, checks[::2])
        print(
            "peak RSS with the independent reference", resource.getrusage(0).ru_maxrss
        )


if __name__ == "__main__":
    verify()
