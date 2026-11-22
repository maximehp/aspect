"""Postselected polygon shadows that intersect a real rounded studio silhouette."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import lcm

import mpmath as mp
import numpy as np
from flint import ctx

from .clipped_lamp_moments import LampMoments
from .convex_lamp_moments import ConvexLamp, straight
from .convex_slat_outline import cross, dot
from .disk_return_moments import val
from .native_angular_strength import timed
from .native_wall_outline import aperture, compact_edges, dom
from .ordinary_bulb_wall_patch import Coating, Frozen, solid
from .planar_gap_exchange import sides
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, mids
from .shadowed_matte_port import Native, Region
from .studio_lamp_certificate import rectangles, scene
from .two_ordinary_bulb_patches import Core, Pair


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b))


def clear_pyramid(leg, uv):
    """Exact separation of a convex lamp pyramid from a core box plus a Euclidean ball."""
    o, _, directions, h, r = leg
    tips = [
        tuple(
            x + row[0] + u * (row[1] - row[0]) + v * (row[2] - row[0])
            for x, row in zip(o, directions)
        )
        for u, v in uv
    ]
    scale = lcm(*(x.denominator for p in tips for x in p))
    tips = [tuple(int(x * scale) for x in p) for p in tips]
    eye = tuple(int(x * scale) for x in o)
    h = tuple(int(x * scale) for x in h)
    r = int(scale * r)
    vertices = [eye, *tips]
    axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))

    def separates(n):
        if not any(n):
            return False
        t = sum(abs(a) * b for a, b in zip(n, h))
        values = [dot(n, p) for p in vertices]
        gap = max(min(values) - t, -max(values) - t)
        return gap > 0 and gap * gap > r * r * dot(n, n)

    if any(separates(n) for n in axes):
        return True
    rays = [difference(p, eye) for p in tips]
    edges = rays + [difference(q, p) for p, q in sides(tips)]
    if any(separates(cross(a, b)) for a, b in sides(rays)):
        return True
    if separates(cross(difference(tips[1], tips[0]), difference(tips[-1], tips[0]))):
        return True
    if any(separates(cross(a, e)) for a, e in product(axes, edges)):
        return True
    corners = tuple(product(*[(-a, a) for a in h]))
    for p, q in product(vertices, corners):
        d = difference(p, q)
        if separates(d):
            return True
        for e in (*axes, *edges):
            d2, t = dot(e, e), dot(e, d)
            if separates(tuple(d2 * x - t * y for x, y in zip(d, e))):
                return True
    return False


@dataclass(frozen=True)
class Source:
    chart: ConvexLamp
    bulb: object
    data: dict

    def coverage(self, poly):
        bounds = tuple((min(x), max(x)) for x in zip(*poly))
        states = rectangles(self.data, bounds)
        planar = [
            states[s["id"]] for s in self.data["sheets"] if s["id"] != "north-wall"
        ]
        if "blocked" in planar:
            return "dark"
        uv = [
            tuple((x - o) / s for x, o, s in zip(p, self.bulb.origin, self.bulb.scales))
            for p in poly
        ]
        clear = True
        for leg in self.bulb.legs:
            if all(dom["blocked"](leg, *p) for p in uv):
                return "dark"
            if not clear_pyramid(leg, uv):
                clear = False
        return "clear" if clear and all(v == "clear" for v in planar) else "clip"

    def moments(self, poly):
        state = self.coverage(poly)
        if state == "dark":
            return (0,) * 6
        if state == "clear":
            p = [
                mp.mpc(*[val(a - b) for a, b in zip(v, self.chart.lamp)]) for v in poly
            ]
            if sum((a.conjugate() * b).imag for a, b in sides(p)) < 0:
                p.reverse()
            return tuple(
                map(sum, zip(*(straight(a, b, self.chart.H) for a, b in sides(p))))
            )
        return self.chart.moments(poly)


def verify():
    import resource

    data = scene()
    with mp.workdps(55), ctx.workprec(270):
        geom = arrangement["native_aperture"]()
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
        chart, ct = timed(ConvexLamp.freeze, L)
        S = Source(chart, old.bulb, data)
        w = box(("-2.490", "-2.470"), ("1.314", "1.354"))
        H = old.bulb.position[2] - old.bulb.wall_z
        ratio = (H - old.geom.gap) / H

        def back(p):
            return tuple(l + ratio * (x - l) for x, l in zip(p, old.bulb.position))

        D = tuple(
            tuple(l + ratio * (k - l) for k in row)
            for l, row in zip(old.bulb.position, w)
        )
        R = box(("-.609", "-.580"), ("1.325", "1.350"))
        r, gt = timed(Region.compile, pair, L, data, slot=D, receiver=R, clipped_lamp=S)
        q = mids(R)
        rates = [30.0, 0.0]
        F, ft = timed(Native.freeze, r, Core.update(Frozen.compile(old, 0), pair))
        print(
            "regional geometric/Gram extension ms, quadratic-chart ms, C, source profile",
            gt,
            ft,
            ct,
            r.C,
            r.actions[2],
            flush=True,
        )
        shapes = []
        for y, label in (
            ("1.320", "dark"),
            ("1.335", "clip"),
            ("1.340", "clip"),
            ("1.348", "clear"),
        ):
            pg = tuple(
                (Fr("-2.48") + Fr(u), Fr(y) + Fr(v))
                for u, v in (("-.004", "-.002"), (".004", "-.001"), (".001", ".003"))
            )
            shapes.append(pg)
            assert S.coverage(pg) == label, (y, S.coverage(pg))
            N, tm = timed(F.attach, tuple(map(back, pg)))
            total = float(solid(pg, old.bulb.position, H))
            if label == "dark":
                assert N.omega == 0
            elif label == "clear":
                assert np.isclose(N.omega, total, rtol=2e-14)
            else:
                assert 0 < N.omega < total
                # A strictly lit and a strictly dark interior pencil witness both sides.
                samples = [
                    tuple(
                        sum(a * k for a, k in zip(z, (i, j, 12 - i - j))) / 12
                        for z in zip(*pg)
                    )
                    for i in range(1, 11)
                    for j in range(1, 12 - i)
                ]
                states = {old.bulb.lit(w) for w in samples}
                if y == "1.335":
                    assert states == {True, False}
            for gain in (0.0, 0.35, 0.73):
                s = N.settle(rates, gain, 0.0)
                force = F.old.rw * r.actions @ rates
                force[2] -= F.old.rw * r.C * N.omega * rates[0]
                G = np.vstack((F.old.old.albedo * F.G, gain * N.G))
                V = np.hstack((np.eye(3), np.eye(3)))
                direct = np.linalg.solve(np.eye(6) - (G * F.alpha) @ V, G @ force)
                assert np.allclose(V @ direct, s.mass, rtol=4e-14)
                if gain == 0.73:
                    newcenter = tuple(sum(a) / 3 for a in zip(*N.poly))
                    clip = tuple((min(a), max(a) - Fr(".001")) for a in zip(*N.poly))
                    print(
                        "pose, coverage, fraction, shadow change, return, net, new/clip, mounting ms",
                        y,
                        label,
                        N.omega / total,
                        F.old.old.albedo * r.g(q) @ s.dark,
                        F.old.old.albedo * r.g(q) @ (F.response @ s.n),
                        s.point(q, True),
                        s.point(newcenter),
                        s.region(clip, True),
                        tm,
                        flush=True,
                    )
        # The slice intersects the exposed genuinely curved arc: replacing it by its
        # chord changes the lamp action even with its true endpoints held fixed.
        edge = next(e for e in L.edges if e.curve)
        from dataclasses import replace

        from .clipped_lamp_moments import Edge, line_flux

        a, b = edge.point(0), edge.point(1)
        chord = Edge((a, b - a), (1,), None, edge.H, line_flux(a, b, edge.H))
        flat = replace(L, edges=tuple(chord if e is edge else e for e in L.edges))
        witness = shapes[1]
        original = S.moments(witness)[0]
        false = ConvexLamp.freeze(flat).moments(witness)[0]
        assert abs(original - false) > mp.mpf("1e-10")
        print(
            "curved/chord-only solid angle difference",
            float(original - false),
            "peak RSS",
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
