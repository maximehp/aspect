"""Physical three-plane benchmark. Run as research.lighting.three_plane_feedback."""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product

import sympy as sp

from .finite_rank_planes import plane_exchange, rational_rank, rectangular_plane
from .plane_network import Network
from .surface_geometry import Rectangle, u, v, x, y

Q = sp.Rational
axes = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))
bounds = (sp.S.One, Q(5, 4))


@dataclass(frozen=True)
class Coating:
    """Passive reciprocal sheet outside a Lambertian face. Black backing and exterior."""

    strength: object = sp.sqrt(sp.pi) / 16
    extra_lobe: bool = False
    lobe_gains: tuple = (1, 1)
    depth_ripple: tuple = (0, 0)

    def branch(self, face, other):
        # Classify the actual directions of the entire product using affine extrema.
        d = other.chart.at(u, v) - face.chart.position
        corners = [
            {x: a, y: b, u: c, v: e} for (a, b), (c, e) in product(face.polygon, other.polygon)
        ]

        def extent(expr):
            z = [expr.xreplace(p) for p in corners]
            return min(z), max(z)

        def abs_bounds(expr):
            lo, hi = extent(expr)
            return (0 if lo <= 0 <= hi else min(abs(lo), abs(hi))), max(abs(lo), abs(hi))

        normal = sp.expand(d.dot(face.normal))
        nmin, nmax = extent(normal)
        if nmin <= 0:
            raise ValueError("Coating needs a certified facing product")
        slopes = [sp.expand(d.dot(a)) for a in (face.axis_x, face.axis_y)]
        ab = [abs_bounds(s) for s in slopes]
        if 2 * max(z[1] for z in ab) < nmin:
            return sp.S.One
        for i in (0, 1):
            lower = ab[i][0]
            if lower > ab[1 - i][1] and 2 * lower >= nmax:
                break
        else:
            raise ValueError("Split the angular material switches on this chart product")
        local = (x, y)[i]
        lobe_gain = self.lobe_gains[i]
        if not 0 <= lobe_gain <= 1:
            raise ValueError("A passive lobe gain must lie in [0,1]")
        upper = (face.x_bounds, face.y_bounds)[i][1]
        if min(face.x_bounds + face.y_bounds) <= 0:
            raise ValueError("The pattern uses positive material coordinates")
        w = 1 + x * y / 8
        # The authored raw transmission is clipped to [0,1] outside this branch.
        distance_bound = sum(abs_bounds(z)[1] ** 2 for z in d)
        cap = (
            self.strength
            * (1 + face.x_bounds[1] * face.y_bounds[1] / 8)
            * upper
            * distance_bound
            / nmin**2
        )
        extra = sp.S.One
        if self.extra_lobe:
            sign = sp.sign(extent(slopes[i])[0])
            extra = (1 + local * normal / (sign * slopes[i])) / 4
            cap *= (1 + upper * nmax / lower) / 4
        if self.depth_ripple[i]:
            epsilon = self.depth_ripple[i]
            if abs(epsilon) > 1:
                raise ValueError("The modulated lobe must be nonnegative")
            sign = sp.sign(extent(slopes[i])[0])
            depth = sp.cancel(local * normal / (sign * slopes[i]))
            normalized = 8 * (depth - 1) - 1
            if sp.Poly(normalized, x, y, u, v).total_degree() > 1:
                raise ValueError("This branch needs a rational depth-range certificate")
            low, high = extent(normalized)
            if low < -1 or high > 1:
                raise ValueError("The depth modulation crosses a clipped branch")
            # In the authored material, the depth coordinate is clamped to
            # [-1,1]. |P3|<=1 there, so the multiplier is passive on all rays.
            extra *= (1 + epsilon * sp.legendre(3, normalized)) / 2
        if cap >= 1:
            raise ValueError("The unclipped transmission needs a sharper passivity certificate")
        return self.strength * w * local * d.dot(d) * extra * lobe_gain / normal**2


def vertices(rect):
    return tuple(rect.chart.at(a, b) for a, b in rect.polygon)


def box(rect):
    return tuple((min(z), max(z)) for z in zip(*vertices(rect)))


def candidate(a, b, screen):
    ends = zip(box(a), box(b), box(screen))
    return all(max(p[1], q[1]) >= s[0] and min(p[0], q[0]) <= s[1] for p, q, s in ends)


class UnclassifiedVisibility(ValueError):
    """A varying chord mask needs a visibility construction beyond a constant cell."""


def screen_status(a, b, screen):
    # h*s(B)-k*s(A) and h-k are multi-affine. With fixed depth order it
    # suffices to certify each sign over the sixteen corner pairs.
    aa, bb = vertices(a), vertices(b)

    def heights(points):
        return [screen.normal.dot(p - screen.origin) for p in points]

    h, k = heights(aa), heights(bb)
    if (min(h) >= 0 and min(k) >= 0 and max(min(h), min(k)) > 0) or (
        max(h) <= 0 and max(k) <= 0 and min(max(h), max(k)) < 0
    ):
        return "clear"
    if max(k) < 0 < min(h) or max(h) < 0 < min(k):
        ranges = []
        for p, hp in zip(aa, h):
            for q, kq in zip(bb, k):
                hit = (hp * q - kq * p) / (hp - kq)
                ranges.append(screen.sides(*screen.coordinates(hit)))
        sides = tuple(zip(*ranges))
        if all(min(side) >= 0 for side in sides):
            return "blocked"
        if any(max(side) < 0 for side in sides):
            return "clear"
    raise UnclassifiedVisibility("No constant visibility certificate for this blocker")


def optical_edge(faces, coats, i, j, screens, counts):
    counts["edge checks"] += 1
    a, b = faces[i].geometry, faces[j].geometry
    d = b.chart.at(u, v) - a.chart.position
    pairs = [{x: s, y: t, u: p, v: q} for (s, t), (p, q) in product(a.polygon, b.polygon)]
    if any(
        max(sp.expand(c).xreplace(p) for p in pairs) <= 0
        for c in (a.normal.dot(d), -b.normal.dot(d))
    ):
        return rational_rank(0)
    others = [f.geometry for k, f in enumerate(faces) if k not in (i, j)]
    for screen in (*others, *screens):
        if candidate(a, b, screen):
            counts["screen certificates"] += 1
            if screen_status(a, b, screen) == "blocked":
                return rational_rank(0)
    s = coats[i].branch(a, b)
    t = coats[j].branch(b, a).xreplace({x: u, y: v, u: x, v: y})
    counts["rank tests"] += 1
    return plane_exchange(a, b, sp.factor(s * t))


def scene(attach=False):
    faces = tuple(
        rectangular_plane(bounds, bounds, e, r, axis_x=axes[(i + 1) % 3], axis_y=axes[(i + 2) % 3])
        for i, (e, r) in enumerate([(1 + (x - 1) * (y - 1), Q(2, 5)), (0, Q(1, 2)), (0, Q(3, 5))])
    )
    coats = (Coating(),) * 3
    if attach:
        faces += (
            rectangular_plane(
                (Q(13, 8), Q(27, 16)), bounds, 0, Q(7, 10), axis_x=axes[1], axis_y=axes[2]
            ),
        )
        coats += (Coating(extra_lobe=True),)
    return faces, coats


def shutter(closed):
    return Rectangle(
        (Q(1, 2), 0, 0), axes[1], axes[2], (Q(1, 3), Q(5, 6)) if closed else (3, Q(7, 2)), bounds
    )


def geometry(faces, coats, screens, counts):
    return {
        (i, j): optical_edge(faces, coats, i, j, screens, counts)
        for i, j in combinations(range(len(faces)), 2)
    }


def fresh(faces, coats, screens):
    counts = Counter()
    laws = geometry(faces, coats, screens, counts)
    net = Network.compile(len(faces), laws)
    grams = [net.gram(i, f) for i, f in enumerate(faces)]
    response = net.response(grams)
    moments = [net.moments(i, f, f.emission) for i, f in enumerate(faces)]
    return net, net.fields(faces, response, moments)


def check_balances(faces, coats, fields, blocked=()):
    # Independent substitution in the unfactored physical area law on both
    # ends of every chord. Rebuild visibility from the caller's certified graph.
    subst = {x: u, y: v, u: x, v: y}
    for i, face in enumerate(faces):
        incoming = 0
        for j, source in enumerate(faces):
            if j == i or tuple(sorted((i, j))) in blocked:
                continue
            a, b = face.geometry, source.geometry
            d = b.chart.at(u, v) - a.chart.position
            ca, cb = a.normal.dot(d), -b.normal.dot(d)
            if ca == 0 or cb == 0:
                continue
            t = coats[i].branch(a, b) * coats[j].branch(b, a).xreplace(subst)
            density = sp.cancel(t * ca * cb / (sp.pi * d.dot(d) ** 2))
            # Integrate in the source's local variables, keeping receiver
            # coordinates free. No fitted coefficients or optical edge factors.
            incoming += source.integrate(density.xreplace(subst) * fields[j]).xreplace({u: x, v: y})
        assert sp.cancel(fields[i] - face.emission - face.reflectance * incoming) == 0


if __name__ == "__main__":
    for attached in (False, True):
        faces, coats = scene(attached)
        for closed in (False, True):
            if attached and closed:
                # On the B--D edge the shutter boundary moves in the source.
                try:
                    optical_edge(faces, coats, 1, 3, [shutter(True)], Counter())
                except UnclassifiedVisibility:
                    upper = Q(5, 6) * x / (x - Q(1, 2))
                    assert upper.subs(x, 1) == Q(5, 3) and upper.subs(x, Q(39, 38)) == Q(13, 8)
                    assert sp.cancel(upper.diff(x) * (x - Q(1, 2)) ** 2) == -Q(5, 12)
                    print("Closed shutter and attachment: continuously moving source boundary")
                    continue
                raise AssertionError("A partial shadow was accepted as a constant edge")
            net, fields = fresh(faces, coats, (shutter(closed),))
            print(attached, closed, tuple(map(len, net.basis)), net.columns.cols, flush=True)
            check_balances(faces, coats, fields, [(0, 1)] if closed else [])
