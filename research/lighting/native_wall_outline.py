"""Compile the planar union and convex native slat shadow in a common wall chart."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise
from math import gcd, lcm
from time import perf_counter

import mpmath as mp
from flint import arb_poly, ctx

from .conic_solid_angle import solid_angle
from .convex_slat_outline import UnsupportedSupportGeometry, support_outline
from .cosine_lamp_native_patch import arrangement, midpoint

__all__ = ["aperture", "compact_edges", "solid_angle"]

dom = arrangement["DOMAIN"]
conic = arrangement["CONIC"]


def integer_point(p):
    den = lcm(*(a.denominator for a in p))
    return [int(a * den) for a in p] + [den]


def world(v):
    return tuple(F(int(a), int(v[3])) for a in v[:3])


def line(p, q):
    a, b = p
    c, d = q
    h = (b * c - a * d, d - b, a - c)
    den = lcm(*(k.denominator for k in h))
    z = [int(k * den) for k in h]
    g = gcd(*z) * (1 if next(k for k in z if k) > 0 else -1)
    return tuple(k // g for k in z) + (0, 0, 0)


def aperture(data=None, outline=support_outline, *, target=None):
    if data is None:
        data = arrangement["native_aperture"]()
    row = data["row"]
    polys = [tuple(map(world, pg)) for pg in row["cells"]] + [
        tuple(map(world, cell["poly"])) for cell in row["curvedCells"]
    ]
    if target is None:
        cuts = {
            (c["owner"], tuple(c["eye"]))
            for cell in row["curvedCells"]
            for c in cell["cuts"]
        }
        if len(cuts) != 1:
            raise ValueError("This common-chart fixture expects a single convex shadow")
        target = next(iter(cuts))
    x0 = min(p[0] for pg in polys for p in pg)
    y0 = min(p[1] for pg in polys for p in pg)
    dx = max(p[0] for pg in polys for p in pg) - x0
    dy = max(p[1] for pg in polys for p in pg) - y0
    origin = (x0 - dx / 8, y0 - dy / 8, polys[0][0][2])
    tri = (
        origin,
        (origin[0] + 3 * dx, origin[1], origin[2]),
        (origin[0], origin[1] + 3 * dy, origin[2]),
    )
    polys = [
        tuple(
            ((p[0] - origin[0]) / (3 * dx), (p[1] - origin[1]) / (3 * dy)) for p in pg
        )
        for pg in polys
    ]
    leg = dom["make_leg"](
        data["solids"][target[0]], target[1], [integer_point(p) for p in tri]
    )
    start = perf_counter()
    if outline is not None:
        try:
            vis, horizontal, counts = outline(leg, dom)
            print("active supports / corners / geometric sign cells", counts)
        except UnsupportedSupportGeometry:
            outline = None
    if outline is None:
        vis, _ = dom["aperture"]([leg])
        horizontal = set()
        raw, _ = dom["boundaries"](leg)
        for p in raw:
            for v in dom["components"](p):
                const, b, a = dom["xpolys"](v)
                if not a and not any(b):
                    horizontal.update(dom["events"](const))
    print(
        "full convex silhouette bands / s",
        len(vis),
        round(perf_counter() - start, 4),
        flush=True,
    )
    endpoints = {dom["bottom"], dom["top"]}
    pg_edges = []
    for pg in polys:
        edges = []
        for p, q in zip(pg, pg[1:] + pg[:1]):
            if p == q:
                continue
            endpoints.add(dom["rational_root"](p[1]))
            if p[1] == q[1]:
                horizontal.add(dom["rational_root"](p[1]))
            else:
                edges.append((min(p[1], q[1]), max(p[1], q[1]), (line(p, q), 0)))
        pg_edges.append(edges)
    all_lines = {label[0] for pg in pg_edges for _, _, label in pg}
    for lo, hi, spans in vis:
        endpoints.update((lo, hi))
        for l, r in spans:
            for cf in (l[0], r[0]):
                for edge in all_lines:
                    if edge != cf:
                        endpoints.update(
                            z for z in dom["crossing"](edge, cf) if lo < z < hi
                        )
    sections = []
    for lo, hi in pairwise(sorted(endpoints)):
        sample = dom["separating"](lo, hi)
        v = dom["rational_root"](sample)

        def section(label, sample=sample):
            return next(
                root
                for root, branch in dom["section"](label[0], sample)
                if branch == label
            )

        ranges = []
        for pg in pg_edges:
            active = sorted((section(k), k) for a, b, k in pg if a < sample < b)
            if active:
                assert len(active) == 2
                ranges.append(tuple(active))
        merged = []
        for l, r in sorted(ranges):
            if merged and not merged[-1][1][0] < l[0]:
                a, b = merged[-1]
                merged[-1] = (a, max(b, r))
            else:
                merged.append((l, r))
        vsp = next(spans for a, b, spans in vis if a < v < b)
        clipped = []
        for a, b in merged:
            for l, r in vsp:
                lo_edge, hi_edge = max(a, (section(l), l)), min(b, (section(r), r))
                if lo_edge[0] < hi_edge[0]:
                    clipped.append((lo_edge[1], hi_edge[1]))
        if sections and sections[-1][2] == clipped:
            sections[-1] = (sections[-1][0], hi, clipped)
        else:
            sections.append((lo, hi, clipped))
    return tri, sections, horizontal


def compact_edges(data=None, outline=support_outline, *, prepared=None):
    tri, sections, horizontal = (
        aperture(data, outline) if prepared is None else prepared
    )
    runs = defaultdict(list)
    horiz = []

    # Genuine horizontal segments can occur only on the lines certified above.
    # All other artificial horizontal cuts cancel as oriented measures.
    def section_value(branch, a, b, at):
        U, _, W, _ = conic["segment"](branch, a, b)
        return U(at) / W(at)

    for lo, hi, spans in sections:
        if not spans:
            continue
        a, b = map(conic["point"], (lo, hi))
        for l, r in spans:
            for branch, sign in ((l, -1), (r, 1)):
                lst = runs[branch, sign]
                if lst and lst[-1][1] == lo:
                    lst[-1] = (lst[-1][0], hi)
                else:
                    lst.append((lo, hi))
            for stop, at, sgn in ((lo, -1, 1), (hi, 1, -1)):
                if stop in horizontal:
                    beg, end = section_value(l, a, b, at), section_value(r, a, b, at)
                    level = a if at == -1 else b
                    horiz.append((beg, end, level, sgn))
    cv = conic["ball"]

    def pos(u, v):
        return mp.mpc(
            *(
                midpoint(
                    cv(tri[0][k])
                    + u * cv(tri[1][k] - tri[0][k])
                    + v * cv(tri[2][k] - tri[0][k])
                )
                for k in (0, 1)
            )
        )

    result = []
    for beg, end, level, sgn in horiz:
        a, b = pos(beg, level), pos(end, level)
        if sgn < 0:
            a, b = b, a
        if a != b:
            result.append(((a, b - a), (mp.mpf(1),)))
    for (branch, sign), pieces in runs.items():
        for lo, hi in pieces:
            U, V, W, straight = conic["segment"](
                branch, conic["point"](lo), conic["point"](hi)
            )
            if straight:
                points = tuple(pos(U(v) / W(v), V(v) / W(v)) for v in (-sign, sign))
                result.append(((points[0], points[1] - points[0]), (mp.mpf(1),)))
            else:
                v = arb_poly([-sign, 2 * sign])
                P = [
                    (
                        cv(tri[0][k]) * W
                        + cv(tri[1][k] - tri[0][k]) * U
                        + cv(tri[2][k] - tri[0][k]) * V
                    )(v)
                    for k in (0, 1)
                ]
                Q = W(v)
                result.append(
                    (
                        tuple(
                            mp.mpc(midpoint(P[0][i]), midpoint(P[1][i]))
                            for i in range(max(map(len, P)))
                        ),
                        tuple(midpoint(z) for z in Q.coeffs()),
                    )
                )
    return tuple(result)


def verify():
    from .cosine_lamp_native_patch import native_edges, two
    from .disk_return_moments import val
    from .native_wall_quadratic import Pair
    from .studio_lamp_certificate import scene

    data = scene()
    p = Pair.compile(data)
    wall = next(s for s in data["sheets"] if s["id"] == "north-wall")
    first = tuple(map(val, (*data["lamp"][:2], data["lamp"][2] - wall["center"][2])))
    ss = ((F(1, 4), F(194, 100)), (F(-636, 1000), F(1988, 1000)))
    start = perf_counter()
    edges = compact_edges()
    print(
        "compact total / curved / geometry s",
        len(edges),
        sum(len(w) > 1 for _, w in edges),
        perf_counter() - start,
        flush=True,
    )
    old = native_edges()
    for m in (1, 2):
        for pos in ss:
            second = tuple(map(val, (*pos, p.gap)))

            def f(curves, second=second, m=m):
                return two(
                    first,
                    second,
                    (0, 0, -1),
                    (0, 0, -1),
                    [],
                    arcs=curves,
                    source_profile=(m, {(0, 0): 1}),
                    signed_chain=True,
                )

            start = perf_counter()
            v = f(edges)
            t = perf_counter() - start
            ref = f(old)
            print(
                m,
                pos,
                "equivalence / compact query s",
                mp.nstr(v - ref, 8),
                round(t, 4),
                flush=True,
            )
            assert abs(v - ref) < mp.mpf("1e-32")


if __name__ == "__main__":
    with ctx.workprec(220), mp.workdps(45):
        verify()
