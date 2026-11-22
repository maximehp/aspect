"""Discover separated rectangular star blocks from certified oriented products.

All coordinates are exact authored rationals. A chart is admissible only if the
actual support polygons are rectangles in it. Other rows remain external inputs.
"""

from fractions import Fraction as Q
from itertools import product
from math import isqrt


def points(vertices):
    return [tuple(Q(int(x), int(p[3])) for x in p[:3]) for p in vertices]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def unit(v):
    h = dot(v, v)
    if not h:
        raise ValueError("Degenerate chart")
    d = Q(isqrt(h.numerator), isqrt(h.denominator))
    if d * d != h:
        raise ValueError("Chart requires an algebraic unit frame")
    return tuple(x / d for x in v)


def coordinate(p, frame):
    return [dot(row, list(map(Q, p))) for row in frame]


def bounds(P):
    limits = [(min(c), max(c)) for c in zip(*P)]
    if len(P) != 4 or set(map(tuple, P)) != set(product(*(set(t) for t in limits))):
        raise ValueError("Physical aperture is not a rectangle in this chart")
    if sum(a == b for a, b in limits) != 1:
        raise ValueError("Degenerate physical rectangle")
    return limits


def frame_of(t):
    p = points(t["vertices"])
    e, f = [tuple(a - b for a, b in zip(p[k], p[0])) for k in (1, 3)]
    n = unit(cross(e, f))
    if dot(n, map(Q, t["normal"])) < 0:
        n = tuple(-v for v in n)
    # Prefer the increasing world coordinate for an axial face. Otherwise use
    # its authored first edge. Either choice must pass the same rectangle proof.
    axial = next((i for i, v in enumerate(n) if abs(v) == 1), None)
    u = (
        tuple(Q(int(i == (axial + 1) % 3)) for i in range(3))
        if axial is not None
        else unit(e)
    )
    return (n, u, cross(n, u))


def transform(t, frame):
    p = [coordinate(v, frame) for v in points(t["vertices"])]
    rect = bounds(p)
    n = coordinate(frame_of(t)[0], frame)
    if sum(bool(v) for v in n) != 1:
        raise ValueError("Oblique member in this chart")
    return dict(
        t,
        rect=rect,
        normal=n,
        worldCenter=t["center"],
        center=coordinate(t["center"], frame),
    )


def candidates(graph):
    traces = graph["traces"]
    incoming = {}
    for t in traces:
        if t["lamp"] == "unclassified":
            continue
        for row in t["rows"]:
            if row["status"] == "fixed physical aperture":
                incoming.setdefault((row["source"], row["side"]), []).append((t, row))
    blocks = []
    for raw in traces:
        # A polynomial source on the hub is an external drive until its moments
        # have been evaluated. No coefficient may be discarded.
        if raw["lamp"] == "unclassified" or raw["emission"]:
            continue
        try:
            frame = frame_of(raw)
            hub = transform(raw, frame)
        except ValueError:
            continue
        key = raw["receiver"], raw["side"]
        eligible = []
        for t, port in incoming.get(key, []):
            try:
                leaf = transform(t, frame)
                aperture = bounds(
                    [coordinate(v, frame) for v in points(port["vertices"])]
                )
            except ValueError:
                continue
            if leaf["rect"][0][0] <= hub["rect"][0][0] or aperture[0] != hub["rect"][0]:
                continue
            eligible.append(dict(leaf, aperture=aperture))

        # Conservative independent set. Ambiguous rows cannot erase an edge.
        def possible(s, t):
            r = next(row for row in s["rows"] if row["source"] == t["receiver"])
            return r["status"] != "zero" and r.get("side", t["side"]) == t["side"]

        def geometry(t):
            return (t["rect"], t["normal"])

        leaves = []
        for s in sorted(eligible, key=geometry):
            if all(not possible(s, t) and not possible(t, s) for t in leaves):
                leaves.append(s)
        if leaves:
            blocks.append((hub, leaves, frame))
    return sorted(blocks, key=lambda b: (-len(b[1]), b[0]["rect"], b[2]))


def scale_for(center, rectangles):
    # For fixed lateral centre the worst inverse radial margin occurs at a
    # vertex: (s²+|p|²)/p_normal is convex in the positive half-space.
    # Minimize its maximum over the single chart scale s.
    curves = set()
    for box in rectangles:
        for v in product(*(set(r) for r in box)):
            a, y, z = [x - c for x, c in zip(v, center)]
            curves.add((1 / a, (a * a + y * y + z * z) / a))
    curves = list(curves)
    options = {b / a for a, b in curves}
    for i, (a, b) in enumerate(curves):
        options.update(
            (d - b) / (a - c) for c, d in curves[:i] if a != c and (d - b) / (a - c) > 0
        )
    h = min(options, key=lambda t: max(a * t + b for a, b in curves) ** 2 / t)
    # Relative rational rounding here only chooses the coordinate scale.
    step = Q(2) ** ((h.numerator.bit_length() - h.denominator.bit_length()) // 2 - 28)
    q = h / step**2
    return step * max(1, isqrt(q.numerator // q.denominator))


def capture(center, rectangles):
    gap = min(r[0][0] for r in rectangles) - center[0]
    widths = [
        max(r[k][1] for r in rectangles) - min(r[k][0] for r in rectangles)
        for k in (1, 2)
    ]
    # Outside the lateral band all admitted directions have one sign. Inside,
    # integrate the cosine slope density over width H/gap. The rational bound
    # 1/2 applies whenever H²/(4gap²+H²) <= 1/4.
    w = min(widths)
    return Q(1, 2) if 3 * w * w <= 4 * gap * gap else Q(1)
