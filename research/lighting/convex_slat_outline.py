"""Native rounded-box shadow from its supporting core edges and corner spheres."""

from itertools import pairwise, product
from math import gcd, isqrt


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def radical_sign(a, b, rad):
    """Exact sign of a+b sqrt(rad) for positive rational rad."""

    def sign(n):
        return (n > 0) - (n < 0)

    if not a or not b or sign(a) == sign(b):
        return sign(a) or sign(b)
    return sign(a) * sign(a * a - b * b * rad)


class UnsupportedSupportGeometry(ValueError):
    """A limiting or intersecting pose requires the general exact arrangement."""


def support_outline(leg, dom):
    o, end, d, h, r = leg
    if not min(h) > 0:
        raise UnsupportedSupportGeometry(
            "This core-edge construction requires all three positive core extents"
        )
    d0 = tuple(q[0] for q in d)
    du, dv = [tuple(q[k] - q[0] for q in d) for k in (1, 2)]
    normal = cross(du, dv)
    depth = dot(normal, d0)
    if depth < 0:
        normal = tuple(-x for x in normal)
        depth = -depth
    # The entire convex body lies strictly between the parallel planes of
    # the eye and chart; projecting the full silhouette is then sufficient.
    center = -dot(normal, o)
    extent = sum(abs(m) * v for m, v in zip(normal, h))
    margin = min(center, depth - center) - extent
    if margin <= 0 or margin**2 <= r * r * dot(normal, normal):
        raise UnsupportedSupportGeometry(
            "The fillet meets or extends outside the eye/chart slab"
        )
    vrow, wrow = cross(d0, du), cross(du, dv)
    left, right = dom["left"], dom["right"]
    bottom, top = dom["bottom"], dom["top"]
    events = dom["events"]
    curves = set()
    stops = {bottom, top}
    horizontal = set()
    counts = [0, 0, 0]  # supporting edges, active corners, finite-segment predicates
    vertices = set()

    def canonical(cf):
        g = gcd(*cf) * (1 if next(x for x in cf if x) > 0 else -1)
        return tuple(x // g for x in cf)

    def curve(C, axes):
        # The discriminant of distance to the indicated core vertex/edge.
        B = tuple(sum(C[k] * d[k][j] for k in axes) for j in range(3))
        A = tuple(sum(dom["mul"](d[k], d[k])[j] for k in axes) for j in range(6))
        D = sum(C[k] ** 2 for k in axes) - r * r
        cf = dom["cartesian"](tuple(x - D * y for x, y in zip(dom["mul"](B, B), A)))
        curves.add(canonical(cf))

    for free in range(3):
        a, b = (free + 1) % 3, (free + 2) % 3
        for sa, sb in product((-1, 1), repeat=2):
            qa, qb = sa * h[a] - o[a], sb * h[b] - o[b]
            q2 = qa * qa + qb * qb
            rad = q2 - r * r
            if rad <= 0:
                if not rad:
                    raise UnsupportedSupportGeometry(
                        "Observer tangent to a whole core-edge cylinder"
                    )
                continue
            for branch in (-1, 1):
                # q² n=-r q ± sqrt(q²-r²) (e_free × q).
                ca, cb = -r * qa, -r * qb
                ea, eb = -branch * qb, branch * qa
                signs = (sa * radical_sign(ca, ea, rad), sb * radical_sign(cb, eb, rad))
                if min(signs) < 0:
                    continue
                if not min(signs):
                    raise UnsupportedSupportGeometry(
                        "Face-on supporting contact needs its limiting chart"
                    )
                counts[0] += 1
                for sf in (-1, 1):
                    side = [0] * 3
                    side[a], side[b], side[free] = sa, sb, sf
                    vertices.add(tuple(side))
                    C = tuple(s * v - x for s, v, x in zip(side, h, o))
                    if sf == -1:
                        radical = isqrt(rad)
                        if radical**2 == rad:
                            na, nb = ca + radical * ea, cb + radical * eb
                            line = [na * x + nb * y for x, y in zip(d[a], d[b])]
                            curves.add(
                                canonical(
                                    (
                                        line[0],
                                        line[1] - line[0],
                                        line[2] - line[0],
                                        0,
                                        0,
                                        0,
                                    )
                                )
                            )
                        else:
                            # The two tangent lines are conjugate and distinct.
                            # Their norm is irreducible over the rationals.
                            curve(C, (a, b))
                    P = [q2 * x for x in C]
                    Q = [0] * 3
                    P[a] += r * ca
                    P[b] += r * cb
                    Q[a] = r * ea
                    Q[b] = r * eb
                    # The contact direction is P+sqrt(rad)Q. Retaining both
                    # conjugate ordinates only adds possible sweep events.
                    x, y = dot(vrow, P), dot(vrow, Q)
                    w, z = dot(wrow, P), dot(wrow, Q)
                    stops.update(
                        events(
                            (
                                x * x - rad * y * y,
                                -2 * x * w + 2 * rad * y * z,
                                w * w - rad * z * z,
                            )
                        )
                    )
    if not vertices:
        raise UnsupportedSupportGeometry(
            "An isolated cap requires the single-corner chart"
        )
    for side in vertices:
        curve(tuple(s * v - x for s, v, x in zip(side, h, o)), range(3))
    counts[1] = len(vertices)
    if canonical(left) in curves or canonical(right) in curves:
        raise UnsupportedSupportGeometry(
            "A supporting line coincides with the triangle edge"
        )
    curves.update((left, right))
    active = []
    for p in sorted(curves):
        c, b, a = dom["xpolys"](p)
        if not a and not any(b):
            horizontal.update(events(c))
            continue
        active.append(p)
        stops.update(
            events(dom["plus"](dom["times"](b, b), dom["scale"](c, 4 * a), -1))
            if a
            else events(b)
        )
        for bound in (left, right):
            if p != bound:
                stops.update(dom["crossing"](p, bound))
    stops.update(horizontal)
    result = []
    for lo, hi in pairwise(sorted(stops)):
        # A nonphysical extension can cross a true curve inside this band.
        # Choose a regular rational witness, without introducing its extension
        # crossing as a physical event.
        cap = hi
        while True:
            v = dom["separating"](lo, cap)
            end = dom["rational_root"](1 - v)
            cuts = {bottom: (left, 0), end: (right, 0)}
            regular = True
            for p in active:
                if p in (left, right):
                    continue
                for root, label in dom["section"](p, v):
                    if root < bottom or end < root:
                        continue
                    if root in cuts:
                        regular = False
                        break
                    cuts[root] = label
                if not regular:
                    break
            if regular:
                break
            cap = dom["rational_root"](v)
        spans = []
        for l, rgt in pairwise(sorted(cuts)):
            counts[2] += 1
            if not dom["blocked"](leg, dom["separating"](l, rgt), v):
                if spans and spans[-1][1] == cuts[l]:
                    spans[-1] = (spans[-1][0], cuts[rgt])
                else:
                    spans.append((cuts[l], cuts[rgt]))
        if result and result[-1][2] == spans:
            result[-1] = (result[-1][0], hi, spans)
        else:
            result.append((lo, hi, spans))
    return result, horizontal, tuple(counts)


def verify():
    import tracemalloc
    from contextlib import redirect_stdout
    from io import StringIO
    from time import perf_counter_ns

    from .native_wall_outline import aperture, arrangement, compact_edges

    for shift in (0, 0.02, -0.02):
        data = arrangement["native_aperture"](shift)
        start = perf_counter_ns()
        direct = aperture(data)
        fast = perf_counter_ns()
        general = aperture(data, None)
        slow = perf_counter_ns()
        assert direct == general  # Exact root identities, not evaluated coordinates.
        print(
            "lamp shift / complete clipped bands / direct vs general ms",
            shift,
            len(direct[1]),
            (fast - start) / 1e6,
            (slow - fast) / 1e6,
        )
    # Independent measurement of warm allocations including algebraic curve construction.
    data = arrangement["native_aperture"](0.013)
    tracemalloc.start()
    with redirect_stdout(StringIO()):
        edges = compact_edges(data)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("new pose / segments / peak traced bytes", len(edges), peak)


if __name__ == "__main__":
    verify()
