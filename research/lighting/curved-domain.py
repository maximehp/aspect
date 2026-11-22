"""Algebraic boundaries of the joint finite lamp and receiver aperture.

A material boundary can occur at the source endpoint or at an interior
stationary point of squared distance to the native core. All coefficients
below are exact on the source triangle. Bernstein signs remove only events
that cannot occur anywhere in its relative interior.
"""

from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm

one = (1, 1, 1)
zero = (0,) * 6
pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(a, n):
    return tuple(x * n for x in a)


def mul(a, b):
    return tuple(a[i] * b[j] + (a[j] * b[i] if i != j else 0) for i, j in pairs)


def cartesian(p):
    a, b, c, d, e, f = p  # weights (1-u-v, u, v)
    return (a, d - 2 * a, e - 2 * a, a + b - d, 2 * a - d - e + f, a + c - e)


def make_leg(s, eye, tri):
    rows = [tuple(map(int, row)) for row in s["rows"]]

    def local(p):
        p = tuple(map(int, p))
        return tuple(Q(sum(a * b for a, b in zip(row, p)), p[3]) for row in rows)

    e, *vertices = map(local, [eye, *tri])
    w = lcm(*(x.denominator for p in [e, *vertices] for x in p))
    o = tuple(int(x * w) for x in e)
    end = [tuple(int(p[k] * w) for p in vertices) for k in range(3)]
    d = [add(v, scale(one, -x)) for v, x in zip(end, o)]
    core = tuple(int(c) * w for c in s["core"])
    r = int(s["radius"]) * w
    return o, end, d, core, r


def boundaries(leg):
    o, end, d, h, r = leg
    if sum(max(0, abs(x) - c) ** 2 for x, c in zip(o, h)) <= r * r:
        raise ValueError("Observer on or inside another material")
    curves = set()
    singular = False

    def keep(p):
        nonlocal singular
        if not any(p):
            singular = True
        elif min(p) < 0 < max(p):
            p = cartesian(p)
            g = gcd(*p) * (1 if next(x for x in p if x) > 0 else -1)
            curves.add(tuple(x // g for x in p))

    for f in product(*[(-1, 0, 1) if c else (1,) for c in h]):
        fixed = [k for k in range(3) if f[k]]
        if not fixed:
            continue
        # The minimizing point has the indicated closest feature of the core.
        # A collapsed core extent does not constrain which side the point is on.
        slabs = []
        for k, c in enumerate(h):
            if not c:
                continue
            for a in [f[k]] if f[k] else [-1, 1]:
                s = a if f[k] else -a
                offset = -c if f[k] else c
                slabs.append((s * o[k] + offset, scale(d[k], s)))
        if any(max(v, max(add(scale(one, v), delta))) < 0 for v, delta in slabs):
            continue
        A = B = zero
        C = -r * r
        for k in fixed:
            e = o[k] - f[k] * h[k]
            A = add(A, mul(d[k], d[k]))
            B = add(B, scale(mul(d[k], one), e))
            C += e * e
        H = mul(one, one)
        if all(max(add(scale(one, v), delta)) >= 0 for v, delta in slabs):
            keep(add(add(A, scale(B, 2)), scale(H, C)))
        if C < 0:
            continue  # tangent equality is impossible for A>0
        if max(scale(B, -1)) < 0 or max(add(A, B)) < 0:
            continue
        # B here is the homogeneous lift of the linear form B1.
        B1 = tuple(B[k] for k in range(3))
        if any(
            max(add(scale(A, v), scale(mul(B1, delta), -1))) < 0 for v, delta in slabs
        ):
            continue
        if not any(A):
            if C == 0:
                singular = True
            continue
        keep(add(mul(B1, B1), scale(A, -C)))
    return curves, singular


def blocked(leg, u, v):
    """Independent distance minimum on finite segments, using core-plane crossings."""
    o, end, d, h, r = leg
    bary = (1 - u - v, u, v)
    d = [sum(x * a for x, a in zip(row, bary)) for row in d]
    cuts = {Q(), Q(1)}
    for x, t, c in zip(o, d, h):
        if t:
            cuts.update(s for s in ((-c - x) / t, (c - x) / t) if 0 < s < 1)
    cuts = sorted(cuts)
    for lo, hi in zip(cuts, cuts[1:]):
        t = (lo + hi) / 2
        A = B = 0
        C = -r * r
        for x, z, c in zip(o, d, h):
            at = x + t * z
            if abs(at) <= c:
                continue
            e = x - (c if at > 0 else -c)
            A += z * z
            B += e * z
            C += e * e
        if not A:
            if C <= 0:
                return True
            continue
        t = max(lo, min(hi, -B / A))
        value = (A * t + 2 * B) * t + C
        if value < 0 or (not value and 0 < t < 1):
            return True
    return False


# An event is a distinct real root of a primitive irreducible polynomial.
# The rational isolators are refined only when two different events overlap.
from functools import lru_cache

cache = lru_cache(maxsize=8192)
import sympy as sp
from math import isqrt, comb

U, V = sp.symbols("u v")


def primitive(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    if not p:
        return ()
    k = gcd(*p) * (1 if p[-1] > 0 else -1)
    return tuple(x // k for x in p)


def plus(a, b, sign=1):
    return tuple(
        (a[i] if i < len(a) else 0) + sign * (b[i] if i < len(b) else 0)
        for i in range(max(len(a), len(b)))
    )


def times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return tuple(out)


def value(p, t):
    a = 0
    for x in reversed(p):
        a = a * t + x
    return a


def brackets(poly):
    # Exact signs of the Bernstein coefficients on (0,1).
    n = len(poly) - 1
    from math import factorial

    s = [
        sum(
            poly[i] * comb(k, i) * factorial(i) * factorial(n - i) for i in range(k + 1)
        )
        for k in range(n + 1)
    ]
    return min(s) < 0 < max(s)


class Root:
    def __init__(self, key, lo, hi):
        self.key = key
        self.lo = lo
        self.hi = hi

    def refine(self):
        poly, _ = self.key
        mid = (self.lo + self.hi) / 2
        if (value(poly, mid) > 0) == (value(poly, self.lo) > 0):
            self.lo = mid
        else:
            self.hi = mid

    def __hash__(self):
        return hash(self.key)

    def __eq__(self, b):
        return isinstance(b, Root) and self.key == b.key

    def __lt__(self, b):
        if self.key == b.key:
            return False
        while self.lo < b.hi and b.lo < self.hi:
            if self.lo < self.hi:
                self.refine()
            if b.lo < b.hi:
                b.refine()
        return self.hi <= b.lo

    def __repr__(self):
        return repr(self.key)


@cache
def rational_root(q):
    return Root(((-q.numerator, q.denominator), 0), q, q)


bottom, top = rational_root(Q()), rational_root(Q(1))


def separating(a, b):
    assert a < b
    while a.hi >= b.lo:
        if a.lo < a.hi:
            a.refine()
        if b.lo < b.hi:
            b.refine()
    # Pick a low-denominator dyadic interior point.
    n = 1
    while True:
        k = (a.hi.numerator * n) // a.hi.denominator + 1
        if k * b.lo.denominator < n * b.lo.numerator:
            return Q(k, n)
        n *= 2


@cache
def real_roots(p):
    if len(p) < 2:
        return ()
    if len(p) == 2:
        q = Q(-p[0], p[1])
        return (rational_root(q),) if 0 <= q <= 1 else ()
    if len(p) == 3:
        c, b, a = p
        D = b * b - 4 * a * c
        if D < 0:
            return ()
        s = isqrt(D)
        if s * s == D:
            return tuple(
                rational_root(q)
                for q in sorted({Q(-b - s, 2 * a), Q(-b + s, 2 * a)})
                if 0 <= q <= 1
            )
        # Ensure disjoint, open isolators for the two irrational branches.
        w = 1 << 35
        f = isqrt(D * w * w)
        roots = []
        for j in [-1, 1]:
            l, r = (f, f + 1) if j > 0 else (-f - 1, -f)
            root = Root((p, j), Q(-b * w + l, 2 * a * w), Q(-b * w + r, 2 * a * w))
            while root.lo <= 0 <= root.hi or root.lo <= 1 <= root.hi:
                root.refine()
            if 0 < root.lo and root.hi < 1:
                roots.append(root)
        return tuple(roots)
    # Factor before isolation so repeated or shared event roots have one identity.
    f = sp.Poly.from_list(list(reversed(p)), V, domain=sp.ZZ)
    factors = f.factor_list()[1]
    if len(factors) != 1 or factors[0][1] != 1 or factors[0][0].degree() != len(p) - 1:
        return tuple(
            r
            for g, k in factors
            for r in real_roots(primitive(tuple(map(int, reversed(g.all_coeffs())))))
        )
    ints = f.intervals(eps=sp.Rational(1, 2**36), inf=0, sup=1)
    return tuple(Root((p, i), Q(a), Q(b)) for i, ((a, b), _) in enumerate(ints))


def events(p):
    p = primitive(p)
    if len(p) < 2:
        return ()
    if p[0] and sum(p) and not brackets(p):
        return ()
    return real_roots(p)


left = (0, 1, 0, 0, 0, 0)
right = (-1, 1, 1, 0, 0, 0)
powers = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))


def conic_determinant(p):
    a, b, c, d, e, f = p
    return (
        2 * a * (4 * d * f - e * e) - b * (2 * b * f - c * e) + c * (b * e - 2 * c * d)
    )


@cache
def components(p):
    # A nonsingular conic is absolutely irreducible.
    if conic_determinant(p) or not any(p[3:]):
        return (p,)
    expr = sum(x * U**i * V**j for x, (i, j) in zip(p, powers))
    poly = sp.Poly(expr, U, V, domain=sp.ZZ)
    factors = poly.factor_list()[1]
    out = []
    for g, k in factors:
        coeff = tuple(int(g.coeff_monomial(ij)) for ij in powers)
        sign = 1 if next(x for x in coeff if x) > 0 else -1
        out.append(scale(coeff, sign))
    return tuple(out)


def xpolys(p):
    a, b, c, d, e, f = p
    return ((a, c, f), (b, e), d)


@cache
def crossing(f, g):
    c, b, a = xpolys(f)
    h, e, d = xpolys(g)
    if not a and not d:
        return events(plus(times(b, h), times(c, e), -1))
    if not d:
        return events(
            plus(
                plus(scale(times(h, h), a), times(b, times(e, h)), -1),
                times(c, times(e, e)),
            )
        )
    if not a:
        return crossing(g, f)
    p = plus(scale(h, a), scale(c, d), -1)
    q = plus(scale(e, a), scale(b, d), -1)
    r = plus(times(b, h), times(c, e), -1)
    return events(plus(times(p, p), times(q, r), -1))


def stops(curves):
    out = {bottom, top}
    active = []
    for p in sorted(curves):
        c, b, a = xpolys(p)
        if not a and not any(b):
            out.update(events(c))
            continue
        out.update(events(plus(times(b, b), scale(c, 4 * a), -1)) if a else events(b))
        for g in active:
            out.update(crossing(g, p))
        active.append(p)
    return sorted(out), active


@cache
def section(p, v):
    c, b, a = xpolys(p)
    n, d = v.numerator, v.denominator
    coeff = (
        c[0] * d * d + c[1] * n * d + c[2] * n * n,
        d * (b[0] * d + b[1] * n),
        a * d * d,
    )
    roots = events(coeff)
    if not a:
        return [(r, (p, 0)) for r in roots]
    # Preserve the true quadratic branch even when the other root is outside the triangle.
    mid = Q(-coeff[1], 2 * coeff[2])
    branch = rational_root(mid)
    return [(r, (p, -1 if r < branch else 1)) for r in roots]


def bands(curves, inside, additional=()):
    points, active = stops(curves | {left, right})
    points = sorted(set(points).union(additional))
    result = []
    checks = 0
    for lower, upper in zip(points, points[1:]):
        v = separating(lower, upper)
        end = rational_root(1 - v)
        cuts = {bottom: (left, 0), end: (right, 0)}
        for p in active:
            if p not in (left, right):
                cuts.update(
                    (r, label) for r, label in section(p, v) if bottom < r < end
                )
        order = sorted(cuts)
        intervals = []
        for l, r in zip(order, order[1:]):
            checks += 1
            if inside(separating(l, r), v):
                if intervals and intervals[-1][1] == cuts[l]:
                    intervals[-1] = (intervals[-1][0], cuts[r])
                else:
                    intervals.append((cuts[l], cuts[r]))
        if result and result[-1][2] == intervals:
            result[-1] = (result[-1][0], upper, intervals)
        else:
            result.append((lower, upper, intervals))
    return result, checks


def aperture(legs):
    # First select the actual arcs of each single shadow. Only these arcs can
    # support the union. This avoids intersecting every possible native feature
    # of one slat with every possible feature of another.
    outlines = []
    checks = 0
    for leg in legs:
        all_curves, sing = boundaries(leg)
        if sing:
            raise ValueError("Identically tangent chart needs its own contact law")
        curves = {f for p in all_curves for f in components(p)}
        if len(legs) == 1:
            return bands(curves, lambda u, v: not blocked(leg, u, v))
        outline, n = bands(curves, lambda u, v: blocked(leg, u, v))
        checks += n
        if any(len(spans) > 1 for _, _, spans in outline):
            raise ValueError("A convex shadow disconnected on a line")
        outlines.append(outline)
    stops = sorted({bottom, top} | {lo for outline in outlines for lo, _, _ in outline})
    result = []
    for lo, hi in zip(stops, stops[1:]):
        spans = [
            s
            for outline in outlines
            for a, b, std in outline
            if not lo < a and not b < hi
            for s in std
        ]
        intersections = {lo, hi}
        active = sorted({p for span in spans for p, _ in span})
        for i, p in enumerate(active):
            for f in active[:i]:
                intersections.update(r for r in crossing(p, f) if lo < r < hi)
        points = sorted(intersections)
        for a, b in zip(points, points[1:]):
            v = separating(a, b)

            def at(branch):
                return next(r for r, label in section(branch[0], v) if branch == label)

            segments = sorted(
                [(at(l), at(r), l, r) for l, r in spans], key=lambda s: s[0]
            )
            visible = []
            end = bottom
            last = (left, 0)
            for xl, xr, l, r in segments:
                if end < xl:
                    visible.append((last, l))
                if end < xr:
                    end = xr
                    last = r
            if end < rational_root(1 - v):
                visible.append((last, (right, 0)))
            if result and result[-1][2] == visible:
                result[-1] = (result[-1][0], b, visible)
            else:
                result.append((a, b, visible))
    return result, checks


def root_value(r, bits=240):
    import mpmath as mp

    while r.hi - r.lo > Q(1, 1 << bits):
        r.refine()
    mid = (r.lo + r.hi) / 2
    return mp.mpf(mid.numerator) / mid.denominator


def branch_value(branch, v):
    """High-precision ordinate used only for independent numerical quadrature."""
    import mpmath as mp

    c, b, a = xpolys(branch[0])
    s = branch[1]
    c = value(c, v)
    b = value(b, v)
    if not a:
        return -c / b
    return -b / (2 * a) + s * mp.sqrt(max(0, b * b - 4 * a * c)) / (2 * abs(a))
