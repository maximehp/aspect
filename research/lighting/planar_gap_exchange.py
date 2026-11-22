"""Direct diffuse area exchange for two parallel polygonal regions at positive gap."""

from collections import defaultdict
from fractions import Fraction as Fr
from itertools import combinations, pairwise
from math import atan, cos, fsum, hypot, log, log1p, pi, sin

from scipy.special import spence


def sides(poly):
    return zip(poly, poly[1:] + poly[:1])


def cross(u, v):
    return u[0] * v[1] - u[1] * v[0]


def difference(p, q):
    return (p[0] - q[0], p[1] - q[1])


def area2(poly):
    return sum(cross(p, q) for p, q in sides(poly))


def orient(polys):
    """Certify convex, disjoint interiors before cancelling their shared seams."""
    polys = tuple(p if area2(p) > 0 else p[::-1] for p in polys)

    def outside(p, q):
        return any(
            max(cross(difference(b, a), difference(v, a)) for v in q) <= 0
            for a, b in sides(p)
            if a != b
        )

    if any(
        area2(p) <= 0
        or any(
            cross(difference(b, a), difference(v, a)) < 0
            for a, b in sides(p)
            for v in p
        )
        for p in polys
    ):
        raise ValueError("Expected positive convex input cells")
    if any(not (outside(p, q) or outside(q, p)) for p, q in combinations(polys, 2)):
        raise ValueError("Overlapping cells require an exact union before exchange")
    return polys


def boundary(cells):
    """Merge exact collinear intervals using their signed winding multiplicities."""
    events = defaultdict(lambda: defaultdict(int))
    for p in cells:
        for a, b in sides(p):
            if a == b:
                continue
            dx, dy = difference(b, a)
            if dx:
                m = dy / dx
                key = (0, m, a[1] - m * a[0])
                l, r = a[0], b[0]
            else:
                key = (1, 0, a[0])
                l, r = a[1], b[1]
            events[key][l] += 1
            events[key][r] -= 1
    out = []
    for (axis, m, c), row in events.items():
        count = 0

        def point(t, axis=axis, m=m, c=c):
            return (c, t) if axis else (t, m * t + c)

        for l, r in pairwise(sorted(t for t, v in row.items() if v)):
            count += row[l]
            if count:
                assert abs(count) == 1
                a, b = point(l), point(r)
                out.append((a, b) if count > 0 else (b, a))
    return tuple(out)


def log_angle(t, distance, height):
    """Antiderivative of log(1+(d²+t²)/h²)/(d²+t²), d>0."""
    a = hypot(distance, height)
    eta = (height / (a + distance)) ** 2
    theta = atan(t / distance)
    unit = complex(cos(2 * theta), sin(2 * theta))
    return (
        2 * theta * log((a + distance) / height)
        - spence(1 + eta * unit).imag
        + spence(1 + unit).imag
    ) / distance


def parallelogram_log(points, h):
    """Area over the difference parallelogram of log(1+r²/h²)."""

    def green(p, q):
        e = (q - p) / abs(q - p)
        local = p * e.conjugate()
        d = -local.imag
        if not d:
            return 0.0
        a = hypot(d, h)
        D = abs(d)

        def endpoint(t):
            extra = log_angle(t, D, h)
            return (
                t * log1p((d * d + t * t) / (h * h))
                - 3 * t
                + 2 * a * atan(t / a)
                + h * h * extra
            )

        return d * (endpoint(local.real + abs(q - p)) - endpoint(local.real)) / 2

    return fsum(green(a, b) for a, b in sides(points))


def edge_exchange(first, second, h):
    x, z = first
    y, w = second
    f, g = difference(z, x), difference(w, y)
    dp = f[0] * g[0] + f[1] * g[1]
    if not dp:
        return 0.0
    cf, cg = complex(*f), complex(*g)
    L, M = abs(cf), abs(cg)
    initial = complex(*difference(x, y))
    cross_fg = cross(f, g)
    if not cross_fg:
        sign = 1 if dp > 0 else -1
        mid = initial * (cf / L).conjugate()
        a = hypot(h, mid.imag)

        def primitive(t):
            return (
                (t * t - a * a) * log((t * t + a * a) / (h * h)) / 2
                - 1.5 * t * t
                + 2 * a * t * atan(t / a)
            )

        t = mid.real
        # -dot(n,m) times the oriented twofold antiderivative.
        return fsum(
            (
                primitive(t + L - sign * M),
                -primitive(t - sign * M),
                -primitive(t + L),
                primitive(t),
            )
        ) / (4 * pi)
    points = (initial, initial + cf, initial + cf - cg, initial - cg)
    if cross_fg > 0:
        points = points[::-1]
    return -float(dp / abs(cross_fg)) * parallelogram_log(points, h) / (4 * pi)


def exchange(edges, other, gap):
    other = tuple(other)
    return fsum(edge_exchange(a, b, float(gap)) for a in edges for b in other)


def view(edges, pos, h):
    """The same oriented boundary evaluated as the whole one-flight field."""
    result = []
    for p, q in edges:
        f = complex(*difference(q, p))
        local = complex(*difference(p, pos)) * (f / abs(f)).conjugate()
        d = -local.imag
        a = hypot(d, h)
        result.append(d / a * (atan((local.real + abs(f)) / a) - atan(local.real / a)))
    return fsum(result) / (2 * pi)


def guarded_view(edges, pos, h):
    """Accumulate the same physical edge flux before rounding a small view to binary64."""
    from flint import arb, ctx

    from .frozen_radial_endpoints import real

    with ctx.workprec(max(ctx.prec, 192)):
        total = arb(0)
        for p, q in edges:
            e, o = difference(q, p), difference(p, pos)
            norm = e[0] ** 2 + e[1] ** 2
            if norm == 0:
                continue
            d = real(cross(o, e))
            A = (real(h * h * norm) + d * d).sqrt()
            t = real(o[0] * e[0] + o[1] * e[1])
            total += d / A * (((t + real(norm)) / A).atan() - (t / A).atan())
        return float(total / (2 * arb.pi()))


def verify():
    from scipy.integrate import dblquad

    from .rectangle_lamp_program import rectangle
    from .uniform_wall_exitance import mass

    X = Fr
    box = ((X(-7, 4), X(11, 10)), (X(-7, 5), X(5, 8)))
    tri = ((X(-4, 5), X(2, 5)), (X(3, 4), X(-11, 9)), (X(5, 6), X(2, 3)))
    other = ((X(-8, 7), X(7, 5)), (X(-7, 10), X(11, 10)))
    rect = boundary([rectangle(box)])
    for g in (X(1, 25), X(3, 10)):
        h = float(g)
        edges = boundary(orient([tri]))
        for b in (other, box):
            side = boundary([rectangle(b)])
            assert abs(exchange(rect, side, h) - mass(box, b, h)) < 8e-14
            got = exchange(edges, side, h)
            reverse = exchange(side, edges, h)
            actual = dblquad(
                lambda y, x, edges=edges, h=h: view(edges, (x, y), h),
                *map(float, b[0]),
                *map(float, b[1]),
                epsabs=5e-11,
                epsrel=5e-11,
            )[0]
            assert abs(got - reverse) < 6e-15 and abs(got - actual) < 9e-12
            print(
                "polygon/rectangle forward, reverse, physical area",
                got,
                reverse,
                actual,
            )


if __name__ == "__main__":
    verify()
