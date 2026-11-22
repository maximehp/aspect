"""Scalar generating function for a fixed point lamp reflected by a finite plane.

A complete elementary boundary expression generates all coefficients. Coordinate
arguments of the receiver stay free. No spatial basis or area quadrature enters
the expression. The real-ball evaluator includes every omitted scalar coefficient.
"""

from fractions import Fraction as Q
from math import isqrt

from flint import arb, arb_series, ctx, fmpq


def ball(x):
    return arb(fmpq(x.numerator, x.denominator))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def cross(a, b):
    return [
        a[(k + 1) % 3] * b[(k + 2) % 3] - a[(k + 2) % 3] * b[(k + 1) % 3]
        for k in range(3)
    ]


def ratio_bound(lamp, p, axis, level):
    a, h = abs(lamp[axis] - level), abs(p[axis] - level)
    lateral = sum((x - y) ** 2 for k, (x, y) in enumerate(zip(lamp, p)) if k != axis)
    return (lateral + (a - h) ** 2) / (lateral + (a + h) ** 2)


def distance_range(edges, eye, height):
    maximum = max(dot(sub(u, eye), sub(u, eye)) for u, v in edges)
    lo = None
    inside = True
    for u, v in edges:
        d = sub(v, u)
        e = sub(eye, u)
        inside &= d[0] * e[1] >= d[1] * e[0]
        t = max(0, min(1, dot(e, d) / dot(d, d)))
        diff = [x - t * y for x, y in zip(e, d)]
        r2 = dot(diff, diff)
        lo = r2 if lo is None else min(lo, r2)
    return height**2 + (0 if inside else lo), height**2 + maximum


def compile_aperture(polygons, lamp, normal, axis, target=None):
    """Prepare the analytic expression on a verified aperture.

    A convex target specifies the domain on which both apertures are fixed.
    Its caller supplies the prior clearance proof. The returned scalar law
    accepts world coordinates on that domain, including its one-sided limits.
    """
    polygons = [poly for poly in polygons if len(poly) >= 3]
    if not polygons:
        return lambda p: (None, Q(0), Q(0), Q(1))
    plane = polygons[0][0][axis]
    if any(v[axis] != plane for poly in polygons for v in poly):
        raise ValueError("A common source plane is required")
    if not any(normal):
        raise ValueError("A receiving normal is required")

    def check_position(p):
        if (lamp[axis] - plane) * (p[axis] - plane) <= 0:
            raise ValueError("Lamp and receiver must face the same trace")
        if any(dot(sub(v, p), normal) < 0 for poly in polygons for v in poly):
            raise ValueError("Clip the receiver horizon first")

    uniform = None
    if target is not None:
        tx = cross(sub(target[1], target[0]), sub(target[-1], target[0]))
        if not any(tx) or any(dot(tx, sub(v, target[0])) for v in target):
            raise ValueError("Expected a nondegenerate, planar target")
        sides = [
            (u, cross(tx, sub(v, u))) for u, v in zip(target, target[1:] + target[:1])
        ]
        if any(dot(row, sub(p, u)) < 0 for u, row in sides for p in target):
            raise ValueError("Expected a convex oriented target")
        for p in target:
            check_position(p)
        uniform = max(ratio_bound(lamp, p, axis, plane) for p in target)
    a = abs(lamp[axis] - plane)
    chart = [k for k in range(3) if k != axis]
    contours = []
    for poly in polygons:
        uv = [[v[k] for k in chart] for v in poly]
        edges = list(zip(uv, uv[1:] + uv[:1]))
        area2 = sum(u[0] * v[1] - u[1] * v[0] for u, v in edges)
        if not area2:
            continue
        if area2 < 0:
            edges = [(v, u) for u, v in edges]
        contours.append([(u, v) for u, v in edges if u != v])
    if not contours:
        return lambda p: (None, Q(0), Q(0), Q(1))
    lamp_uv = [lamp[k] for k in chart]

    def at(p):
        if uniform is None:
            check_position(p)
        elif dot(tx, sub(p, target[0])) or any(
            dot(row, sub(p, u)) < 0 for u, row in sides
        ):
            raise ValueError("Receiver outside the certified aperture product")
        h = abs(p[axis] - plane)
        c = h / a
        target_uv = [p[k] for k in chart]
        grad = [normal[k] for k in chart]
        separation = dot(sub(lamp_uv, target_uv), sub(lamp_uv, target_uv))

        q2 = uniform if uniform is not None else ratio_bound(lamp, p, axis, plane)
        if uniform is None:
            # Two positive distances on a finite aperture can have much smaller
            # relative variation than on the whole plane. The rational scale may
            # be any positive value; its resulting ratio bound is tested exactly.
            ratios = []
            for edges in contours:
                low_a, high_a = distance_range(edges, lamp_uv, a)
                low_b, high_b = distance_range(edges, target_uv, h)
                ratios.append((low_b / high_a, high_b / low_a))
            low, high = min(v[0] for v in ratios), max(v[1] for v in ratios)
            g = low * high
            shift = max(
                0, 64 + (g.denominator.bit_length() - g.numerator.bit_length()) // 2
            )
            scale = Q(isqrt((g.numerator << (2 * shift)) // g.denominator), 1 << shift)
            q = max(abs((r - scale) / (r + scale)) for r in [low, high])
            if q * q < q2:
                c, q2 = scale, q * q

        def coefficients():
            # (C+zD) is K times a squared distance to one moving pole.
            alpha = arb_series([ball(c) / 2, -ball(c) / 2])
            beta = arb_series([arb(1) / 2, arb(1) / 2])
            K = alpha + beta
            o = [
                (alpha * ball(x) + beta * ball(y)) / K
                for x, y in zip(lamp_uv, target_uv)
            ]
            H2 = (alpha * ball(a * a) + beta * ball(h * h)) / K + alpha * beta * ball(
                separation
            ) / (K * K)
            H = H2.sqrt()
            L = ball(normal[axis] * (plane - p[axis])) + dot(
                [o[i] - ball(v) for i, v in enumerate(target_uv)], list(map(ball, grad))
            )
            omega = flux3 = flux5 = linear = 0
            for edges in contours:
                for u, v in edges:
                    g = sub(v, u)
                    length = ball(dot(g, g)).sqrt()
                    e = [ball(x) / length for x in g]
                    out = [e[1], -e[0]]
                    U = [ball(x) - t for x, t in zip(u, o)]
                    V = [ball(x) - t for x, t in zip(v, o)]
                    ru = (H2 + dot(U, U)).sqrt()
                    rv = (H2 + dot(V, V)).sqrt()
                    area = U[0] * V[1] - U[1] * V[0]
                    omega += 2 * (area / ((ru + H) * (rv + H) + dot(U, V))).atan()
                    d = dot(U, out)
                    b = H2 + d * d
                    t, w = dot(U, e), dot(V, e)
                    e3 = (w / rv - t / ru) / b
                    e5 = (w / (rv**3) - t / (ru**3) + 2 * e3) / (3 * b)
                    flux3 += d * e3
                    flux5 += d * e5
                    linear -= dot(list(map(ball, grad)), out) * e5 / 5
            I5 = (flux3 + omega / H) / (3 * H2)
            I7 = (flux5 + 3 * I5) / (5 * H2)
            return (L * I7 + linear) / (K**3 * K.sqrt())

        return coefficients, q2, a * h, c

    return at


def evaluate(law, tolerance=Q(1, 10**12)):
    coefficients, q2, heights, c = law
    if tolerance <= 0:
        raise ValueError("A positive scalar tolerance is required")
    if coefficients is None:
        return arb(0), 0, 0
    margin = 1 - q2
    proof_bits = max(
        128, 32 + margin.denominator.bit_length() - margin.numerator.bit_length()
    )
    with ctx.workprec(proof_bits):
        q = ball(q2).sqrt()
        # J(0) factors from the full absolute remainder. The order targets
        # a width relative to that scale, not relative to spatial brightness.
        term = arb(1)
        n = 0
        while True:
            term *= q * (2 * n + 7) / (2 * n + 2)
            ratio = q * (2 * n + 9) / (2 * n + 4)
            if ratio < 1 and term / (1 - ratio) < ball(tolerance):
                tail = term / (1 - ratio)
                break
            n += 1
    old_cap = ctx.cap
    try:
        ctx.cap = n + 1
        precision = 128
        while True:
            with ctx.workprec(precision):
                J = coefficients()
                prev, moment = arb(0), arb(1)
                result = arb(0)
                for i in range(n + 1):
                    result += moment * J[i]
                    prev, moment = moment, (2 * i * prev + moment) / (2 * i + 7)
                # This check concerns scalar cancellation at the chosen order.
                if (
                    result.is_finite()
                    and J[0] > 0
                    and result.rad() < J[0] * ball(tolerance)
                ):
                    scale = ball(heights * c) * ball(c).sqrt() / arb.pi()
                    return (
                        (result + arb(0, (J[0] * tail).abs_upper())) * scale,
                        n,
                        precision,
                    )
            precision *= 2
    finally:
        ctx.cap = old_cap
