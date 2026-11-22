"""Fixed-lamp return over a physical aperture whose boundary has native conic arcs.

Green's identity reduces the combined distance power to oriented edge values.
Straight edges are elementary. A homogeneous rational conic gives positive
quartics and a one-variable endpoint series. All scalar remainders are bounded.
"""

import runpy
from fractions import Fraction as Q
from math import comb
from pathlib import Path

from flint import arb, arb_series, ctx
from flint import arb_poly as Poly

here = Path(__file__).resolve().parent
domain = runpy.run_path(here / "curved-domain.py")
moments = runpy.run_path(here / "curved-moments.py")
straight = runpy.run_path(here / "lamp-endpoint.py")
point, ball = moments["point"], moments["ball"]
ONE = Poly([1])


def segment(branch, lo, hi):
    """Homogeneous barycentric polynomials on -1 <= t <= 1, increasing v."""
    (c, b, a), side = domain["xpolys"](branch[0]), branch[1]
    # Singular real conics may split only over a quadratic extension. On
    # each regular branch the geometric arc is a line even in that case.
    straight = domain["conic_determinant"](branch[0]) == 0
    mid = (lo + hi) / 2
    v = Poly([mid, (hi - lo) / 2])
    if not a:
        W = Poly(list(b))(v)
        U = -Poly(list(c))(v)
        if W[0] < 0:
            U, W = -U, -W
        return U, v * W, W, straight
    delta = [
        b[0] ** 2 - 4 * a * c[0],
        2 * b[0] * b[1] - 4 * a * c[1],
        b[1] ** 2 - 4 * a * c[2],
    ]
    disc = Poly(delta)
    w = disc(mid).sqrt()
    if not w > 0:
        raise ArithmeticError("Unresolved conic midpoint")

    def parameter(v):
        return (v - mid) / (disc(v).nonnegative_part().sqrt() + w)

    l, r = parameter(lo), parameter(hi)
    s = Poly([(l + r) / 2, (r - l) / 2])
    slope = disc.derivative()(mid)
    W = ONE - delta[2] * s * s
    V = mid * W + s * (2 * w + slope * s)
    radical = w * (ONE + delta[2] * s * s) + slope * s
    U = (
        -(arb(1) / (2 * a)) * (b[0] * W + b[1] * V)
        + (arb(side) / (2 * abs(a))) * radical
    )
    return U, V, W, straight


def edges(tri, axis, bands):
    """Map the positively oriented visible boundary into world coordinates."""
    chart = [k for k in range(3) if k != axis]
    origin = [ball(tri[0][k]) for k in chart]
    du, dv = [[ball(v[k] - tri[0][k]) for k in chart] for v in tri[1:]]
    det = du[0] * dv[1] - du[1] * dv[0]
    if not (det > 0 or det < 0):
        raise ValueError("Degenerate source chart")
    orientation = 1 if det > 0 else -1

    def world(branch, sign):
        U, V, W, line = branch
        scale = 1 / W[0]
        return tuple(
            scale * (o * W + d * U + e * V) for o, d, e in zip(origin, du, dv)
        ) + (scale * W, line, orientation * sign)

    for lower, upper, spans in bands:
        if not spans:
            continue
        lo, hi = point(lower), point(upper)
        for left, right in spans:
            L, R = segment(left, lo, hi), segment(right, lo, hi)
            yield world(L, -1)
            yield world(R, 1)
            for t, v, sign in [(-1, lo, 1), (1, hi, -1)]:
                l, r = [branch[0](t) / branch[2](t) for branch in [L, R]]
                yield world(
                    (Poly([(l + r) / 2, (r - l) / 2]), Poly([v]), ONE, True), sign
                )


def elementary(U, V, H2, H, grad):
    x, y = U
    X, Y = V
    dx, dy = X - x, Y - y
    length = (dx * dx + dy * dy).sqrt()
    # At an algebraic branch event the closing segment can have zero length.
    # Both radii exceed H, so each integral is bounded by length times its sup.
    if not length > 0:
        bound = (abs(dx) + abs(dy)).abs_upper()
        radius = (abs(x) + abs(y) + bound).abs_upper()
        return [
            arb(0, v.abs_upper())
            for v in (
                2 * bound / H,
                radius * bound / H**3,
                radius * bound / H**5,
                (abs(grad[0]) + abs(grad[1])) * bound / (5 * H**5),
            )
        ]
    ru = (H2 + x * x + y * y).sqrt()
    rv = (H2 + X * X + Y * Y).sqrt()
    omega = 2 * arb.atan2(x * Y - y * X, (ru + H) * (rv + H) + x * X + y * Y)
    e, f = dx / length, dy / length
    d = x * f - y * e
    b = H2 + d * d
    t, w = x * e + y * f, X * e + Y * f
    e3 = (w / rv - t / ru) / b
    e5 = (w / rv**3 - t / ru**3 + 2 * e3) / (3 * b)
    return omega, d * e3, d * e5, -(grad[0] * f - grad[1] * e) * e5 / 5


def magnitude(p):
    return sum((abs(x) for x in p), arb(0)).abs_upper()


def bernstein(p):
    """Enclose the range on [-1,1] by the convex hull on [0,1]."""
    c = p(Poly([-1, 2]))
    n = c.degree()
    if n < 0:
        return arb(0)
    vals = [
        sum(c[i] * comb(k, i) / comb(n, i) for i in range(k + 1)) for k in range(n + 1)
    ]
    return min(v.lower() for v in vals).union(max(v.upper() for v in vals))


def laurent(p):
    # Coefficient i+d multiplies z^i under t=(z+1/z)/2. Coefficients
    # stay bounded on the unit circle even near a complex geometric pole.
    d = max(0, p.degree())
    vals = [arb(0) for _ in range(2 * d + 1)]
    for k, c in enumerate(p):
        w = c / (1 << k)
        for j in range(k + 1):
            vals[d + 2 * j - k] += comb(k, j) * w
    return Poly(vals), d


def expand(p, b, lower, tol):
    extent = bernstein(p)
    low = max(lower.lower(), extent.lower())
    high = extent.upper()
    if not low > 0:
        raise ArithmeticError("Positive denominator not certified")
    center = (high + low) / 2
    q = ((high - low) / (high + low)).abs_upper()
    # Opposite conjugate poles on the same circle yield Gegenbauer
    # coefficients bounded by (2b)_n r^n/n!. Round r outwards.
    r = (q / (1 + (1 - q * q).sqrt())).upper()
    if not r < 1:
        raise ArithmeticError("Unresolved scalar convergence radius")
    R = r * r
    H, d = laurent((1 + R) * (ONE - (1 / center) * p))
    total = prev = ONE
    older = Poly([])
    err = arb(1)
    n = 0
    while True:
        n += 1
        err *= r * (2 * b + n - 1) / n
        ratio = r * max(arb(1), (2 * b + n) / (n + 1))
        if ratio < 1 and err / (1 - ratio) < tol:
            break
        cur = (b + n - 1) / n * H * prev - (2 * b + n - 2) * R / n * older.left_shift(
            2 * d
        )
        total = total.left_shift(d) + cur
        older, prev = prev, cur
    scale = ((1 + R) / center) ** b
    # The bound is for prod(1-root*z)^(-b) before restoring the scale.
    return total * scale, (n - 1) * d, scale * err / (1 - ratio), low ** (-b)


def integrated_laurent(num, kernel, degree, error):
    p, k = laurent(num)
    p = p * kernel
    mid = degree + k
    total = sum(
        2 * p[mid + j] / (1 - j * j) for j in range(-mid, mid + 1) if j % 2 == 0
    )
    return total + arb(0, (2 * magnitude(num) * error).abs_upper())


def curved_edge(X, Y, W, o, H2, H, grad, tol):
    U, V = X - o[0] * W, Y - o[1] * W
    dU, dV, dW = U.derivative(), V.derivative(), W.derivative()
    C = U * dV - V * dU
    v = V * dW - W * dV
    u = U * dW - W * dU
    R = [U, V, H * W]
    P = sum(z * z for z in R)
    wl = bernstein(W).lower()
    if not wl > 0:
        raise ArithmeticError("Conic chart reaches its projective pole")
    lower = H2 * wl * wl
    bounds = [bernstein(U).abs_lower() ** 2, bernstein(V).abs_lower() ** 2, lower]
    # The common solid-angle gauge is +z. For each curved edge an exact
    # chord difference permits the best-conditioned local coordinate axis.
    # All three negative gauge poles lie outside the open upper hemisphere.
    candidates = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        poly = R[j] * R[j] + R[k] * R[k]
        candidates.append((max(bernstein(poly).lower(), bounds[j] + bounds[k]), poly))
    i = max(range(3), key=lambda j: float(candidates[j][0]))
    Smin, S = candidates[i]
    D = [H * v, -H * u, C][i]

    def chord(axis):
        ra, rb = [[z(t) / W(t) for z in R] for t in (-1, 1)]
        na, nb = [sum(v * v for v in vec).sqrt() for vec in (ra, rb)]
        j, k = (axis + 1) % 3, (axis + 2) % 3

        def plus(z, n):
            return (
                (z[j] ** 2 + z[k] ** 2) / (n - z[axis]) if z[axis] < 0 else n + z[axis]
            )

        return 2 * arb.atan2(
            ra[j] * rb[k] - ra[k] * rb[j],
            plus(ra, na) * plus(rb, nb) + ra[j] * rb[j] + ra[k] * rb[k],
        )

    offset = chord(2) - chord(i) if i != 2 else arb(0)
    # On most native arcs the Taylor series at t=0 converges beyond both
    # endpoints. Use its linear ODE recurrence and an explicit Cauchy bound.
    # The positive-real binomial law below also covers nearby complex poles.
    forms = [
        (D, [(S, 2)]),
        (-D * R[i], [(S, 2), (P, 1)]),
        (C * W, [(P, 3)]),
        (C * W**3, [(P, 5)]),
        ((arb(1) / 5) * (grad[0] * v - grad[1] * u) * W**3, [(P, 5)]),
    ]
    direct = []
    for numerator, factors in forms:
        value = taylor_endpoint(numerator, factors, tol)
        if value is None:
            break
        direct.append(value)
    if len(direct) == len(forms):
        return offset + direct[0] + direct[1], *direct[2:]
    Pmin = sum(bounds)
    s, ds, es, ms = expand(S, arb(1), Smin, tol)
    p, dp, ep, mp = expand(P, arb(1) / 2, Pmin, tol)
    p3, d3, e3, _ = expand(P, arb(3) / 2, Pmin, tol)
    p5, d5, e5, _ = expand(P, arb(5) / 2, Pmin, tol)
    return (
        offset
        + integrated_laurent(D, s, ds, es)
        - integrated_laurent(D * R[i], s * p, ds + dp, es * mp + ep * (ms + es)),
        integrated_laurent(C * W, p3, d3, e3),
        integrated_laurent(C * W**3, p5, d5, e5),
        integrated_laurent(
            (arb(1) / 5) * (grad[0] * v - grad[1] * u) * W**3, p5, d5, e5
        ),
    )


def taylor_endpoint(num, factors, tol):
    if not len(num):
        return arb(0)
    for rad in [8, 4, 2, arb(3) / 2]:
        lows = [
            p[0].lower() - sum(abs(p[i]) * rad**i for i in range(1, len(p)))
            for p, b in factors
        ]
        if all(x > 0 for x in lows):
            break
    else:
        return None
    M = sum(abs(a) * rad**i for i, a in enumerate(num))
    for x, (_, b) in zip(lows, factors):
        M /= x ** (arb(b) / 2)
    n = 0
    # Lowering the precision of a scalar endpoint never discards an unbounded tail.
    err = 2 * M / (rad - 1)
    while not err < tol:
        n += 1
        err /= rad
    cap = ctx.cap
    try:
        ctx.cap = n + 1
        value = arb_series(num.coeffs())
        for p, b in factors:
            base = arb_series(p.coeffs())
            if b % 2:
                value = value / base.sqrt()
            if b // 2:
                value = value / (base ** (b // 2))
        return sum(2 * value[i] / (i + 1) for i in range(0, n + 1, 2)) + arb(
            0, err.abs_upper()
        )
    finally:
        ctx.cap = cap


def generating(contours, lamp, p, n, axis, level, c, z, tol):
    a, h = abs(lamp[axis] - level), abs(p[axis] - level)
    chart = [k for k in range(3) if k != axis]
    alpha, beta = c * (1 - z) / 2, (1 + z) / 2
    K = alpha + beta
    o = [(alpha * lamp[k] + beta * p[k]) / K for k in chart]
    H2 = (alpha * a * a + beta * h * h) / K + alpha * beta * sum(
        (lamp[k] - p[k]) ** 2 for k in chart
    ) / K**2
    H = H2.sqrt()
    grad = [n[k] for k in chart]
    L = n[axis] * (level - p[axis]) + sum((x - p[k]) * n[k] for k, x in zip(chart, o))
    omega = flux3 = flux5 = linear = arb(0)
    for X, Y, W, line, sign in contours:
        if line:
            pts = [[P(t) / W(t) - oo for P, oo in zip((X, Y), o)] for t in (-1, 1)]
            terms = elementary(*pts, H2, H, grad)
        else:
            terms = curved_edge(X, Y, W, o, H2, H, grad, tol)
        omega += sign * terms[0]
        flux3 += sign * terms[1]
        flux5 += sign * terms[2]
        linear += sign * terms[3]
    I5 = (omega / H + flux3) / (3 * H2)
    I7 = (3 * I5 + flux5) / (5 * H2)
    return (L * I7 + linear) / (K**3 * K.sqrt())


def evaluate(contours, tri, lamp, p, n, axis, absolute):
    """Evaluate the beta coefficient functional on a physically clipped triangle.

    The Gauss nodes below interpolate only the auxiliary distance mixing scalar.
    Exactness through degree N-3 leaves a bounded, positive-measure remainder.
    No quadrature along the source area or its boundary enters the evaluator.
    """
    if not contours:
        return arb(0), 0
    level = tri[0][axis]
    a, h = abs(lamp[axis] - level), abs(p[axis] - level)
    c = h / a
    q2 = straight["ratio_bound"](lamp, p, axis, level)
    chart = [k for k in range(3) if k != axis]
    uv = [[v[k] for k in chart] for v in tri]
    if (uv[1][0] - uv[0][0]) * (uv[2][1] - uv[0][1]) < (uv[1][1] - uv[0][1]) * (
        uv[2][0] - uv[0][0]
    ):
        uv.reverse()
    e = list(zip(uv, uv[1:] + uv[:1]))
    al, ah = straight["distance_range"](e, [lamp[k] for k in chart], a)
    bl, bh = straight["distance_range"](e, [p[k] for k in chart], h)
    lo, hi = bl / ah, bh / al
    # An arbitrary positive rational scale preserves the beta identity.
    from math import isqrt

    g = lo * hi
    shift = max(0, 64 + (g.denominator.bit_length() - g.numerator.bit_length()) // 2)
    s = Q(isqrt((g.numerator << (2 * shift)) // g.denominator), 1 << shift)
    q = max(abs((r - s) / (r + s)) for r in [lo, hi])
    if q * q < q2:
        c, q2 = s, q * q
    q = ball(q2).sqrt()
    scale = ball(a * h * c) * ball(c).sqrt() / arb.pi()
    args = [
        contours,
        *[list(map(ball, x)) for x in (lamp, p, n)],
        axis,
        ball(level),
        ball(c),
    ]
    tol = ball(absolute) * arb(2) ** -(ctx.prec // 6)
    J0 = generating(*args, arb(0), tol)
    if J0.upper() < 0:
        raise ArithmeticError("Negative positive-area kernel")
    radius = q / (1 + (1 - q * q).sqrt())
    # Gegenbauer polynomials bound the best usable mixing degree near a
    # close parallel face. Both tails majorize a polynomial approximation.
    transformed = (1 + radius * radius) ** (arb(7) / 2)
    term = arb(1)
    degree = 0
    while True:
        transformed *= radius * (degree + 7) / (degree + 1)
        next_ratio = radius * (degree + 8) / (degree + 2)
        if next_ratio < 1:
            err = 2 * abs(J0).upper() * transformed * scale / (1 - next_ratio)
            if err < ball(absolute):
                break
        term *= q * (2 * degree + 7) / (2 * degree + 2)
        ratio = q * (2 * degree + 9) / (2 * degree + 4)
        if ratio < 1:
            err = 2 * abs(J0).upper() * term * scale / (1 - ratio)
            if err < ball(absolute):
                break
        degree += 1
    count = degree + 3
    value = arb(0)
    for k in range(count):
        node, weight = arb.legendre_p_root(count, k, weight=True)
        s = (node + 1) / 2
        value += (
            weight
            * 15
            * s
            * s
            * (1 - s * s)
            * generating(*args, 1 - 2 * s * s, tol)
            / 4
        )
    answer = value * scale + arb(0, err.abs_upper())
    if not answer.is_finite() or answer.rad() > 2 * ball(absolute):
        raise ArithmeticError("Scalar endpoint width unresolved")
    return answer, count
