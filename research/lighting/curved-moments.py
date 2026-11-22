"""Directed polynomial moments over domains bounded by lines and native conics."""

from fractions import Fraction as Q
from math import comb, factorial
from flint import arb, ctx, fmpq, fmpq_mpoly_ctx


def fq(x):
    return fmpq(x.numerator, x.denominator)


def ball(x):
    return arb(fq(x))


def point(r):
    while r.hi - r.lo > Q(1, 1 << (ctx.prec + 16)):
        r.refine()
    return ball(r.lo).union(ball(r.hi))


def branch_table(m, branch, lo, hi, N):
    p, s = branch
    c, b, a = m["xpolys"](p)
    z, w = point(lo), point(hi)

    def moments(z, w, n):
        return [(w ** (j + 1) - z ** (j + 1)) / (j + 1) for j in range(n + 1)]

    W = moments(z, w, N)
    if not a:
        if not b[1]:
            if c[2]:  # u is a quadratic polynomial; it can double the degree.
                W = moments(z, w, 2 * N)
            prev = W
            table = [W[: N + 1]]
            for i in range(1, N + 1):
                prev = [
                    -sum(c[k] * prev[j + k] for k in range(3) if c[k]) / b[0]
                    if any(c)
                    else arb(0)
                    for j in range(len(prev) - (2 if c[2] else 1))
                ]
                table.append(prev[: N - i + 1])
            return table
        # t=b0+b1*v, u=g/t+h+k*t. Negative t-powers have finite
        # endpoint primitives on an active bounded arc; exponent -1 gives log.
        g, h = b
        cc = [
            Q(-(c[0] * h * h - c[1] * g * h + c[2] * g * g), h * h),
            Q(-(c[1] * h - 2 * c[2] * g), h * h),
            Q(-c[2], h * h),
        ]
        A, B, C = map(ball, cc)
        t0, t1 = g + h * z, g + h * w
        T = {
            j: (
                (t1 ** (j + 1) - t0 ** (j + 1)) / (j + 1)
                if j != -1
                else abs(t1 / t0).log()
            )
            / h
            for j in range(-N, N + 1)
        }
        table = []
        for i in range(N + 1):
            table.append(
                [
                    sum(comb(j, k) * (-g) ** (j - k) * T[k] for k in range(j + 1))
                    / h**j
                    for j in range(N - i + 1)
                ]
            )
            T = {
                j: A * T[j - 1] + B * T[j] + C * T[j + 1]
                for j in range(-N + i + 1, N - i)
            }
        return table
    D = m["plus"](m["times"](b, b), m["scale"](c, 4 * a), -1)
    C, B, A = D
    zeros = m["events"](D)

    def radical(x, r):
        return arb(0) if r in zeros else ((A * x + B) * x + C).sqrt()

    r0, r1 = radical(z, lo), radical(w, hi)
    if A:
        shift = Q(B, 2 * A)
        k = Q(C) - Q(B * B, 4 * A)
        K = ball(k)

        def base(x, r, root):
            y = x + ball(shift)
            if not k:
                term = 0
            elif A < 0:
                term = K * arb.atan2(arb(-A).sqrt() * y, r) / arb(-A).sqrt()
            elif k > 0:
                term = K * (arb(A).sqrt() * y / K.sqrt()).asinh() / arb(A).sqrt()
            else:
                sign = -1 if root < m["rational_root"](-shift) else 1
                term = sign * K * (r / (-K).sqrt()).asinh() / arb(A).sqrt()
            return (y * r + term) / 2

        J = [base(w, r1, hi) - base(z, r0, lo)]
    elif B:
        J = [2 * (r1**3 - r0**3) / (3 * B)]
    else:
        J = [r0 * W[0]]
    for j in range(1, N):
        if A:
            tail = (j - 1) * C * J[j - 2] if j > 1 else 0
            J.append(
                (
                    2 * (w ** (j - 1) * r1**3 - z ** (j - 1) * r0**3 - tail)
                    - (2 * j + 1) * B * J[-1]
                )
                / (2 * (j + 2) * A)
            )
        elif B:
            J.append(
                2 * (w**j * r1**3 - z**j * r0**3 - j * C * J[-1]) / ((2 * j + 3) * B)
            )
        else:
            J.append(r0 * W[j])
    table = [
        W,
        [
            (-b[0] * W[j] - b[1] * W[j + 1]) / (2 * a) + s * J[j] / (2 * abs(a))
            for j in range(N)
        ],
    ]
    for i in range(2, N + 1):
        prev, older = table[-1], table[-2]
        table.append(
            [
                -(
                    b[0] * prev[j]
                    + b[1] * prev[j + 1]
                    + sum(c[k] * older[j + k] for k in range(3))
                )
                / a
                for j in range(N - i + 1)
            ]
        )
    return table


def moment_table(m, domain, N):
    # Integrating u first gives [u^(i+1)/(i+1)] on the actual branches.
    T = [[arb(0) for j in range(N - i + 1)] for i in range(N + 1)]
    for lo, hi, spans in domain:
        for l, r in spans:
            a, b = [branch_table(m, k, lo, hi, N + 1) for k in (l, r)]
            for i in range(N + 1):
                for j in range(N - i + 1):
                    T[i][j] += (b[i + 1][j] - a[i + 1][j]) / (i + 1)
    return T


def poly_weight(d, order):
    ctx2 = fmpq_mpoly_ctx.get(("u", "v"))
    u, v = ctx2.gens()
    lam = [1 - u - v, u, v]

    def poly(p):
        return sum(fq(q) * lam[i] * lam[j] for i, j, q in p)

    P, R = [poly(p) for p in (d["P"], d["R"])]
    S = F = G = C = ctx2.constant(1)
    for m in range(1, order + 1):
        F = P * F * fmpq(2 * m + 1, 2 * m)
        G = F + R * G
        C = G + R * C
        S = S + C
    L = sum(fq(q) * l for l, q in zip(lam, d["L"]))
    return (S * L).to_dict()


def contract(m, domain, coeff, L, tail, lo, hi):
    n = max(i + j for i, j in coeff)
    if len(domain) == 1 and domain[0][2] == [((m["left"], 0), (m["right"], 0))]:
        total = sum(
            Q(int(v.p), int(v.q)) * Q(factorial(i) * factorial(j), factorial(i + j + 2))
            for (i, j), v in coeff.items()
        )
        err = tail * sum(L) / 6
        return (total - err) * (lo if total >= err else hi), (total + err) * hi, 0
    for bits in (160, 320, 640, 1280, 2560, 5120):
        with ctx.workprec(bits):
            T = moment_table(m, domain, max(n, 1))
            total = sum(arb(c) * T[i][j] for (i, j), c in coeff.items())
            mass = (
                ball(L[0]) * T[0][0]
                + ball(L[1] - L[0]) * T[1][0]
                + ball(L[2] - L[0]) * T[0][1]
            )
            if not total.is_finite() or not mass.is_finite():
                continue
            if total.rad() > total.abs_upper() * ball(
                Q(1, 10**20)
            ) or mass.rad() > mass.abs_upper() * ball(Q(1, 10**20)):
                continue
            err = mass.upper() * ball(tail)

            def fraction(x):
                q = x.fmpq()
                return Q(int(q.p), int(q.q))

            lower = fraction((total - err).lower())
            upper = fraction((total + err).upper())
            return (
                lower * (lo if lower >= 0 else hi),
                upper * (hi if upper >= 0 else lo),
                bits,
            )
    raise ArithmeticError("Scalar moment enclosure remains unresolved")


def weighted(m, area, d, domain, order):
    q = d["q"]
    ratio = q * Q(2 * order + 9, 2 * order + 4)
    if ratio >= 1:
        raise ValueError("Order insufficient for the full absolute tail")
    tail = Q(1)
    for j in range(order + 1):
        tail *= q * Q(2 * j + 7, 2 * j + 2)
    tail /= 1 - ratio
    if not any(z for _, _, z in domain):
        return Q(0), Q(0), 0
    if len(domain) == 1 and domain[0][2] == [((m["left"], 0), (m["right"], 0))]:
        lo, hi = area["interval"](d, order)
        return lo, hi, 0
    lo, hi = area["rounded_prefactor"](d)
    return contract(m, domain, poly_weight(d, order), d["L"], tail, lo, hi)


def accelerated_weight(m, area, d, domain, relative):
    if not any(spans for _, _, spans in domain):
        return Q(0), Q(0), 0, 0
    q = d["q"]
    # A rational radius at or above the conformal radius keeps the two
    # conjugate factors on or outside the same proven circle of convergence.
    den = 1 << 20
    left, right = 0, den
    while left < right:
        mid = (left + right) // 2
        if 2 * mid * den * q.denominator >= (den * den + mid * mid) * q.numerator:
            right = mid
        else:
            left = mid + 1
    r = Q(left, den)
    R = r * r
    original = area["terms_needed"](q, float(relative))
    if r >= 1:
        return (*weighted(m, area, d, domain, original), original)
    n = 0
    term = 7 * r
    while True:
        ratio = r * Q(n + 8, n + 2)
        if ratio < 1 and term < relative * (1 - ratio):
            break
        n += 1
        term *= r * Q(n + 7, n + 1)
    if original <= n:
        return (*weighted(m, area, d, domain, original), original)
    t = fmpq_mpoly_ctx.get(("u", "v"))
    u, v = t.gens()
    bary = [1 - u - v, u, v]

    def p(law):
        return sum(fq((1 + R) * x) * bary[i] * bary[j] for i, j, x in law)

    a, b = map(p, (d["P"], d["R"]))
    R0 = fq(R)
    ab = a * b
    D = [None, -a - b, ab + 2 * R0, -R0 * (a + b), t.constant(R0 * R0)]
    N = [
        fmpq(3, 2) * a + 2 * b,
        -fmpq(7, 2) * ab - 7 * R0,
        R0 * (fmpq(11, 2) * a + 5 * b),
        t.constant(-7 * R0 * R0),
    ]
    F = [t.constant(1)]
    S = F[0]
    for k in range(1, n + 1):
        G = (
            sum((N[j - 1] - (k - j) * D[j]) * F[-j] for j in range(1, min(k, 4) + 1))
            / k
        )
        F = (F + [G])[-4:]
        S += G
    poly = S * sum(fq(x) * v for x, v in zip(d["L"], bary))
    lo, hi = area["rounded_prefactor"](
        {"A": d["A"] / (1 + R), "scale": d["scale"] * (1 + R) ** 3}
    )
    return (*contract(m, domain, poly.to_dict(), d["L"], term / (1 - ratio), lo, hi), n)


def spatial_weight(m, area, P, p, n, axis, center, emission, domain):
    if not any(z for _, _, z in domain):
        return [(Q(), Q(), 0)] * 3, 0
    B, q, R = area["distance2"](P, p, axis)
    L = [area["dot"](area["sub"](v, p), n) for v in P]
    U, V = [area["sub"](v, P[0]) for v in P[1:]]
    i, j = (axis + 1) % 3, (axis + 2) % 3
    jac = abs(U[i] * V[j] - U[j] * V[i])
    scale = abs(p[axis] - P[0][axis]) * jac / B**2
    low, high = area["rounded_prefactor"]({"A": Q(1), "scale": scale})
    ctx2 = fmpq_mpoly_ctx.get(("u", "v"))
    u, v = ctx2.gens()
    lam = [1 - u - v, u, v]
    Qb = sum(fq(c) * lam[i] * lam[j] for i, j, c in R)
    order = 0
    while True:
        tail = q ** (order + 1) * ((order + 2) - (order + 1) * q) / (1 - q) ** 2
        if tail < Q(1, 10**6):
            break
        order += 1
    power = S = ctx2.constant(1)
    for i in range(1, order + 1):
        power *= Qb
        S += (i + 1) * power
    S *= sum(fq(l) * x for l, x in zip(L, lam))
    xs = [[v[k] - Q(center[k]) for v in P] for k in range(3)]
    coordinates = [sum(fq(z) * x for z, x in zip(v, lam)) for v in xs]
    terms = []
    for t in emission:
        law = ctx2.constant(1)
        mag = Q(1)
        for x, ps, v in zip(coordinates, t["powers"], xs):
            if ps:
                law *= x**ps
                mag *= max(map(abs, v)) ** ps
        terms.append((law, mag, list(map(Q, t["rgb"]))))
    result = []
    for k in range(3):
        poly = sum(fq(c[k]) * law for law, mag, c in terms)
        bound = sum(abs(c[k]) * mag for _, mag, c in terms)
        result.append(
            contract(m, domain, (S * poly).to_dict(), L, tail * bound, low, high)
            if poly
            else (Q(), Q(), 0)
        )
    return result, order
