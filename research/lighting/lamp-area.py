"""Exact simplex moments of the two distance factors of a point-lamp reflection.

The convergent function has one algebraic coefficient for each total degree.
Every coefficient integrates both surface coordinates by factorials. The tail
uses the distance extrema on the whole simplex, independently of coefficient signs.
"""

from fractions import Fraction as Q
from math import factorial, isqrt, lcm


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def distance2(vertices, eye, axis):
    d = [sub(v, eye) for v in vertices]
    tangents = [[v[k] for k in range(3) if k != axis] for v in d]
    hi = max(dot(v, v) for v in d)
    orient = [det(tangents[i], tangents[(i + 1) % 3]) for i in range(3)]
    if min(orient) >= 0 or max(orient) <= 0:
        lo = d[0][axis] ** 2
    else:

        def closest(a, b):
            e = sub(b, a)
            s = max(0, min(1, -dot(e, a) / dot(e, e)))
            p = [v + s * x for v, x in zip(a, e)]
            return dot(p, p)

        lo = min(closest(d[i], d[(i + 1) % 3]) for i in range(3))
    assert lo > 0
    K = (hi + lo) / 2
    # Coefficients in ordinary homogeneous barycentric monomials.
    coefficients = [
        (i, j, (1 if i == j else 2) * (1 - dot(d[i], d[j]) / K))
        for i in range(3)
        for j in range(i, 3)
    ]
    return K, (hi - lo) / (hi + lo), coefficients


def descriptor(vertices, lamp, p, n, axis):
    a, b = (sub(vertices[i], vertices[0]) for i in (1, 2))
    k, j = (axis + 1) % 3, (axis + 2) % 3
    jac = abs(a[k] * b[j] - a[j] * b[k])
    if not jac:
        return None
    h = abs((lamp[axis] - vertices[0][axis]) * (p[axis] - vertices[0][axis]))
    A, qa, P = distance2(vertices, lamp, axis)
    B, qb, R = distance2(vertices, p, axis)
    L = [dot(sub(v, p), n) for v in vertices]
    assert min(L) >= 0
    return dict(P=P, R=R, q=max(qa, qb), L=L, A=A, scale=h * jac / (A * B**2))


def rounded_prefactor(desc, bits=192):
    # pi bounds follow from the full alternating tails in Machin's identity.
    def atan_inv(k):
        total, step = Q(), Q(1, k)
        for i in range(bits):
            total += step / (2 * i + 1)
            step /= -k * k
            next_term = step / (2 * i + 3)
            if abs(next_term) < Q(1, 2**bits):
                return min(total, total + next_term), max(total, total + next_term)
        raise ArithmeticError("atan enclosure")

    a, b = atan_inv(5)
    c, d = atan_inv(239)
    pl, ph = 16 * a - 4 * d, 16 * b - 4 * c
    A = desc["A"]
    S = 2**bits
    root = isqrt(A.numerator * S * S // A.denominator)
    if not root:
        return rounded_prefactor(desc, 2 * bits)
    return desc["scale"] * S / (ph * (root + 1)), desc["scale"] * S / (pl * root)


def terms_needed(q, relative):
    if not q:
        return 0
    # An inexpensive upper order estimate used only to schedule verification.
    import math

    x = float(q)
    term = 1.0
    if x >= 1:
        return math.inf
    for n in range(10000):
        term *= x * (n + 3.5) / (n + 1)
        ratio = x * (n + 4.5) / (n + 2)
        if ratio < 1 and term / (1 - ratio) < relative:
            return n
    return math.inf


def interval(desc, order):
    P, R, L = desc["P"], desc["R"], desc["L"]
    D = lcm(*(x.denominator for _, _, x in P + R))

    def lift(P):
        return [
            (int(i == 0) + int(j == 0), int(i == 1) + int(j == 1), int(x * D))
            for i, j, x in P
            if x
        ]

    P, R = lift(P), lift(R)

    def times(p, law, factor):
        values = {}
        for (a, b), c in p.items():
            if c:
                for i, j, s in law:
                    key = (a + i, b + j)
                    values[key] = values.get(key, 0) + c * s
        return {k: factor * v for k, v in values.items()}

    def plus(p, q):
        for k, v in q.items():
            p[k] = p.get(k, 0) + v
        return p

    LD = lcm(*(v.denominator for v in L))
    weights = [int(v * LD) for v in L]
    M0 = sum(L) / 6
    F = G = C = {(0, 0): 1}
    den = 1
    total = M0
    fac = [factorial(i) for i in range(2 * order + 4)]
    for m in range(1, order + 1):
        den *= 2 * m * D
        F = times(F, P, 2 * m + 1)
        G = plus(times(G, R, 2 * m), F)
        C = plus(times(C, R, 2 * m), G)
        degree = 2 * m
        mass = 0
        for (a, b), v in C.items():
            c = degree - a - b
            mass += (
                v
                * fac[a]
                * fac[b]
                * fac[c]
                * ((a + 1) * weights[0] + (b + 1) * weights[1] + (c + 1) * weights[2])
            )
        total += Q(mass, den * LD * fac[degree + 3])
    # Bound the complete omitted tail of the combined binomial series.
    q = desc["q"]
    tail_term = Q(1)
    for n in range(order + 1):
        tail_term *= q * Q(2 * n + 7, 2 * n + 2)
    ratio = q * Q(2 * order + 9, 2 * order + 4)
    if ratio >= 1:
        raise ValueError("This order does not bound the geometric tail")
    tail = M0 * tail_term / (1 - ratio)
    low, high = rounded_prefactor(desc)
    return max(0, total - tail) * low, (total + tail) * high
