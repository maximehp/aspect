"""Physical point-lamp density on every natural chart of a rounded convex body.

The pullbacks of world planes and both supporting horizons are conics, even
for the native cylindrical and spherical regions. A rational chart carries
the actual differential area and the common illuminated and visible domain.
"""

import runpy
from fractions import Fraction as Q
from itertools import count, product
from math import gcd, lcm
from pathlib import Path

from flint import fmpq, fmpq_mpoly_ctx

root = Path(__file__).resolve().parent
edges = runpy.run_path(root / "conic-lamp.py")
domain = edges["domain"]
moments = edges["moments"]
ring = fmpq_mpoly_ctx.get(("u", "v"))
u, v = ring.gens()
one = ring.constant(1)
powers = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))


def rational(q):
    q = Q(q)
    return fmpq(q.numerator, q.denominator)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def scales(p):
    d = p.to_dict()
    den = lcm(*(int(z.q) for z in d.values()))
    if any(t not in powers for t in d):
        raise ValueError("Source aperture is not conic")
    k = tuple(int(den * d[t]) if t in d else 0 for t in powers)
    div = gcd(*k)
    return tuple(x // div for x in k) if div else k


def value(p, u, v):
    a, b, c, d, e, f = p
    return a + u * (b + u * d + v * e) + v * (c + v * f)


def box_sign(p, width, height):
    # Quadratic tensor Bernstein hull of all points in the natural chart.
    a, b, c, d, e, f = p
    b, c, d, e, f = (
        b * width,
        c * height,
        d * width**2,
        e * width * height,
        f * height**2,
    )
    coeff = [
        4 * a + 2 * i * b + 2 * j * c + 4 * (i == 2) * d + i * j * e + 4 * (j == 2) * f
        for i in range(3)
        for j in range(3)
    ]
    return (
        1
        if min(coeff) >= 0 and max(coeff) > 0
        else -1
        if max(coeff) <= 0 and min(coeff) < 0
        else 0
    )


def charts(body):
    axes = [[rational(x) for x in row] for row in body["axes"]]
    dual = [[rational(x) for x in row] for row in body["dual"]]
    center = [rational(x) for x in body["center"]]
    r = rational(body["radius"])
    h = [rational(x) - r for x in body["halfSize"]]
    jac = abs(
        sum(
            dual[0][i]
            * (
                dual[1][(i + 1) % 3] * dual[2][(i + 2) % 3]
                - dual[1][(i + 2) % 3] * dual[2][(i + 1) % 3]
            )
            for i in range(3)
        )
    )
    for signs in product((-1, 0, 1), repeat=3):
        active = [k for k, s in enumerate(signs) if s]
        free = [k for k in range(3) if not signs[k]]
        if not active or any(not h[k] for k in free):
            continue
        # 4u,4v are the natural coordinates. Their full domain fits inside
        # the root isolator's simplex, including the longest cylinder chart.
        U, V = 4 * u, 4 * v
        M = [0 * one for _ in axes]
        if len(active) == 1:
            W = one
            M[active[0]] = signs[active[0]] * W
            local_area = 4 * h[free[0]] * h[free[1]]
            limits = [1 - U, 1 - V]
            extent = Q(1, 4)
        elif len(active) == 2:
            W = 1 + V * V
            i, j = active
            M[i], M[j] = signs[i] * (1 - V * V), signs[j] * 2 * V
            local_area = 4 * r * h[free[0]]
            limits = [W - U, 1 - V]
            extent = Q(1, 2)
        else:
            W = 1 + U * U + V * V
            M = [signs[0] * 2 * U, signs[1] * 2 * V, signs[2] * (2 - W)]
            local_area = 4 * r * r
            limits = [2 - W]
            extent = Q(1, 4)
        X = [h[i] * signs[i] * W + r * M[i] for i in range(3)]
        for j, i in enumerate(free):
            X[i] = h[i] * (2 * (U if j == 0 else V) - W)
        Y = [center[k] * W + sum(X[i] * dual[i][k] for i in range(3)) for k in range(3)]
        G = [sum(M[i] * axes[i][k] for i in range(3)) for k in range(3)]

        # Normal dot(eye-y) has no dependence on the free extrusion coordinates.
        def facing(eye, center=center, axes=axes, h=h, signs=signs, M=M, r=r, W=W):
            z = [rational(x) - c for x, c in zip(eye, center)]
            return (
                sum(
                    M[i] * (dot(row, z) - h[i] * signs[i]) for i, row in enumerate(axes)
                )
                - r * W
            )

        yield signs, Y, W, G, facing, limits, extent, 16 * jac * local_area


def chart_law(chart, lamp, p, n, cones, peer_normal=None):
    _, Y, W, G, facing, limits, extent, jac = chart
    P = [y - rational(x) * W for x, y in zip(p, Y)]
    L = [y - rational(x) * W for x, y in zip(lamp, Y)]
    gates = [facing(lamp), facing(p), dot(P, list(map(rational, n)))]
    if peer_normal is not None:
        gates.append(dot(L, list(map(rational, peer_normal))))
    curves = set()

    def sign(p):
        k = scales(p)
        if not any(k):
            return (0, None)
        fixed = box_sign(k, extent, Q(1, 4))
        return (fixed, None) if fixed else (None, k)

    active = []

    def register(q):
        fixed, k = q
        if fixed is None:
            for part in domain["components"](
                tuple(-x for x in k) if next(x for x in k if x) < 0 else k
            ):
                curves.add(part)

    for g in limits:
        k = scales(g)
        active.append(k)
        register((None, k))
    for g in gates:
        z = sign(g)
        if z[0] in (-1, 0):
            return None
        if z[0] is None:
            active.append(z[1])
            register(z)

    def plane(row):
        return sum(int(x) * y for x, y in zip(row, [*Y, W]))

    shadows = []
    for cone in cones:
        if "behind" in cone:
            behind = sign(plane(cone["behind"]))
            if behind[0] in (0, -1):
                continue
            sides = [sign(plane(row)) for row in cone["edges"]]
            if any(z[0] == -1 for z in sides):
                continue
            cuts = [z for z in [behind, *sides] if z[0] is None]
            if not cuts:
                return None
            for z in cuts:
                register(z)
            shadows.append([z[1] for z in cuts])
        else:
            # A coplanar segment only has positive surface measure if this
            # complete chart lies in the sheet plane. Other coincidences are
            # curves. Keep a coplanar chart explicit until its overlap is solved.
            if not plane(cone["plane"]):
                raise ValueError("Coincident curved-source facet and sheet plane")

    def visible(u, v):
        return all(value(k, u, v) > 0 for k in active) and not any(
            all(value(k, u, v) >= 0 for k in cut) for cut in shadows
        )

    bands, _ = domain["bands"](curves, visible)
    if not any(s for _, _, s in bands):
        return None
    A, B, N = dot(L, L), dot(P, P), dot(G, G)
    num = jac * W**3
    for margin in gates:
        num *= margin
    return bands, num, (A, B, N)


def bounds(bands, umax):
    # Bounds of actual algebraic branches, including stationary points.
    # Outward rounding here only selects a positive scalar series normalization.
    from flint import ctx

    with ctx.workprec(192):
        ranges = []
        for low, high, spans in bands:
            if not spans:
                continue
            l, r = moments["point"](low), moments["point"](high)
            for left, right in spans:
                span = []
                for side in (left, right):
                    U, _, W, _ = edges["segment"](side, l, r)
                    wu = edges["bernstein"](W)
                    if not wu > 0:
                        break
                    span.append(edges["bernstein"](U) / wu)
                xx = (
                    span[0].union(span[1])
                    if len(span) == 2
                    else moments["ball"](Q(0)).union(moments["ball"](umax))
                )
                ranges.append((xx, l.union(r)))

        def dyad(x, up):
            y = (x.upper() if up else x.lower()) * (1 << 22)
            return Q(int((y.ceil() if up else y.floor()).unique_fmpz()), 1 << 22)

        return [
            tuple(
                (
                    max(Q(0), min(dyad(row[i], False) for row in ranges)),
                    min(upper, max(dyad(row[i], True) for row in ranges)),
                )
            )
            for i, upper in enumerate([umax, Q(1, 4)])
        ]


def extent(p, umax, vmax):
    """Exact rectangular Bernstein enclosure, including all omitted octant area."""
    from math import comb

    d = p.to_dict()
    I, J = map(int, p.degrees())
    coeff = [
        sum(
            q
            * rational(umax) ** a
            * rational(vmax) ** b
            * comb(i, a)
            * comb(j, b)
            / (comb(I, a) * comb(J, b))
            for (a, b), q in d.items()
            if a <= i and b <= j
        )
        for i in range(I + 1)
        for j in range(J + 1)
    ]
    return min(coeff), max(coeff)


def series(law, chart, body, lamp, p, *, pair=False):
    """Convergent spatial moment functional. Each coefficient has conic endpoints."""
    bands, num, den = law
    width = chart[-2]
    axes = [[rational(x) for x in row] for row in body["axes"]]
    dual = [[rational(x) for x in row] for row in body["dual"]]
    center = list(map(rational, body["center"]))
    sizes = list(map(rational, body["halfSize"]))
    # Any violated local support plane separates the eye from the true body.
    # The Frobenius bound below supplies the normal metric's positive minimum.
    lower = []
    for eye in (lamp, p):
        delta = [rational(x) - c for x, c in zip(eye, center)]
        lower.append(
            max(
                max(0, abs(dot(a, delta)) - h) ** 2 / dot(a, a)
                for a, h in zip(axes, sizes)
            )
        )
    lower.append(1 / sum(dot(a, a) for a in dual))
    weight = [fmpq(2) if pair else fmpq(3, 2), fmpq(2), fmpq(1, 2)]
    scales = []
    H = []
    q = 0
    (ulo, uhi), (vlo, vhi) = bounds(bands, width)
    for P, mn in zip(den, lower):
        shifted = P.compose(u + rational(ulo), v + rational(vlo))
        l, h = extent(shifted, uhi - ulo, vhi - vlo)
        l = max(l, mn)
        if l <= 0:
            raise ArithmeticError("Native-source denominator separation unresolved")
        k = (h + l) / 2
        q = max(q, (h - l) / (h + l))
        scales.append(k)
        H.append(1 - P / k)
    # D(t) f'(t)=A(t) f(t) for prod(1-t H_i)^(-b_i).
    D = [one]
    A = []
    for h, b in zip(H, weight):
        A = [
            (A[k] if k < len(A) else 0) - (A[k - 1] * h if k else 0) + b * h * d
            for k, d in enumerate(D)
        ]
        D = [D[0]] + [D[k] - h * D[k - 1] for k in range(1, len(D))] + [-h * D[-1]]

    def coefficients():
        F = [one]
        yield num
        for j in count(1):
            c = (
                sum(
                    (A[k - 1] - (j - k) * D[k]) * F[-k]
                    for k in range(1, min(len(D), j + 1))
                )
                / j
            )
            F = (F + [c])[-len(A) :]
            yield num * c

    return coefficients, scales, q, weight, 2 if pair else 1


def stieltjes_bounds(law, compiled, n, *, moment_table=None):
    """Gauss and right Radau evaluations of the positive spectral measure.

    Coordinates of auxiliary Gaussian nodes are never needed. The numerator
    and denominator of their Stieltjes transforms follow from real moments.
    """
    from itertools import islice
    from math import comb

    from flint import arb, arb_mat, arb_poly, arb_series, ctx

    coeff, scales, q, exponents, pi_power = compiled
    # Complete the Dirichlet weight to an integer with a constant unit
    # factor. Its normalized polynomial H is zero, so it adds no coefficients.
    from math import ceil

    order = ceil(Q(str(sum(exponents))))
    terms = list(islice(coeff(), 2 * n + 1))
    degree = max(p.total_degree() for p in terms)
    T = moment_table(degree) if moment_table is not None else moments["moment_table"](domain,law[0],degree)
    mass = [
        sum((arb(c) * T[i][j] for (i, j), c in p.to_dict().items()), arb(0))
        / comb(k + order - 1, order - 1)
        for k, p in enumerate(terms)
    ]
    k = 1 / arb.pi() ** pi_power
    for scale, exponent in zip(scales, exponents):
        k /= arb(scale) ** exponent
    if not q:
        return mass[0] * k

    def gauss(radau):
        weights = [arb(q) * a - b for a, b in zip(mass, mass[1:])] if radau else mass
        matrix = arb_mat([[weights[i + j] for j in range(n)] for i in range(n)])
        rhs = arb_mat([[-weights[i + n]] for i in range(n)])
        sol = matrix.solve(rhs)
        P = arb_poly([sol[i, 0] for i in range(n)] + [1])
        if radau:
            P = P * arb_poly([-arb(q), 1])
        Q = arb_poly(
            [
                sum(P[i] * mass[i - 1 - j] for i in range(j + 1, len(P)))
                for j in range(len(P) - 1)
            ]
        )
        # In the Stieltjes transform at 1+s, coefficient order-1 gives
        # the required positive spectral functional up to sign.
        shift = arb_poly([1, 1])
        cap = ctx.cap
        try:
            ctx.cap = order
            jet = arb_series(Q(shift).coeffs()) / arb_series(P(shift).coeffs())
            return (-1) ** (order - 1) * jet[order - 1] * k
        finally:
            ctx.cap = cap

    lo = gauss(False).lower()
    hi = gauss(True).upper()
    if not lo.is_finite() or not hi.is_finite() or hi < lo:
        raise ArithmeticError("Unresolved positive spectral moment system")
    return max(arb(0), lo).union(hi)
