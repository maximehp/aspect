"""Finite boundary expression for a rational spatial source and a free receiver.

The boundary must carry the true clipped, oriented arcs. The formulas use
rational primitives, logarithms and dilogarithms. The mpmath evaluation is
verification arithmetic; it does not certify output rounding or publication.
"""

from collections import Counter
from pathlib import Path
import math
import runpy
import mpmath as mp

old = runpy.run_path(
    Path(__file__).resolve().parents[2] / "scripts/check-finite-cavity.py"
)
simple = old["simple_integral"]
log_pair = old["log_pair"]


def product(*parts):
    c = [1]
    for p in parts:
        v = [0] * (len(c) + len(p) - 1)
        for i, a in enumerate(c):
            for j, b in enumerate(p):
                v[i + j] += a * b
        c = v
    return c


def scaled(c, a):
    return [a * v for v in c]


def add(p, q):
    return trim(
        [
            (p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
            for i in range(max(len(p), len(q)))
        ]
    )


def trim(c):
    c = list(c)
    while len(c) > 1 and not c[-1]:
        c.pop()
    return c


def derivative(c):
    return [i * v for i, v in enumerate(c) if i] or [0]


def min_quadratic(c):
    values = [c[0], sum(c)]
    if len(c) == 3 and c[2]:
        t = -c[1] / (2 * c[2])
        if 0 < t < 1:
            values.append(c[0] + t * (c[1] + t * c[2]))
    return min(values)


def poly_roots(c):
    c = trim(c)
    if len(c) == 1:
        return []
    if len(c) == 2:
        return [-c[0] / c[1]]
    if len(c) == 3:
        a, b, d = reversed(c)
        disc = mp.sqrt(b * b - 4 * a * d)
        q = -(b + (disc if abs(b + disc) >= abs(b - disc) else -disc)) / 2
        return [q / a, d / q] if q else [mp.mpf(0), mp.mpf(0)]
    try:
        return list(mp.polyroots(c[::-1], extraprec=150, maxsteps=100))
    except mp.mp.NoConvergence:
        # Physical radial and reference divisors are real. Isolate roots
        # of the actual working-precision dyadic coefficients individually,
        # including algebraic multiplicities, before evaluating residues.
        if any(mp.im(z) for z in c):
            raise
        from flint import fmpq, fmpq_poly, ctx

        coeff = []
        for z in c:
            s, n, e, _ = mp.mpf(mp.re(z))._mpf_
            coeff.append(fmpq((-1 if s else 1) * n) * fmpq(2) ** e)

        def mid(x):
            f = x.mid().fmpq()
            return mp.mpf(int(f.p)) / int(f.q)

        with ctx.workprec(mp.mp.prec + 60):
            return [
                mp.mpc(mid(z.real), mid(z.imag))
                for z, m in fmpq_poly(coeff).complex_roots()
                for _ in range(m)
            ]


def rational(poly, roots, leading):
    # Contract the numerator's Taylor coefficients at each physical pole with
    # the principal parts. Every rational integrand passed here is proper.
    poly = trim(poly)
    # For distant or almost coincident poles evaluate the SAME elementary
    # logarithmic divided difference at the reciprocal poles. Its Taylor
    # coefficients are complete homogeneous symmetric polynomials, regular
    # even when many roots coalesce. This avoids subtracting huge residues.
    if roots and min(abs(2 * r - 1) for r in roots) > 2:
        from flint import acb, acb_poly, acb_series, arb, ctx

        def scalar(z):
            return acb(str(mp.re(z)), str(mp.im(z)))

        with ctx.workprec(mp.mp.prec + 24):
            factors = [1 / scalar(2 * r - 1) for r in roots]
            radius = 1 / max(map(abs, factors)).sqrt()
            bound = 1 / (arb(1) - 1 / radius)
            for b in factors:
                bound /= 1 - radius * abs(b)
            count = max(
                1,
                int(
                    mp.ceil(
                        (mp.mp.prec + float(bound.log() / arb(2).log()))
                        / float(radius.log() / arb(2).log())
                    )
                ),
            )
            cap = ctx.cap
            try:
                ctx.cap = count + 1
                den = acb_poly([1])
                for b in factors:
                    den *= acb_poly([1, -b])
                coeff = acb_series(den.coeffs()).inv()
                series = acb_poly(coeff.coeffs()) * acb_poly([scalar(v) for v in poly])(
                    acb_poly([arb(1) / 2, arb(1) / 2])
                )
                base = scalar(leading) * scalar(
                    mp.fprod(mp.mpf("0.5") - v for v in roots)
                )
                z = (
                    sum((series[i] / (i + 1) for i in range(0, len(series), 2)), acb(0))
                    / base
                )
                value = lambda x: mp.mpf(str(x.mid().str(mp.mp.dps + 4, radius=False)))
                return mp.mpc(value(z.real), value(z.imag))
            finally:
                ctx.cap = cap
    total = 0
    if len(poly) > len(roots):
        denominator = product([leading], *([-r, 1] for r in roots))
        rest = poly[:]
        for n in range(len(poly) - len(roots) - 1, -1, -1):
            term = rest[n + len(roots)] / leading
            total += term / (n + 1)
            for j, c in enumerate(denominator):
                rest[n + j] -= term * c
    poles = Counter(roots)
    for r, m in poles.items():
        jet = [
            sum(math.comb(n, j) * poly[n] * r ** (n - j) for n in range(j, len(poly)))
            / leading
            for j in range(m)
        ]
        for o, k in poles.items():
            if o != r:
                t = [
                    (-1) ** j * math.comb(k + j - 1, j) / (r - o) ** (k + j)
                    for j in range(m)
                ]
                jet = product(jet, t)[:m]
        total += sum(c * simple(r, m - j) for j, c in enumerate(jet))
    return total


def clip(poly, linear):
    result = []
    for z, w in zip(poly, poly[1:] + poly[:1]):
        f, g = linear(z), linear(w)
        if f >= 0:
            result.append(z)
        if f * g < 0:
            result.append(z + (w - z) * f / (f - g))
    return result


def quadratic_roots(start, step, centre, height):
    midpoint = -(mp.conj(step) * (start - centre)).real / abs(step) ** 2
    perp = (mp.conj(step) * (start - centre)).imag / abs(step)
    imag = mp.sqrt(perp**2 + height**2) / abs(step)
    return [midpoint + 1j * imag, midpoint - 1j * imag]


def wall_kernel(first, second, normal1, normal2, polygon):
    # The canonical chart's limiting points diverge at near-coincident
    # projections with unequal heights. Carry extra arithmetic precision there.
    sep = abs(complex(*first[:2]) - complex(*second[:2]))
    scale = max(abs(v) for v in [*first, *second, *[abs(z) for z in polygon]])
    hd = abs(first[2] - second[2])
    small = min((v for v in (sep, hd) if v > 0), default=scale)
    with mp.workdps(55 + max(0, int(-math.log10(small / scale))) * 8):
        return _wall_kernel(first, second, normal1, normal2, polygon)


def _wall_kernel(
    first,
    second,
    normal1,
    normal2,
    polygon,
    arcs=None,
    source_profile=None,
    *,
    signed_chain=False,
):
    """Two finite endpoints, or a general rational source profile on the wall.

    For a profile, the first pole is the source coordinate origin. Its
    coefficients multiply (z-c)^i (conj(z-c))^j / (|z-c|^2+h^2)^m.
    The returned integral includes h1*h2/pi^2 as in the two-endpoint law.
    """
    z0, z1 = (mp.mpc(p[0], p[1]) for p in (first, second))
    h1, h2 = (mp.mpf(p[2]) for p in (first, second))
    if min(h1, h2) <= 0:
        raise ValueError("both endpoints must face the same open wall half-space")
    length = abs(z1 - z0)
    axis = (z1 - z0) / length if length else 1
    poly = [(mp.mpc(z) - z0) / axis for z in polygon]
    linear = []
    for n, c, h in zip((normal1, normal2), (0, length), (h1, h2)):
        g = mp.mpc(n[0], n[1]) / axis
        k = -g.real * c - mp.mpf(n[2]) * h
        if arcs is None:
            poly = clip(poly, lambda z, k=k, g=g: k + (mp.conj(g) * z).real)
        linear.append((k, g))
    if arcs is None and len(poly) < 3:
        return mp.mpf(0)
    if length:
        centre = (length**2 + h2**2 - h1**2) / (2 * length)
        radius = mp.sqrt(centre**2 + h1**2)
        A, B, C, D = centre - radius, -centre - radius, 1, -1
    else:
        A, B, C, D = 0, 1, 1, 0
    det = B * C - A * D
    ca, cb = [], []
    for c, h in ((0, h1), (length, h2)):
        ca.append((A - c * C) ** 2 + (h * C) ** 2)
        cb.append((B - c * D) ** 2 + (h * D) ** 2)
    u = [a / b for a, b in zip(ca, cb)]

    # A two-pole density with numerator of bidegree (m,m) remains a
    # polynomial of that same bidegree after the Mobius transform. An entire
    # returned rational field therefore uses the same two radial factors.
    def affine(k, g):
        return {(0, 0): k, (1, 0): mp.conj(g) / 2, (0, 1): g / 2}

    if source_profile is None:
        m = 2
        raw = affine(*linear[0])
    else:
        m, coeff = source_profile
        raw = {(i, j): v * axis**i * mp.conj(axis) ** j for (i, j), v in coeff.items()}
    numerator = mp.matrix(m + 1)
    for (i, j), v in raw.items():
        for (l, k), c in affine(*linear[1]).items():
            if not c:
                continue
            if i + l > m or j + k > m:
                raise ValueError("Numerator degree exceeds its physical radial divisor")
            numerator[i + l, j + k] += v * c
    change_basis = mp.matrix(m + 1)
    for k in range(m + 1):
        row = product(*([[A, B]] * k + [[C, D]] * (m - k)))
        for j, v in enumerate(row):
            change_basis[j, k] = v
    P = change_basis * numerator * change_basis.T
    parts = {}
    for k in range(m + 1):
        for root, order, v in old["residues"](
            [0] * k, [-u[0]] * m + [-u[1]] * 2, P[k, k] / (cb[0] ** m * cb[1] ** 2)
        ):
            parts[root, order] = parts.get((root, order), 0) + v
    cinf = 0
    for (root, k), c in parts.items():
        cinf -= c * (mp.log(-root) if k == 1 else (-root) ** (1 - k) / (1 - k))
    ref_center = (A * C + B * D) / (C * C + D * D)
    value = 0
    if arcs is None:
        curves = [
            ([a, b - a], [1]) for a, b in zip(poly, poly[1:] + poly[:1]) if a != b
        ]
    else:
        curves = []
        for Z, H in arcs:
            H = list(map(mp.mpf, H))
            Z = [v / axis for v in add(list(map(mp.mpc, Z)), scaled(H, -z0))]
            # A physical boundary stays inside the facing horizons. A signed
            # triangle chain integrates the affine extension there by linearity.
            for k, g in (
                ()
                if signed_chain
                else (linear if source_profile is None else linear[1:])
            ):
                numerator = add(scaled(H, k), [(mp.conj(g) * v).real for v in Z])
                if min_quadratic(numerator) < -mp.mpf("1e-13") * max(
                    1, *map(abs, numerator)
                ):
                    raise ValueError("arc crosses an unclipped facing horizon")
            curves.append((Z, H))
    for Z, H in curves:
        n = add(scaled(Z, C), scaled(H, -A))
        d = add(scaled(H, B), scaled(Z, -D))
        nc, dc = ([mp.conj(v) for v in p] for p in (n, d))
        N, V = product(n, nc), product(d, dc)
        change = add(product(derivative(N), V), scaled(product(N, derivative(V)), -1))
        phys = [add(scaled(V, a), scaled(N, b)) for a, b in zip(ca, cb)]
        # Straight edges have known conjugate quadratic poles.
        if len(H) == 1 and len(Z) == 2:
            physical = [
                quadratic_roots(Z[0] / H[0], Z[1] / H[0], c, h)
                for c, h in ((0, h1), (length, h2))
            ]
        else:
            physical = [poly_roots(q) for q in phys]
        roots = physical[0] * m + physical[1] * 2
        leading = phys[0][-1] ** m * phys[1][-1] ** 2
        angular = [0]
        columns = [product(*([n] * i + [d] * (m - i))) for i in range(m + 1)]
        for i in range(1, m + 1):
            for j in range(i):
                if P[i, j]:
                    coeff = -P[i, j] / (2j * (i - j))
                    angular = add(
                        angular,
                        scaled(
                            product(columns[i], [mp.conj(v) for v in columns[j]]), coeff
                        ),
                    )
        value += 2 * mp.re(rational(product(angular, change), roots, leading))
        ref_poly = add(N, V)
        ref_roots = poly_roots(ref_poly)
        M = add(Z, scaled(H, -ref_center))
        cross = [v.imag for v in product([mp.conj(v) for v in M], derivative(M))]
        ref_mass = (C * C + D * D) * rational(cross, ref_roots, ref_poly[-1]) / 2
        value += cinf * ref_mass
        for linear_factor, sign in ((n, 1), (d, -1)):
            for pole in poly_roots(linear_factor):
                if not mp.im(pole):
                    continue
                primitive = -cinf * rational(N, [pole, *ref_roots], ref_poly[-1])
                for (root, k), c in parts.items():
                    i = u.index(-root)
                    physical_leading = phys[i][-1] / cb[i]
                    if k == 1:
                        initial = mp.log((N[0] - root * V[0]) / (-root))
                        primitive += c * (
                            initial * simple(pole, 1)
                            + sum(log_pair(pole, t) for t in physical[i])
                        )
                    else:
                        numerator = product(*([V] * (k - 1)))
                        rat = rational(
                            numerator,
                            [pole, *physical[i] * (k - 1)],
                            physical_leading ** (k - 1),
                        )
                        primitive += (
                            c * (rat - (-root) ** (1 - k) * simple(pole, 1)) / (1 - k)
                        )
                value += sign * mp.im(primitive) / 2
    return mp.re(value) * h1 * h2 * det**2 / mp.pi**2
