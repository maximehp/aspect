"""Continuous exterior feedback of the reduced studio, including arbitrary incident light.

A rational polynomial envelope of the two-point kernel is contracted by analytic
rectangular moments. The two positive full equilibria enclose the physical
Green function. Order controls a proved scalar remainder, never a spatial grid.
"""

import runpy
from fractions import Fraction as Q
from functools import lru_cache
from itertools import count, product
from math import comb, isqrt
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq, fmpq_mpoly_ctx, fmpq_poly

base = runpy.run_path(Path(__file__).with_name("finite-sheet-feedback.py"))
geometry = runpy.run_path(Path(__file__).with_name("sheet-exchange-graph.py"))
ball = base["ball"]
ring = fmpq_mpoly_ctx.get(("u", "v"))
U, V = ring.gens()
one = ring.constant(1)
POLY = fmpq_poly


def fq(x):
    x = Q(x)
    return fmpq(x.numerator, x.denominator)


def upper_root(x):
    if x < 0:
        raise ValueError("Negative squared chart length")
    if not x:
        return Q(0)
    shift = max(0, 64 + (x.denominator.bit_length() - x.numerator.bit_length()) // 2)
    scale = 1 << shift
    r = Q(isqrt((x.numerator * scale**2) // x.denominator) + 1, scale)
    return min(r, (1 + x) / 2) if x < 1 else r


def closest_reg(x, l, h):
    return min(abs(x - l), abs(x - h)) if x < l or x > h else Q(0)


def sqrange(bounds, o, h):
    return (
        h * h + sum(closest_reg(x, l, r) ** 2 for x, (l, r) in zip(o, bounds)),
        h * h + sum(max(abs(x - l), abs(x - r)) ** 2 for x, (l, r) in zip(o, bounds)),
    )


def reciprocal(n, q):
    """P(t) and a uniform relative error for (1-t)^-2, |t| <= q."""
    arg = POLY([0, 1]) / fq(q)
    T = [POLY([1]), arg]
    for _ in range(n + 1):
        T.append(2 * arg * T[-1] - T[-2])
    k = n + 2
    best = None
    for j in range(1, k):
        ratio = T[k].derivative()(1) / T[j].derivative()(1)
        a = 1 / (T[k](1) - ratio * T[j](1))
        b = -a * ratio
        err = abs(a) + abs(b)
        if best is None or err < best[0]:
            best = (err, a * T[k] + b * T[j])
    error, residual = best
    p, rest = divmod(POLY([1]) - residual, POLY([1, -2, 1]))
    if rest:
        raise ArithmeticError("The relative residual lacks its double zero")
    return p, Q(int(error.p), int(error.q))


def margin_for_block(block):
    hub, leaves, _ = block
    rectangles = [s["rect"] for s in leaves]
    pole = [hub["rect"][0][0]] + [
        (min(r[k][0] for r in rectangles) + max(r[k][1] for r in rectangles)) / 2
        for k in (1, 2)
    ]
    scale = geometry["scale_for"](pole, rectangles)

    def square(v):
        a, y, z = [(x - c) / scale for x, c in zip(v, pole)]
        return 1 - (2 * a / (1 + a * a + y * y + z * z)) ** 2

    margin = upper_root(
        max(square(v) for r in rectangles for v in product(*(set(row) for row in r)))
    )
    capture = geometry["capture"](pole, rectangles)
    gain = max(
        capture * Q(rho) * max(Q(t["color"][k]) for t in leaves)
        for k, rho in enumerate(hub["color"])
    )
    return margin, gain


def order_for_block(block, start=2, green_tolerance=None):
    """Select the scalar degree before constructing any matrices.

    green_tolerance is a uniform absolute bound on the difference of the two
    dimensionless wall return operators in supremum norm, for a unit drive.
    """
    q, b = margin_for_block(block)
    if b >= 1 or q >= 1:
        raise ValueError("No uniform positive contraction certificate")
    for n in count(start):
        _, e = reciprocal(n, q)
        if e >= 1:
            continue
        ratio = ((1 + e) / (1 - e)) ** 2
        if ratio * b >= 1:
            continue
        width = (ratio - 1) * b / ((1 - ratio * b) * (1 - b))
        if green_tolerance is None or width <= green_tolerance:
            return n, width


def radial_moments(bounds, origin, height2):
    """Moments in original chart coordinates of Q^-s on a complete rectangle.

    Recurrences first integrate centred monomials. Exponent m denotes 2s.
    Edge primitives carry the algebraic and arctangent terms. The only
    half-integer planar base is the oriented solid angle.
    """
    (l, r), (b, t) = [[z - c for z in pair] for pair, c in zip(bounds, origin)]
    h = height2.sqrt()

    @lru_cache(None)
    def line(axis, side, j, m):
        a, B = (b, t) if axis == 0 else (l, r)
        d = ((l, r) if axis == 0 else (b, t))[side]
        H = height2 + d * d
        if j >= 2:
            return line(axis, side, j - 2, m - 2) - H * line(axis, side, j - 2, m)
        A, E = H + a * a, H + B * B
        if j == 1:
            if m == 2:
                return (E / A).log() / 2
            return (E ** (arb(2 - m) / 2) - A ** (arb(2 - m) / 2)) / (2 - m)
        if m == 2:
            v = H.sqrt()
            return ((B / v).atan() - (a / v).atan()) / v
        if m == 1:
            return (B / H.sqrt()).asinh() - (a / H.sqrt()).asinh()
        if m <= 0:
            if m == 0:
                return B - a
            return (
                B * E ** (arb(-m) / 2)
                - a * A ** (arb(-m) / 2)
                - m * H * line(axis, side, 0, m + 2)
            ) / (1 - m)
        return (
            B * E ** (arb(2 - m) / 2)
            - a * A ** (arb(2 - m) / 2)
            + (m - 3) * line(axis, side, 0, m - 2)
        ) / ((m - 2) * H)

    @lru_cache(None)
    def integral(i, j, m):
        if i or j:
            axis = 0 if i else 1
            p, k, ends = (i, j, (l, r)) if i else (j, i, (b, t))
            if m <= 2:
                raise ArithmeticError("Polynomial exceeds supported radial degree")
            edge = ends[1] ** (p - 1) * line(axis, 1, k, m - 2) - ends[0] ** (
                p - 1
            ) * line(axis, 0, k, m - 2)
            lower = (
                (integral(i - 2, j, m - 2) if axis == 0 else integral(i, j - 2, m - 2))
                if p > 1
                else 0
            )
            return ((p - 1) * lower - edge) / (m - 2)
        if m == 3:
            return (
                sum(
                    s * arb.atan2(x * y, h * (height2 + x * x + y * y).sqrt())
                    for x, y, s in [(l, b, 1), (r, b, -1), (r, t, 1), (l, t, -1)]
                )
                / h
            )
        if m < 4:
            raise ArithmeticError("Unsupported radial base")
        flux = (
            r * line(0, 1, 0, m - 2)
            - l * line(0, 0, 0, m - 2)
            + t * line(1, 1, 0, m - 2)
            - b * line(1, 0, 0, m - 2)
        )
        return (flux + ((m - 4) * integral(0, 0, m - 2) if m > 4 else 0)) / (
            (m - 2) * height2
        )

    @lru_cache(None)
    def unshifted(i, j, m):
        if origin[0].is_zero() and origin[1].is_zero():
            return integral(i, j, m)
        return sum(
            comb(i, a)
            * comb(j, b)
            * origin[0] ** (i - a)
            * origin[1] ** (j - b)
            * integral(a, b, m)
            for a in range(i + 1)
            for b in range(j + 1)
        )

    return unshifted


def bx(bounds):
    return [[ball(z) for z in pair] for pair in bounds]


def terms(polys):
    exps = sorted(set().union(*(z.to_dict() for z in polys)))
    return [tuple(map(int, x)) for x in exps], arb_mat(
        [[arb(z[e]) for z in polys] for e in exps]
    )


def dot_vec(a, b):
    return sum(x * y for x, y in zip(a, b))


class ExteriorExchange:
    def __init__(self, graph, degree, block=None):
        self.degree = degree
        if block is None:
            choices = geometry["candidates"](graph)
            if not choices:
                raise ValueError("No certified separated sheet block")
            block = choices[0]
        target, facing, self.frame = block
        self.wall = (target["receiver"], target["side"])
        self.rho = list(map(Q, target["color"]))
        self.rect = target["rect"]
        self.chart = [1, 2]
        coords = [t["rect"] for t in facing]
        self.c = [self.rect[0][0]] + [
            (min(r[k][0] for r in coords) + max(r[k][1] for r in coords)) / 2
            for k in self.chart
        ]
        self.scale = scale = geometry["scale_for"](self.c, coords)
        self.capture = geometry["capture"](self.c, coords)
        self.faces = []
        D = 1 + U**2 + V**2
        Z = D - 2
        Dpow = [D**i for i in range(degree + 1)]
        self.size = 0
        patches = []
        margins = {}
        basis = {}
        self.bases = []
        for trace, world in zip(facing, coords):
            axis = next(j for j in range(3) if world[j][0] == world[j][1])
            dims = [j for j in range(3) if j != axis]
            sign = int(trace["normal"][axis])
            d = (world[axis][0] - self.c[axis]) / scale
            port = trace["aperture"]
            xb = [tuple((z - self.c[k]) / scale for z in port[k]) for k in self.chart]
            yb = [tuple((z - self.c[k]) / scale for z in world[k]) for k in dims]
            h2 = 1 + d * d
            if axis:
                bounds = yb[0]
                bmax = max(map(abs, yb[1]))
                q2 = 1 - min(2 * a / (h2 + a * a + bmax * bmax) for a in bounds) ** 2
            else:
                q2 = 1 - (2 * d / (h2 + sum(max(x * x for x in r) for r in yb))) ** 2
            q = upper_root(q2)
            support = (axis, d, sign, tuple(xb))
            margins[support] = max(q, margins.get(support, Q(0)))
            patches.append((trace, support, dims, yb))
        for trace, support, dims, yb in patches:
            axis, d, sign, xb = support
            q = margins[support]
            h2 = 1 + d * d
            if support in basis:
                self.faces.append(
                    dict(basis[support], owner=trace["receiver"], trace=trace, yb=yb)
                )
                continue
            p, err = reciprocal(degree, q)
            pol = []
            features = []
            if axis:
                X = [U, V]
                f = axis - 1
                e = 1 - f
                for h in range(degree + 1):
                    dp = sum(
                        (
                            p[k] * comb(k, h) * Z ** (k - h) * Dpow[degree - k]
                            for k in range(h, degree + 1)
                        ),
                        0 * one,
                    )
                    for j in range(h + 1):
                        pol.append(
                            4
                            * sign
                            * (X[f] - fq(d))
                            * comb(h, j)
                            * dp
                            * (4 * fq(d) * X[f] - 2 * Z) ** (h - j)
                            * (4 * X[e]) ** j
                        )
                        features.append((1, j, h + 2))
                gain = Q(1)
            else:
                # r=1/H, u=y/H, v=z/H on the source obey
                # (1+d²)r²=r-u²-v². Horner reduction leaves at most
                # (n+1)² rational functions for an entire parallel face.
                coeff = {(0, 0, 0): ring.constant(p[degree])}
                for k in range(degree - 1, -1, -1):
                    out = {}

                    def accum(key, value):
                        out[key] = out.get(key, 0 * one) + value

                    for (i, j, r), v in coeff.items():
                        accum((i, j, r), Z * v)
                        accum((i + 1, j, r), 4 * U * v)
                        accum((i, j + 1, r), 4 * V * v)
                        y = -2 * Z * v
                        if r == 0:
                            accum((i, j, 1), y)
                        else:
                            y /= fq(h2)
                            accum((i, j, 1), y)
                            accum((i + 2, j, 0), -y)
                            accum((i, j + 2, 0), -y)
                    accum((0, 0, 0), p[k] * Dpow[degree - k])
                    coeff = out
                gain = d
                for (i, j, h), v in sorted(coeff.items()):
                    pol.append(-4 * fq(sign * d) * v)
                    features.append((i, j, i + j + h + 2))
            exps, coef = terms(pol)
            self.faces.append(
                dict(
                    owner=trace["receiver"],
                    trace=trace,
                    axis=axis,
                    dims=dims,
                    sign=sign,
                    d=d,
                    xb=xb,
                    yb=yb,
                    q=q,
                    err=err,
                    exps=exps,
                    coef=coef,
                    pol=pol,
                    features=features,
                    gain=gain,
                    offset=self.size,
                )
            )
            basis[support] = self.faces[-1]
            self.bases.append(self.faces[-1])
            self.size += len(features)
        self.lamp = [
            (Q(z) - a) / scale for z, a in zip(self.local(graph["lamp"]), self.c)
        ]
        self.intensity = list(map(Q, graph["intensity"]))
        self.Xlamp = target["lamp"]
        if self.Xlamp not in ("clear", "zero"):
            raise ValueError("Unclassified exterior lamp")
        self.xgram = arb_mat(self.size, self.size)
        self.ygram = []
        self.err = max(t["err"] for t in self.faces)
        for s in self.faces:
            M = radial_moments(bx(s["yb"]), [arb(0), arb(0)], ball(1 + s["d"] ** 2))
            self.ygram.append(
                arb_mat(
                    [
                        [
                            M(i + k, j + l, 2 * (p + q)) * ball(s["gain"] ** 2)
                            for k, l, q in s["features"]
                        ]
                        for i, j, p in s["features"]
                    ]
                )
            )
        for i, s in enumerate(self.bases):
            for t in self.bases[: i + 1]:
                bounds = [
                    (max(a, c), min(b, d)) for (a, b), (c, d) in zip(s["xb"], t["xb"])
                ]
                if any(a >= b for a, b in bounds):
                    continue
                M = radial_moments(bx(bounds), [arb(0), arb(0)], arb(1))
                m = 4 * degree + 8
                block = (
                    s["coef"].transpose()
                    * arb_mat(
                        [
                            [M(a + c, b + d, m) for c, d in t["exps"]]
                            for a, b in s["exps"]
                        ]
                    )
                    * t["coef"]
                    / arb.pi() ** 2
                )
                for a, b in product(
                    range(len(s["features"])), range(len(t["features"]))
                ):
                    self.xgram[s["offset"] + a, t["offset"] + b] = self.xgram[
                        t["offset"] + b, s["offset"] + a
                    ] = block[a, b]

    def local(self, p):
        return geometry["coordinate"](p, self.frame)

    def wall_polynomials(self, p):
        p = self.local(p)
        if any(not l <= x <= h for x, (l, h) in zip(p, self.rect)):
            raise ValueError("Outside hub")
        uv = [(p[k] - self.c[k]) / self.scale for k in self.chart]
        u, v = map(ball, uv)
        D = 1 + u * u + v * v
        den = arb.pi() * D ** (self.degree + 2)
        for s in self.bases:
            within = all(l <= x <= h for x, (l, h) in zip(uv, s["xb"]))
            if not within or (s["axis"] and uv[s["axis"] - 1] == s["d"]):
                yield s, None
            else:
                yield s, arb_mat([[u**i * v**j / den for i, j in s["exps"]]])

    def at_wall(self, p):
        result = []
        for s, monomials in self.wall_polynomials(p):
            result.extend(
                (monomials * s["coef"]).entries()
                if monomials is not None
                else [arb(0)] * len(s["features"])
            )
        return arb_mat([result])

    def at_face(self, i, p):
        s = self.faces[i]
        p = self.local(p)
        if Q(p[s["axis"]]) != self.c[s["axis"]] + s["d"] * self.scale:
            raise ValueError("Off the outer face")
        a, b = [(Q(p[k]) - self.c[k]) / self.scale for k in s["dims"]]
        if any(not l <= x <= r for x, (l, r) in zip((a, b), s["yb"])):
            raise ValueError("Outside outer face")
        a, b = ball(a), ball(b)
        H = ball(1 + s["d"] ** 2) + a * a + b * b
        return arb_mat(
            [[ball(s["gain"]) * a**i * b**j / H**p for i, j, p in s["features"]]]
        )


def ratio_range(bounds, h2, o, b2):
    """Extrema of the two positive squared distances by separated quadratic tests."""
    A = sqrange(bounds, [0, 0], Q(0))
    B = sqrange(bounds, o, Q(0))
    lo, hi = (B[0] + b2) / (A[1] + h2), (B[1] + b2) / (A[0] + h2)

    def extent(c):
        low = high = b2 - c * h2
        for (a, b), d in zip(bounds, o):
            xs = [a, b]
            if c != 1 and a < d / (1 - c) < b:
                xs.append(d / (1 - c))
            vals = [(x - d) ** 2 - c * x * x for x in xs]
            low += min(vals)
            high += max(vals)
        return low, high

    l, r = lo, hi
    for _ in range(36):
        v = (l + r) / 2
        if extent(v)[0] >= 0:
            l = v
        else:
            r = v
    low = l
    l, r = lo, hi
    for _ in range(36):
        v = (l + r) / 2
        if extent(v)[1] <= 0:
            r = v
        else:
            l = v
    return low, r


def shifted_table(bounds, o, H, m2, exps):
    shifted = [[v - c for v in row] for row, c in zip(bounds, o)]
    J = radial_moments(shifted, [arb(0), arb(0)], H)
    # A triangular list avoids asking the recurrence for unused high degrees.
    pre = {}

    def translated(i, j):
        if (i, j) not in pre:
            pre[i, j] = sum(
                comb(i, k) * o[0] ** (i - k) * J(k, j, m2) for k in range(i + 1)
            )
        return pre[i, j]

    return [
        sum(comb(j, k) * o[1] ** (j - k) * translated(i, k) for k in range(j + 1))
        for i, j in exps
    ]


def lamp_vector(bounds, h2, lamp_uv, lamp_h, m, exps, coef, relative=Q(1, 2**50)):
    # cA and B enter a normalized beta(m,3/2) average, t=u².
    # The quadrature evaluates only the positive auxiliary distance mixture.
    b2 = lamp_h**2
    lo, hi = ratio_range(bounds, h2, lamp_uv, b2)
    c = upper_root(lo * hi)
    q = max(abs((t - c) / (t + c)) for t in (lo, hi))
    g = ball(q)
    r = g / (1 + (1 - g * g).sqrt())
    twice = 2 * m + 3
    p = arb(twice) / 2
    error = 2 * ((1 + r * r) * (1 + g)) ** p
    deg = 0
    while True:
        error *= r * (deg + twice) / (deg + 1)
        ratio = r * (deg + 1 + twice) / (deg + 2)
        if ratio < 1 and error / (1 - ratio) < ball(relative):
            break
        deg += 1
    # Degree in u is 2k+2m; the rule has positive weights and is exact
    # to this degree. The relative error is uniform over the physical box.
    count = deg + m + 1
    normalization = 2 * Q(3, 2)
    for j in range(1, m):
        normalization *= Q(2 * j + 3, 2 * j)
    result = arb_mat(len(exps), 1)
    boundsball = bx(bounds)
    L = list(map(ball, lamp_uv))
    norm = ball(normalization * c**m)
    for node, w in base["rule"](count, ctx.prec):
        u = (1 + node) / 2
        t = u * u
        a = (1 - t) * ball(c)
        k = a + t
        o = [t * z / k for z in L]
        H = (a * ball(h2) + t * ball(b2)) / k + a * t * sum(z * z for z in L) / k**2
        coeff = w / 2 * norm * t * (1 - t) ** (m - 1) / k**p
        vals = shifted_table(boundsball, o, H, twice, exps)
        result += arb_mat([[z * coeff] for z in vals])
    return coef.transpose() * result, count


def emission_vector(face, exps, coef, degree, scale, c, frame):
    # Use the exact single radial denominator of the separated source basis.
    # For the actual spatial ceiling the only source monomials are constant,
    # linear and quadratic. Higher radial moments can use the endpoint law below.
    tr = face["trace"]
    H = 1 + face["d"] ** 2
    bounds = face["yb"]
    if not tr["emission"]:
        return [arb_mat(coef.ncols(), 1) for _ in range(3)]
    S = [0 * one for _ in range(3)]
    world = [ring.constant(fq(z - Q(v))) for z, v in zip(c, tr["center"])]
    world[face["dims"][0]] += fq(scale) * U
    world[face["dims"][1]] += fq(scale) * V
    world[face["axis"]] += fq(scale * face["d"])
    world = [
        sum((fq(frame[k][j]) * world[k] for k in range(3)), 0 * one) for j in range(3)
    ]
    for term in tr["emission"]:
        poly = one
        for z, k in zip(world, term["powers"]):
            poly *= z**k
        for i, w in enumerate(term["rgb"]):
            S[i] += fq(Q(w)) * poly
    M = rectangle_general_moments(bounds, H, degree + 2)
    return [
        coef.transpose()
        * arb_mat(
            [
                [
                    sum(
                        arb(w) * M(a + int(i), b + int(j))
                        for (i, j), w in poly.to_dict().items()
                    )
                ]
                for a, b in exps
            ]
        )
        for poly in S
    ]


def rectangle_general_moments(bounds, H, m):
    """A single, positive radial denominator, including polynomial numerators."""
    # All but the last two total degrees are already elementary recurrences.
    pair = bx(bounds)
    moments = radial_moments(pair, [arb(0), arb(0)], ball(H))
    rect = runpy.run_path(Path(__file__).with_name("rectangle-polynomial.py"))

    @lru_cache(None)
    def J(i, j):
        if i + j <= 2 * m - 3:
            return moments(i, j, 2 * m)
        sq = [(closest_reg(0, *row) ** 2, max(z * z for z in row)) for row in bounds]
        mids = [Q(x + y, 2) for x, y in sq]
        C = H + sum(mids)
        q = ball(sum(y - x for x, y in sq) / (2 * C))
        term = arb(1)
        n = 0
        while True:
            term *= q * (m + n) / (n + 1)
            ratio = q * (m + n + 1) / (n + 2)
            if ratio < 1 and term / (1 - ratio) < arb(2) ** (-ctx.prec // 2):
                break
            n += 1
        A, B = [
            rect["interval_moments"](*row, k, mid, C, n)
            for row, k, mid in zip(bounds, [i, j], mids)
        ]
        val = sum(
            comb(m + k - 1, k) * sum(comb(k, l) * A[l] * B[k - l] for l in range(k + 1))
            for k in range(n + 1)
        )
        mag = 1
        for (a, b), k in zip(bounds, [i, j]):
            mag *= (b - a) * max(abs(a), abs(b)) ** k
        return (val + arb(0, (ball(mag) * term / (1 - ratio)).abs_upper())) / ball(C**m)

    return J


class PreparedExterior:
    def __init__(
        self, group, supplied=True, channels=(0, 1, 2), source_precision=Q(1, 2**40)
    ):
        self.g = group
        self.models = {}
        self.wallFields = {}
        self.sourceNodes = []
        n = group.degree
        # The positive mixing approximation can differ on overlapping strips.
        # Each strip multiplies a nonnegative finite two-point kernel. All
        # later propagation is positive, so a common relative enclosure bounds
        # the entire scattered response, including the first forcing term.
        self.source_error = source_precision
        xb = [arb_mat(group.size, 1) for _ in range(3)]
        yb = [arb_mat(group.size, 1) for _ in range(3)]
        seen = set()
        for i, s in enumerate(group.faces):
            R = len(s["features"])
            offset = s["offset"]
            if not supplied:
                break
            if group.Xlamp == "clear" and offset not in seen:
                seen.add(offset)
                v, k = lamp_vector(
                    s["xb"],
                    Q(1),
                    group.lamp[1:],
                    group.lamp[0],
                    n + 2,
                    s["exps"],
                    s["coef"],
                    source_precision,
                )
                self.sourceNodes.append(k)
                for channel in channels:
                    factor = (
                        ball(
                            group.intensity[channel]
                            * group.rho[channel]
                            * group.lamp[0]
                            / group.scale**2
                        )
                        / arb.pi()
                    )
                    for j in range(R):
                        xb[channel][offset + j, 0] = v[j, 0] * factor
            trace = s["trace"]
            if trace["lamp"] == "unclassified":
                raise ValueError("Unclassified external supply")
            if trace["lamp"] == "zero" and not trace["emission"]:
                continue
            H = 1 + fq(s["d"] ** 2) + U * U + V * V
            exps, coef = terms(
                [
                    fq(s["gain"]) * U**i * V**j * H ** (n + 2 - m)
                    for i, j, m in s["features"]
                ]
            )
            emission = emission_vector(
                s, exps, coef, n, group.scale, group.c, group.frame
            )
            if trace["lamp"] == "clear":
                h = s["sign"] * (group.lamp[s["axis"]] - s["d"])
                lamp, k = lamp_vector(
                    s["yb"],
                    1 + s["d"] ** 2,
                    [group.lamp[k] for k in s["dims"]],
                    h,
                    n + 2,
                    exps,
                    coef,
                    source_precision,
                )
                self.sourceNodes.append(k)
                for channel in channels:
                    emission[channel] += lamp * ball(
                        h
                        * Q(trace["color"][channel])
                        * group.intensity[channel]
                        / group.scale**2
                    )
            for channel in channels:
                for j in range(R):
                    yb[channel][offset + j, 0] += emission[channel][j, 0]
        ident = arb_mat(group.size, group.size)
        for i in range(group.size):
            ident[i, i] = 1
        for k in channels:
            # Rational upper bound from the half-capture physical proof.
            gain = (
                group.rho[k]
                * max(Q(s["trace"]["color"][k]) for s in group.faces)
                * group.capture
            )
            if group.err >= 1 or gain * ((1 + group.err) / (1 - group.err)) ** 2 >= 1:
                raise ArithmeticError("Order cannot certify the upper equilibrium")
            for side in (-1, 1):
                c = 1 / (1 - side * group.err)
                Vg = arb_mat(group.size, group.size)
                for i, s in enumerate(group.faces):
                    factor = ball(c * c * group.rho[k] * Q(s["trace"]["color"][k]))
                    R = len(s["features"])
                    offset = s["offset"]
                    gram = group.ygram[i] * factor
                    for j, l in product(range(R), repeat=2):
                        Vg[offset + j, offset + l] += gram[j, l]
                resolvent = (ident - Vg * group.xgram).solve(Vg)
                if not all(v.is_finite() for v in resolvent.entries()):
                    raise ArithmeticError("Unresolved finite moment system")
                first = yb[k] * ball(c * group.rho[k])
                outgoing = first + resolvent * (xb[k] + group.xgram * first)
                incident = xb[k] + group.xgram * outgoing
                self.models[k, side] = resolvent, outgoing, incident, c
                self.wallFields[k, side] = [
                    s["coef"]
                    * arb_mat(
                        [
                            [outgoing[s["offset"] + j, 0]]
                            for j in range(len(s["features"]))
                        ]
                    )
                    for s in group.bases
                ]

    def drive(self, position, member):
        """Coefficient vector of a unit incident area measure, on either part."""
        if member is None:
            return self.g.at_wall(position).transpose()
        leaf = self.g.faces[member]
        offset = leaf["offset"]
        v = arb_mat(self.g.size, 1)
        for j, x in enumerate(self.g.at_face(member, position).entries()):
            v[offset + j, 0] = x
        return v

    def green(self, p, q, k=0, receiver=None, source=None):
        """All exchanges after an incident drive, excluding the identity delta."""
        g = self.g
        u = self.drive(p, receiver).transpose()
        v = self.drive(q, source)
        vals = []
        for side in (-1, 1):
            M, _, _, c = self.models[k, side]
            if source is None:
                x = M * v
                if receiver is not None:
                    x = v + g.xgram * x
            else:
                x = v * ball(c * g.rho[k])
                x = x + M * (g.xgram * x)
                if receiver is not None:
                    x = g.xgram * x
            if receiver is not None:
                x = x * ball(c * Q(g.faces[receiver]["trace"]["color"][k]))
            vals.append((u * x)[0, 0] / ball(g.scale**2))
        return bracket(vals)

    def feedback(self, p, q, k=0):
        return self.green(p, q, k)

    def reflected_power(self, member, k):
        g = self.g
        if member is None:
            totals = [arb(0), arb(0)]
            for j, s in enumerate(g.bases):
                J = radial_moments(bx(s["xb"]), [arb(0), arb(0)], arb(1))
                vec = arb_mat([[J(i, k, 2 * g.degree + 4) for i, k in s["exps"]]])
                for i, side in enumerate((-1, 1)):
                    totals[i] += (
                        (vec * self.wallFields[k, side][j])[0, 0]
                        * ball(g.scale**2 / (1 - side * self.source_error))
                        / arb.pi()
                    )
            return bracket(totals)
        s = g.faces[member]
        offset = s["offset"]
        vals = []
        J = radial_moments(bx(s["yb"]), [arb(0), arb(0)], ball(1 + s["d"] ** 2))
        integral = [
            J(i, j, 2 * m) * ball(s["gain"] * g.scale**2) for i, j, m in s["features"]
        ]
        for side in (-1, 1):
            _, _, incident, c = self.models[k, side]
            mass = dot_vec(
                integral, [incident[offset + j, 0] for j in range(len(integral))]
            )
            vals.append(
                mass
                * ball(c * Q(s["trace"]["color"][k]) / (1 - side * self.source_error))
            )
        return bracket(vals)

    def scattered(self, p, k=0, face=None):
        vals = []
        for side in (-1, 1):
            _, out, incident, c = self.models[k, side]
            if face is None:
                z = sum(
                    (
                        (row * poly)[0, 0]
                        for (_, row), poly in zip(
                            self.g.wall_polynomials(p), self.wallFields[k, side]
                        )
                        if row is not None
                    ),
                    arb(0),
                )
            else:
                i = face
                R = len(self.g.faces[i]["features"])
                offset = self.g.faces[i]["offset"]
                z = dot_vec(
                    self.g.at_face(i, p).entries(),
                    [incident[offset + j, 0] for j in range(R)],
                ) * ball(c * Q(self.g.faces[i]["trace"]["color"][k]))
            vals.append(z / ball(1 - side * self.source_error))
        return bracket(vals)


def bracket(vals):
    if vals[0].lower() > vals[1].upper() or vals[1].upper() < 0:
        raise ArithmeticError("Inconsistent positive inverse")
    return max(arb(0), vals[0].lower()).union(vals[1].upper())
