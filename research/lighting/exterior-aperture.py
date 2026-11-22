"""Contract the exterior Green function into a remaining room equation.

The fixed conformal pole is common to all endpoints. A physical aperture,
including native conic boundaries and holes, needs a single table of rational
area moments. Orders refer to scalar inverse-distance envelopes.
"""

import runpy
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, lcm
from pathlib import Path
from flint import acb, acb_mat, acb_poly, arb, arb_mat, arb_poly, arb_series, ctx

here = Path(__file__).resolve().parent
model = runpy.run_path(here / "exterior-resolvent.py")
conic = runpy.run_path(here / "conic-lamp.py")
domain = conic["domain"]
ball, fq, U, V, D = (
    model["ball"],
    model["fq"],
    model["U"],
    model["V"],
    1 + model["U"] ** 2 + model["V"] ** 2,
)


def clip(points, k, level, sign):
    out = []
    for a, b in zip(points, points[1:] + points[:1]):
        A, B = sign * (a[k] - level), sign * (b[k] - level)
        if A >= 0:
            out.append(a)
        if A * B < 0:
            out.append(tuple(x + (y - x) * A / (A - B) for x, y in zip(a, b)))
    return out


def contours(group, scene, receiver, box):
    for cell in receiver["cells"]:
        weight=cell.get("weight",1)
        P = [tuple(Q(int(z), int(v[3])) for z in v[:3]) for v in cell["poly"]]
        # Clip in the hub chart, then map its clipped triangles back into
        # authored world space for the native solid incidence certificates.
        P = [tuple(group.local(v)) for v in P]
        for k, (l, r) in enumerate(box, 1):
            P = clip(
                clip(P, k, group.c[k] + group.scale * l, 1),
                k,
                group.c[k] + group.scale * r,
                -1,
            )
        det = sum(a[1] * b[2] - a[2] * b[1] for a, b in zip(P, P[1:] + P[:1]))
        if not det:
            continue
        if det < 0:
            P.reverse()
        normalized = [[(z - c) / group.scale for z, c in zip(v, group.c)] for v in P]
        if not cell["cuts"]:
            for a, b in zip(normalized, normalized[1:] + normalized[:1]):
                if a == b:
                    continue
                yield tuple(
                    arb_poly([ball((a[j] + b[j]) / 2), ball((b[j] - a[j]) / 2)])
                    for j in (1, 2)
                ) + (arb_poly([1]), True, weight)
            continue
        for j in range(1, len(P) - 1):
            tri = [P[0], P[j], P[j + 1]]
            if (tri[1][1] - tri[0][1]) * (tri[2][2] - tri[0][2]) == (
                tri[1][2] - tri[0][2]
            ) * (tri[2][1] - tri[0][1]):
                continue
            hom = []
            for v in tri:
                v = [sum(v[i] * group.frame[i][k] for i in range(3)) for k in range(3)]
                w = lcm(*(z.denominator for z in v))
                hom.append([*(int(z * w) for z in v), w])
            legs = [
                domain["make_leg"](scene["solids"][c["owner"]], c["eye"], hom)
                for c in cell["cuts"]
            ]
            bands, _ = domain["aperture"](legs)
            for x,y,w,line,sign in conic["edges"](
                [normalized[0], normalized[j], normalized[j + 1]], 0, bands
            ):
                yield x,y,w,line,sign*weight


def even_integral(k):
    return arb(0) if k % 2 else arb(2) / (1 - k * k)


def scalar_moments(W, P, power, count):
    """Integrate all t^k/(W P^power) by one analytic endpoint functional."""
    tol = arb(2) ** (-ctx.prec // 2)
    for rad in [8, 4, 2, arb(3) / 2]:
        lower = [
            p[0].lower() - sum(abs(p[i]) * rad**i for i in range(1, len(p)))
            for p in (W, P)
        ]
        if all(l > 0 for l in lower):
            break
    else:
        rad = None
    if rad:
        error = 2 / (lower[0] * lower[1] ** power * (rad - 1))
        k = 0
        while not error < tol:
            k += 1
            error /= rad
        cap = ctx.cap
        try:
            ctx.cap = k + 1
            series = (arb_series(W.coeffs()) * arb_series(P.coeffs()) ** power).inv()
            re = arb_poly([series[i] for i in range(k, -1, -1)])
            weights = arb_poly(
                [arb(2) / (j + 1) if not j % 2 else 0 for j in range(k + count + 1)]
            )
            values = re * weights
            return [values[k + j] + arb(0, error.abs_upper()) for j in range(count + 1)]
        finally:
            ctx.cap = cap
    wl = conic["bernstein"](W).lower()
    if not wl > 0:
        raise ArithmeticError("Unresolved chart denominator")
    w, d, e, mag = conic["expand"](W, arb(1), wl, tol)
    p, f, g, mp = conic["expand"](P, arb(power), wl**2, tol)
    den = d + f
    poly = w * p
    weights = arb_poly(
        [even_integral(j - den - count) for j in range(2 * den + 2 * count + 1)]
    )
    # A symmetric Laurent polynomial contracts each Fourier shift with
    # the elementary integral of its Chebyshev mode.
    series = poly * weights
    shifts = [series[2 * den + count + j] for j in range(count + 1)]
    err = 2 * (e * mp + g * (mag + e))
    return [
        sum(comb(k, l) * shifts[abs(k - 2 * l)] for l in range(k + 1)) / (1 << k)
        + arb(0, err.abs_upper())
        for k in range(count + 1)
    ]


def aperture_table(edges, m):
    L = m - 2
    flux = acb_mat(L + 1, L + 1)
    for x, y, W, line, sign in edges:
        if line:
            # Exact straight chord; the conic chart can use a nonlinear
            # parameter even for a line. Its endpoints determine the same edge.
            pairs = [(p(-1) / W(-1), p(1) / W(1)) for p in (x, y)]
            x, y = [arb_poly([(a + b) / 2, (b - a) / 2]) for a, b in pairs]
            W = arb_poly([1])
        z = acb_poly([acb(x[k], y[k]) for k in range(max(len(x), len(y)))])
        zb = acb_poly([c.conjugate() for c in z])
        w = acb_poly(W)
        numerator = zb * (z.derivative() * w - z * w.derivative())
        if not len(numerator):
            continue
        p = x * x + y * y + W * W
        degree = max(z.degree(), w.degree()) * L
        vals = scalar_moments(W, p, m - 1, 2 * degree + numerator.degree())
        coeff = [
            sum(c * vals[i + k] for k, c in enumerate(numerator)) * (sign / acb(0, 2))
            for i in range(2 * degree + 1)
        ]
        basis = [z**a * w ** (L - a) for a in range(L + 1)]
        B = acb_mat([[poly[i] for poly in basis] for i in range(degree + 1)])
        hankel = acb_mat(
            [[coeff[i + j] for i in range(degree + 1)] for j in range(degree + 1)]
        )
        flux += B.transpose() * hankel * B.conjugate()
    result = acb_mat(L + 1, L + 1)
    for b in range(L, -1, -1):
        for a in range(b + 1):
            z = (flux[a, b] + ((L - b) * result[a + 1, b + 1] if b < L else 0)) / (
                b + 1
            )
            if a == b:
                if not z.imag.contains(0):
                    raise ArithmeticError("Inconsistent oriented area")
                z = acb(z.real)
            result[a, b] = z
            result[b, a] = z.conjugate()
    return result


@lru_cache(None)
def complex_monomial(i, j):
    # (z+zbar)^i (z-zbar)^j times (-i)^j / 2^(i+j)
    return tuple(
        (
            sum(
                comb(i, a) * comb(j, k - a) * (-1) ** (j - k + a)
                for a in range(max(0, k - j), min(i, k) + 1)
            ),
            i + j - k,
            k,
        )
        for k in range(i + j + 1)
    )


def complex_coeffs(poly):
    out = {}
    for (ii, jj), c in poly.to_dict().items():
        i, j = int(ii), int(jj)
        for v, b, a in complex_monomial(i, j):
            key = a, b
            real, imag = out.get(key, (0, 0))
            z = c * v / (1 << (i + j))
            out[key] = (real + [z, 0, -z, 0][j % 4], imag + [0, -z, 0, z][j % 4])
    return {key: acb(arb(a), arb(b)) for key, (a, b) in out.items() if a or b}


class ExteriorRoomCoupling:
    def __init__(self, group):
        self.g = group
        self.coeff = []
        for s in group.bases:
            polys = [complex_coeffs(p) for p in s["pol"]]
            keys = sorted(set().union(*polys))
            self.coeff.append(
                (keys, acb_mat([[p.get(k, 0) for p in polys] for k in keys]))
            )

    def receiver(self, scene, rec):
        g = self.g
        n = g.degree
        eye = [(Q(v) - c) / g.scale for v, c in zip(g.local(rec["p"]), g.c)]
        a, y, z = eye
        if a < 0:
            raise ValueError("Receiver behind exterior sheet")
        m = 2 * n + 4
        if not rec["cells"] or not a:
            return arb_mat(1, g.size), Q(0), 0
        H = 1 + a * a + y * y + z * z
        q = model["upper_root"](1 - (2 * a / H) ** 2)
        p, err = model["reciprocal"](n, q)
        if err >= 1:
            raise ArithmeticError("Positive receiver envelope unresolved")
        G = 4 * (fq(y) * U + fq(z) * V) + fq(H - 2) * (D - 2)
        N = g.local(rec["normal"])
        norm = ball(sum(i * i for i in N)).sqrt()
        height = fq(N[1]) * (U - fq(y)) + fq(N[2]) * (V - fq(z)) - fq(N[0] * a)
        poly = (
            fq(4 * a / H**2)
            * height
            * sum(p[k] * G**k * D ** (n - k) / fq(H**k) for k in range(n + 1))
        )
        cc = complex_coeffs(poly)
        vector = []
        arcs = 0
        tables = {}
        for i, s in enumerate(g.bases):
            bounds = tuple(s["xb"])
            if bounds not in tables:
                edges = list(contours(g, scene, rec, bounds))
                arcs += len(edges)
                tables[bounds] = aperture_table(edges, m) if edges else None
            mat = tables[bounds]
            if mat is None:
                vector.extend([arb(0)] * len(s["features"]))
                continue
            keys, coef = self.coeff[i]
            M = (
                acb_mat(
                    [
                        [
                            sum(t * mat[u + j, v + k] for (j, k), t in cc.items())
                            for u, v in keys
                        ]
                    ]
                )
                * coef
            )
            if any(not t.imag.contains(0) for t in M.entries()):
                raise ArithmeticError("Complex aperture moment mismatch")
            vector.extend(t.real / (norm * arb.pi() ** 2) for t in M.entries())
        return arb_mat([vector]), err, arcs


def outer_source(prepared, row, k):
    v, err, _ = row
    vals = [
        (v * prepared.models[k, side][1])[0, 0]
        / model["ball"]((1 - side * err) * (1 - side * prepared.source_error))
        for side in (-1, 1)
    ]
    return model["bracket"](vals)


def incident_kernel(prepared, row, wall_point, k):
    v, err, _ = row
    y = prepared.g.at_wall(wall_point)
    vals = [
        (v * prepared.models[k, side][0] * y.transpose())[0, 0]
        / model["ball"]((1 - side * err) * prepared.g.scale**2)
        for side in (-1, 1)
    ]
    return model["bracket"](vals)


def room_kernel(prepared, a, b, k):
    x, e, _ = a
    y, f, _ = b
    vals = [
        (x * prepared.models[k, side][0] * y.transpose())[0, 0]
        / model["ball"]((1 - side * e) * (1 - side * f) * prepared.g.scale**2)
        for side in (-1, 1)
    ]
    return model["bracket"](vals)
