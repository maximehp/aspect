"""Directed independent spatial cubature for the native source moment law.

Only this verifier uses spatial quadrature. Exactness on polynomials and a
complex ellipse bound include its error over each complete real rectangle.
"""

from functools import lru_cache

from flint import acb, arb, arb_poly


@lru_cache(maxsize=128)
def rule(n, bits):
    return [arb.legendre_p_root(n, k, weight=True) for k in range(n)]


def coefficients(p):
    a, b = p.degrees()
    rows = [[arb(0) for j in range(b + 1)] for i in range(a + 1)]
    for (i, j), c in p.to_dict().items():
        rows[i][j] = arb(c)
    return [arb_poly(row) for row in rows]


def check(law, m, tol):
    from flint import acb_poly, ctx

    bands, num, den = law
    fn = [coefficients(p) for p in (num, *den)]
    cf = [[acb_poly(x.coeffs()) for x in rows] for rows in fn]
    value = arb(0)

    def arc(branch, lo, hi, anchor, goal):
        U, V, W, _ = m["edges"]["segment"](branch, lo, hi)
        J = V.derivative() * W - V * W.derivative()
        Uc, Vc, Wc, Jc = [acb_poly(p.coeffs()) for p in (U, V, W, J)]

        def magnitude(t, s):
            w = Wc(t)
            v = Vc(t) / w
            delta = (Uc(t) / w - anchor) / 2
            u = anchor + (s + 1) * delta

            def horner(row):
                out = acb(0)
                for coef in reversed(row):
                    out = out * u + coef(v)
                return out

            n, A, B, G = [horner(row) for row in cf]
            if not all(p.real > 0 for p in (A, B, G)):
                return None
            M = (n * delta * Jc(t) / w**2).abs_upper() / (
                A.real.lower() ** arb("1.5")
                * B.real.lower() ** 2
                * G.real.lower().sqrt()
                * arb.pi()
            )
            return M if M.is_finite() else None

        def box(t, s, dt, ds, goal, depth):
            # Each normalised real variable has a Bernstein ellipse of radius
            # two, with real semiaxis 5/4 and imaginary semiaxis 3/4.
            C = lambda x, d: acb(x + arb(0, 5 * d / 4), arb(0, 3 * d / 4))
            Mt = magnitude(C(t, dt), acb(s + arb(0, ds)))
            Ms = magnitude(acb(t + arb(0, dt)), C(s, ds))
            if Mt is None or Ms is None:
                if depth >= 28:
                    raise ArithmeticError("Complex source-domain enclosure unresolved")
                if depth % 2 == 0:
                    return sum(
                        box(t + i * dt / 2, s, dt / 2, ds, goal / 2, depth + 1)
                        for i in (-1, 1)
                    )
                return sum(
                    box(t, s + i * ds / 2, dt, ds / 2, goal / 2, depth + 1)
                    for i in (-1, 1)
                )
            err = 32 * (Mt + Ms) * dt * ds
            n = 0
            while not err < goal:
                n += 1
                err /= 4
            if n == 0:
                return arb(0, (4 * min(Mt, Ms) * dt * ds).abs_upper())
            nodes = rule(n, ctx.prec)
            total = arb(0)
            for x, wx in nodes:
                z = t + dt * x
                w = W(z)
                v = V(z) / w
                delta = (U(z) / w - anchor) / 2
                rows = [arb_poly([p(v) for p in row]) for row in fn]
                line = arb(0)
                for y, wy in nodes:
                    u = anchor + (1 + s + ds * y) * delta
                    N, A, B, G = [p(u) for p in rows]
                    line += wy * N / (A * A.sqrt() * B**2 * G.sqrt())
                total += wx * line * delta * J(z) / w**2
            return total * dt * ds / arb.pi() + arb(0, err.abs_upper())

        return box(arb(0), arb(0), arb(1), arb(1), goal, 0)

    count = 2 * sum(len(spans) for _, _, spans in bands)
    for lower, upper, spans in bands:
        if not spans:
            continue
        lo, hi = [m["moments"]["point"](x) for x in (lower, upper)]
        for left, right in spans:
            centers = []
            for branch in (left, right):
                U, V, W, _ = m["edges"]["segment"](branch, lo, hi)
                centers.append(U[0] / W[0])
            anchor = ((centers[0] + centers[1]) / 2).mid()
            value += arc(right, lo, hi, anchor, tol / count) - arc(
                left, lo, hi, anchor, tol / count
            )
    if not value.is_finite() or value.rad() > 2 * tol:
        raise ArithmeticError("Incomplete directed source-area check")
    return value
