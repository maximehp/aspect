"""Directed source moments of algebraic visibility boundaries.

A root branch rational over a constant algebraic extension needs only
polynomial and logarithmic endpoint evaluations. On a longitudinal chart
the remaining quadratic branch gives a square root of a polynomial of
degree at most four. It carries a single elliptic radical independent of
the monomial degree.
"""

from pathlib import Path
import runpy
from fractions import Fraction as Q
from math import comb
from flint import arb, arb_poly, fmpq_poly, ctx

root = Path(__file__).resolve().parent
edge = runpy.run_path(root / "rational-edge-period.py")


def univariate(p):
    rows = p.to_dict()
    out = []
    for i in range(p.degrees()[0] + 1):
        vals = {j: c for (k, j), c in rows.items() if k == i}
        out.append(fmpq_poly([vals.get(j, 0) for j in range(max(vals, default=0) + 1)]))
    return out


def root_form(s, p, branch, lo, hi):
    a = univariate(p)
    if len(a) == 2:
        return -arb_poly(a[0]), None, None, arb_poly(a[1])
    if len(a) != 3:
        raise ValueError("Higher-degree vertical root requires a different curve chart")
    c, b, a = a
    disc = b * b - 4 * a * c
    if not disc:
        raise ValueError("Repeated branch not squarefree")
    unit, fs = disc.factor()
    sq = fmpq_poly([1])
    odd = fmpq_poly([unit])
    for f, n in fs:
        sq *= f ** (n // 2)
        if n % 2:
            odd *= f
    y = s["domain"]["separating"](lo, hi)
    h = s["Qf"](y)
    r = sorted(set(s["domain"]["events"](s["ints"](s["restrict"](p, y)))))[branch]
    if not a(h) or not sq(h):
        raise ArithmeticError("Nonregular branch witness")
    mid = s["domain"]["rational_root"](Q(str(-b(h) / (2 * a(h)))))
    sign = (-1 if r < mid else 1) * (1 if a(h) * sq(h) > 0 else -1)
    if odd.degree() == 0:
        return (
            -arb_poly(b) + sign * arb(odd[0]).sqrt() * arb_poly(sq),
            None,
            None,
            2 * arb_poly(a),
        )
    return -arb_poly(b), sign * arb_poly(sq), odd, 2 * arb_poly(a)


def chart_moments(s, arr, N):
    bands, forms, _ = arr
    T = [[arb(0) for j in range(N - i + 1)] for i in range(N + 1)]
    for lo, hi, spans in bands:
        z, w = s["geo"]["moments"]["point"](lo), s["geo"]["moments"]["point"](hi)
        t = arb_poly([(w + z) / 2, (w - z) / 2])
        dr = t[1]
        for left, right in spans:
            for (key, branch), orient in ((left, -1), (right, 1)):
                P, S, D, A = root_form(s, forms[key], branch, lo, hi)
                if D is not None:
                    raise ValueError(
                        "Nonrational algebraic branch requires its elliptic period"
                    )
                P, A = P(t), A(t)
                if A[0] < 0:
                    P, A = -P, -A
                for i in range(N + 1):
                    n = i + 1
                    num = P**n
                    deg = max(0, num.degree() + N - i)
                    if A.degree() == 0:
                        m = [
                            (arb(2) / ((j + 1) * A[0] ** n) if not j % 2 else arb(0))
                            for j in range(deg + 1)
                        ]
                    else:
                        m = edge["certified_log_moments"](
                            arb_poly([1]), A, n, deg, arb(2) ** (-ctx.prec // 3)
                        )[0]
                    for j in range(N - i + 1):
                        T[i][j] += (
                            orient
                            * dr
                            * sum((c * m[k] for k, c in enumerate(num)), arb(0))
                            / n
                        )
                        num *= t
    return T
