"""Finite endpoint primitive for the cosine moment of a rational boundary arc.

The receiver remains free in D. All Hermite coefficients describe the original
rational integrand exactly for its input scalars. Numerical root/log evaluation
is separate from the identity. No assumption of simple poles is necessary.
"""
from fractions import Fraction as Q
import sympy as sp
from sympy.integrals.rationaltools import ratint_ratpart
import mpmath as mp

t = sp.Symbol("t", real=True)


def coefficients(arc, chart, p, n):
    x, y, w = [[Q(v) for v in row] for row in arc]
    d = [
        sp.Poly.from_list(list(reversed([
            (Q(chart["center"][k]) - Q(p[k])) * w[j]
            + Q(chart["U"][k]) * x[j] + Q(chart["V"][k]) * y[j]
            for j in range(3)
        ])), t, domain=sp.QQ)
        for k in range(3)
    ]
    numerator = sum(Q(n[i]) * (d[(i+1)%3]*d[(i+2)%3].diff()
                               - d[(i+2)%3]*d[(i+1)%3].diff()) for i in range(3))
    return numerator, sum(v*v for v in d)


def compile_primitive(f, g):
    if g.is_zero or g.count_roots(-1, 1):
        raise ValueError("A pole touches the arc")
    polynomial, remainder = f.div(g)
    antiderivative = polynomial.integrate()
    rational = antiderivative.eval(1)-antiderivative.eval(-1)
    if remainder.is_zero:
        return rational, sp.Poly(0,t), sp.Poly(1,t)
    common = remainder.gcd(g)
    f, g = remainder.exquo(common), g.exquo(common)
    if g.gcd(g.diff()).degree() == 0:
        return rational, f, g
    exact_part, simple = ratint_ratpart(f, g, t)
    rational += exact_part.subs(t, 1)-exact_part.subs(t, -1)
    a, b = sp.cancel(simple).as_numer_denom()
    return rational, sp.Poly(a,t), sp.Poly(b,t)


def evaluate(primitive):
    rational, a, b = primitive
    with mp.workdps(60):
        def val(q):
            return mp.mpf(int(q.p))/int(q.q)
        result = val(rational)
        if not a.is_zero:
            den = list(map(val,b.all_coeffs()))
            poles = mp.polyroots(den, maxsteps=500, extraprec=200)
            num = list(map(val,a.all_coeffs()))
            deriv = list(map(val,b.diff().all_coeffs()))
            for z in poles:
                weight = mp.polyval(num,z)/mp.polyval(deriv,z)
                # A nonreal pole keeps the entire endpoint path in one open
                # half-plane. The endpoint logs then use one continuous branch.
                logs = (mp.log(1-z)-mp.log(-1-z)) if mp.im(z) else mp.log(abs((1-z)/(-1-z)))
                result += weight*logs
        if abs(mp.im(result))>mp.mpf('1e-40'):
            raise ArithmeticError("Unpaired conjugate poles")
        return float(mp.re(result))
