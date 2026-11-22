"""Algebraic poles and endpoint functions for the actual point-lamp row.

The caller supplies a physically visible straight source interval. u is distance
along its unit tangent measured from the lamp's perpendicular projection onto
that line. t=sqrt(u*u+a2)+u removes the only square root from the integrand.
"""

from math import comb
from fractions import Fraction as Q
import mpmath as mp


def scalar(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, Q) else mp.mpf(x)


def root_value(root):
    return (mp.mpf(root["a"]) + int(root["s"]) * mp.sqrt(mp.mpf(root["d"]))) / mp.mpf(
        root["c"]
    )


def primitive(a2, b, c2, l0, l1):
    """Compile the partial fractions once for arbitrary limits on this line."""
    coincident = b == 0 and a2 == c2
    a2, b, c2, l0, l1 = map(scalar, (a2, b, c2, l0, l1))
    a, c = mp.sqrt(a2), mp.sqrt(c2)
    poles = [(mp.j * a, 6 if coincident else 2), (-mp.j * a, 6 if coincident else 2)]
    if not coincident:
        for w in (b + mp.j * c, b - mp.j * c):
            root = mp.sqrt(w * w + a2)
            poles.extend([(w + root, 2), (w - root, 2)])
    numerator = [0, 0, 0, 0, -32 * l1 * a2, 64 * l0, 32 * l1]
    partial = []
    for z, order in poles:
        # Taylor coefficients at z after removing this pole's denominator.
        den = [mp.mpf(1)]
        for w, m in poles:
            if w == z:
                continue
            f = [comb(m, k) * (z - w) ** (m - k) for k in range(min(m + 1, order))]
            den = [
                sum(
                    den[i] * f[k - i]
                    for i in range(max(0, k - len(f) + 1), min(k + 1, len(den)))
                )
                for k in range(min(order, len(den) + len(f) - 1))
            ]
        coeff = []
        for k in range(order):
            num = sum(
                comb(j, k) * numerator[j] * z ** (j - k)
                for j in range(k, len(numerator))
            )
            coeff.append(
                (
                    num
                    - sum(den[i] * coeff[k - i] for i in range(1, min(k + 1, len(den))))
                )
                / den[0]
            )
        partial.append((z, coeff[::-1]))

    def evaluate(u0, u1):
        # The rationalized expression avoids loss when u is large and negative.
        def euler(u):
            r = mp.sqrt(u * u + a2)
            return r + u if u >= 0 else a2 / (r - u)

        t0, t1 = euler(u0), euler(u1)
        result = 0
        for z, cs in partial:
            x, y = t0 - z, t1 - z
            result += cs[0] * (mp.log(y) - mp.log(x))
            for k, weight in enumerate(cs[1:], 1):
                result += weight * (x ** (-k) - y ** (-k)) / k
        return mp.re(result)

    return evaluate
