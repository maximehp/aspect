"""Physical rectangular exchange with a tent clipped at either footprint edge."""

from functools import cache
from itertools import pairwise

import sympy as sp

from .gap_moments import GapMoments

t = sp.Symbol("t", real=True)


def tent_segments(centre, radius, bounds):
    knots = sorted(
        {
            *bounds,
            *(p for p in (centre - radius, centre, centre + radius) if bounds[0] < p < bounds[1]),
        }
    )
    result = []
    for lo, hi in pairwise(knots):
        mid = (lo + hi) / 2
        if abs(mid - centre) < radius:
            result.append((lo, hi, 1 - sp.sign(mid - centre) * (t - centre) / radius))
    return result


def tent_moment(centre, radius, bounds, power):
    value = 1
    for c, r, interval in zip(centre, radius, bounds):
        total = 0
        for lo, hi, line in tent_segments(c, r, interval):
            anti = sp.Poly(line**power, t).integrate().as_expr()
            total += anti.subs(t, hi) - anti.subs(t, lo)
        value *= total
    return value


def axis_weights(centre, radius, clip, region):
    segments = tent_segments(centre, radius, clip)
    if not segments:
        return []
    pieces = []
    acc = 0
    for lo, hi, line in segments:
        anti = sp.Poly(line, t).integrate().as_expr()
        F = anti - anti.subs(t, lo) + acc
        pieces.append((lo, hi, F))
        acc = F.subs(t, hi)

    def cumulative(bound, mid):
        pos = bound + mid
        if pos <= pieces[0][0]:
            return 0
        for _, hi, F in pieces:
            if pos < hi:
                return F.subs(t, t + bound)
        return acc

    breaks = sorted({k - b for lo, hi, _ in pieces for k in (lo, hi) for b in region})
    weights = {}
    for lo, hi in pairwise(breaks):
        mid = (lo + hi) / 2
        p = sp.Poly(cumulative(region[1], mid) - cumulative(region[0], mid), t)
        for (i,), co in p.terms():
            for z, sign in ((lo, -1), (hi, 1)):
                weights[i, z] = weights.get((i, z), 0) + sign * co
    return [(i, z, w) for (i, z), w in weights.items() if w]


@cache
def weighted_exchange(centre, radii, clip, region, gap):
    weights = [
        axis_weights(c, r, box, ends) for c, r, box, ends in zip(centre, radii, clip, region)
    ]
    moments = GapMoments(gap)
    return sum(
        a * b * moments.kernel(i, j, u, v) for i, u, a in weights[0] for j, v, b in weights[1]
    )
