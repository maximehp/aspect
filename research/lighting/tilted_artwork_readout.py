"""Whole-plane transfer of authored polynomial radiance to an independent tilted face."""

from itertools import product

import sympy as sp

from .gap_moments import GapMoments
from .surface_geometry import x, y


def polynomial_crossing(source, receiver, field):
    p = receiver.chart.position
    height = sp.expand(source.normal.dot(p - source.origin))
    incidence = sp.expand(receiver.normal.dot(source.chart.position - receiver.origin))
    for expr, poly in ((height, receiver.polygon), (incidence, source.polygon)):
        limits = [expr.xreplace({x: a, y: b}) for a, b in poly]
        if max(limits) <= 0:
            return sp.S.Zero
        if min(limits) <= 0:
            raise ValueError("The whole rectangles must have positive front-side clearance")
    cx, cy = source.coordinates(p)
    a, b = sp.Dummy("du"), sp.Dummy("dv")
    replacements = {x: cx + a, y: cy + b}
    numerator = sp.Poly(
        sp.sympify(field).xreplace(replacements) * incidence.xreplace(replacements), a, b
    )
    moments = GapMoments(height)
    terms = []
    for i, j in product(range(2), repeat=2):
        du, dv = source.x_bounds[i] - cx, source.y_bounds[j] - cy
        corner = sum(c * moments.kernel(k, l, du, dv) for (k, l), c in numerator.terms())
        terms.append((-1) ** (i + j) * corner)
    return sum(terms) / height


def frozen_first():
    from dataclasses import replace

    from .patterned_artwork import Coatings, Q, paper, tent_pieces, wall
    from .surface_geometry import Rectangle

    # Complete old solution first, then select a separate ordinary reflector.
    a, b = Coatings.author(Q(1, 2), Q(37, 50), Q(37, 50)).compile()
    receiver = Rectangle((4, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2), (Q(1, 100), Q(3, 100)), -1)
    assert receiver.x_bounds[0] < receiver.x_bounds[1] and wall.x_bounds[1] < receiver.origin[0]
    out = polynomial_crossing(wall, receiver, 1)
    for source, weight in ((paper, a), (wall, b)):
        for (xb, yb), g in tent_pieces():
            src = replace(source, x_bounds=xb, y_bounds=yb)
            out += weight * polynomial_crossing(src, receiver, g)
    return receiver, out


if __name__ == "__main__":
    from time import perf_counter

    from .patterned_artwork import Q
    from .region_optics import rectangle_transfer
    from .surface_geometry import Rectangle

    lower = Rectangle((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 1), (0, 1))
    from dataclasses import replace

    upper = replace(lower, origin=(0, 0, 1), orientation=-1)
    baseline = polynomial_crossing(lower, upper, 1)
    assert sp.simplify(baseline - rectangle_transfer(lower, upper)) == 0
    started = perf_counter()
    receiver, raw = frozen_first()
    built = perf_counter()
    # CSE retains common boundary scalars as part of the compiled field.
    nodes, [root] = sp.cse(raw, order="none")
    print(
        "Tilted first incident field, DAG nodes/ops:",
        len(nodes),
        sum(sp.count_ops(e) for _, e in nodes) + sp.count_ops(root),
        "build / CSE seconds",
        built - started,
        perf_counter() - built,
        flush=True,
    )
    for yy, zz in ((1, Q(1, 100)), (Q(3, 2), Q(1, 50)), (2, Q(3, 100))):
        val = raw.xreplace({x: sp.sympify(yy), y: zz})
        print("Receiver", yy, zz, "incident", val.evalf(16), flush=True)
