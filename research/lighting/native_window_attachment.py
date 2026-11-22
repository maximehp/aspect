"""Which part of the two-window response survives an ordinary independent reflector."""

from dataclasses import replace

import sympy as sp

from .paired_native_windows import (
    L,
    P,
    Q,
    S,
    W,
    h,
    intersection,
    light,
    origin,
    prepare,
    shift,
    windows,
)
from .patterned_artwork import paper, wall
from .region_optics import rectangle_exchange, rectangle_transfer
from .surface_geometry import x, y


def bounds():
    # On a translated pair of congruent squares of side l, both off-diagonal
    # passivity conditions reach their worst case at the same displacement corner.
    # Take the smallest allowed translation by one side length.
    t = sp.Symbol("t", nonnegative=True)
    polynomial = sp.Poly(
        sp.expand((1 + 2 * t) ** 2 + (1 + 5 * t) ** 2 - (1 + 2 * t) ** 2 * (1 + 5 * t) ** 2), t
    )
    assert polynomial.as_expr() == 1 - 40 * t**2 - 140 * t**3 - 100 * t**4
    assert polynomial.count_roots(0, sp.oo) == 1
    # Locate the positive root by exact rational endpoints; do not depend on the root indexing convention.
    root = next(r for r in polynomial.all_roots() if r.is_positive)
    return root


def check():
    _, _, _, _, _, D, _ = prepare()
    # Freeze first, then add an uncoated one-sided reflector coplanar with the paper.
    external = replace(paper, x_bounds=(Q(21, 10), Q(11, 5)), y_bounds=(sp.S(4), Q(41, 10)))
    box = (external.x_bounds, external.y_bounds)
    assert not intersection(P, box) and box[1][0] > max(W[1][1], light[1])
    assert all(intersection(S, w) == w for w in windows)
    # The first external input for unit outgoing D is its physical rectangle footprint.
    # Every D abscissa lies strictly to the right of both windows.
    footprint = rectangle_transfer(external, wall)
    assert box[0][0] > windows[1][0][1]
    point = {x: origin[0] + L / 2, y: origin[1] + L / 2}
    difference = footprint.xreplace({**point, x: point[x] + shift}) - footprint.xreplace(point)
    print(
        "external incident difference on the two wall core centers",
        difference.evalf(19),
        flush=True,
    )
    # A rigorous lower bound on the return read back on D from the omitted odd channel.
    # Differentiate the actual gap kernel in wall x; bound the donor area integrand
    # uniformly on every point swept from the left square to its translated copy.
    far_x = box[0][1] - windows[0][0][0]
    far_y = box[1][1] - windows[0][1][0]
    near_x = box[0][0] - windows[1][0][1]
    area_D = sp.prod(b - a for a, b in box)
    delta = shift * area_D * 4 * h * h * near_x / (sp.pi * (h * h + far_x**2 + far_y**2) ** 3)
    from .shuttered_artwork import rho_w

    lower = rho_w * L**2 * delta**2 / 2
    # Minimum total lost back-action includes the direct reflected odd wall field.
    print("positive lower bound on integrated omitted return", lower, lower.evalf(12), flush=True)
    # Exact nonzero power on unattenuated chords relative to the ordinary full-face exchange.
    a, b = windows[0]
    core = ((a[0] + L / 4, a[1] - L / 4), (b[0] + L / 4, b[1] - L / 4))
    pw = replace(paper, x_bounds=core[0], y_bounds=core[1])
    ww = replace(wall, x_bounds=core[0], y_bounds=core[1])
    bare = 2 * rectangle_exchange(pw, ww)
    native = rectangle_exchange(paper, wall)
    print(
        "two unattenuated products, bare exchange and fraction",
        bare.evalf(16),
        (bare / native).evalf(16),
    )
    print(
        "largest adjacent square in units of h",
        sp.sqrt(bounds()).evalf(16),
        "current",
        L / h,
        "modified even-channel coefficient",
        D[1, 1].evalf(10),
    )


if __name__ == "__main__":
    check()
