"""Finite driven response with true bare Lambertian exchange on open subwindows."""

from time import perf_counter_ns

import sympy as sp

from .native_lamp_edges import height, lamp, shadow
from .shuttered_artwork import P, W, h, rho_p, rho_w
from .surface_geometry import x, y

Q = sp.Rational
H = Q(height)
light = tuple(map(Q, lamp))
S = tuple(tuple(map(Q, pair)) for pair in shadow)
L = h / 8
shift = h / 4
origin = (Q(1, 5), sp.S(2))
windows = tuple(
    ((origin[0] + d, origin[0] + d + L), (origin[1], origin[1] + L)) for d in (0, shift)
)
decoration = ((-Q(1, 2), -Q(1, 10)), (Q(11, 10), Q(3, 2)))
clip = ((0, Q(6, 5)), (Q(8, 5), Q(23, 10)))
power = sp.S(30)


def area(rect):
    return sp.prod(b - a for a, b in rect)


def intersection(rect, other):
    common = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in zip(rect, other))
    return common if all(a < b for a, b in common) else ()


def hat(var, ends):
    a, b = ends
    return sp.Max(0, 1 - abs(2 * var - a - b) / (b - a))


def trapezoid(var, ends):
    a, b = ends
    return sp.Max(0, sp.Min(1, 4 * (var - a) / (b - a), 4 * (b - var) / (b - a)))


def solid_angle(rect):
    if not rect:
        return sp.S.Zero
    return sum(
        (-1) ** (i + j) * sp.atan(u * v / (H * sp.sqrt(H**2 + u * u + v * v)))
        for i, a in enumerate(rect[0])
        for j, b in enumerate(rect[1])
        for u, v in [(a - light[0], b - light[1])]
    )


def lit_mass(rect):
    return rho_w * power * (solid_angle(rect) - solid_angle(intersection(rect, S)))


def prepare():
    # Both tiny, disjoint pairs have identical tangent coordinates on the two planes.
    assert all(
        intersection(r, P) == r and intersection(r, S) == r and not intersection(r, decoration)
        for r in windows
    )
    assert not intersection(*windows) and intersection(S, W) == S
    peak = 1 / (sp.pi * h**2)
    dx, dy = (max(abs(i - j) for i in p for j in w) for p, w in zip(P, W))
    floor = h**2 / (sp.pi * (h**2 + dx**2 + dy**2) ** 2)
    kappa = floor / 4
    native_min = peak / (1 + 2 * (L / h) ** 2) ** 2
    cross_min = peak / (1 + ((shift + L) / h) ** 2 + (L / h) ** 2) ** 2
    assert peak - native_min < cross_min and 2 * kappa < floor
    # A surface-local angular sheet can recover the opposite intercept from
    # its direction and the fixed gap. These are the proven unclipped branches.
    eta = peak / 2 - kappa
    r = sum(trapezoid(x, u) * trapezoid(y, v) for u, v in windows)
    a = 1 + hat(x, decoration[0]) * hat(y, decoration[1])
    r1, r2 = 2 * (3 * L / 4) ** 2, 2 * (2 * L / 3) ** 2
    GP = rho_p * sp.Matrix([[area(P) + area(decoration) * (Q(1, 2) + Q(1, 9)), r1], [r1, r2]])
    GW = rho_w * sp.Matrix([[area(W), r1], [r1, r2]])
    D = sp.diag(kappa, eta)
    # The two source moments can subsequently change independently.
    transfer = (sp.eye(2) - GP * D * GW * D).inv() * GP * D
    return a, r, r1, GP, GW, D, transfer


def verify():
    start = perf_counter_ns()
    a, r, r1, GP, GW, D, T = prepare()
    preparation = (perf_counter_ns() - start) / 1e6
    # Exact implementation check with independent symbols for the two coupling
    # coefficients, retaining all four unknown moments simultaneously.
    d, e = sp.symbols("d e")
    dmat = sp.diag(d, e)
    block = sp.eye(2).row_join(-GP * dmat).col_join((-GW * dmat).row_join(sp.eye(2)))
    rhs = sp.zeros(2).col_join(sp.eye(2))
    matrix, supply = block.to_DM().unify(rhs.to_DM())
    n, det = matrix.solve_den(supply)
    fresh = n.to_Matrix() / n.domain.to_sympy(det)
    reduced = (sp.eye(2) - GP * dmat * GW * dmat).inv() * GP * dmat
    assert (fresh[:2, :] - reduced).applyfunc(sp.cancel) == sp.zeros(2)
    assert (fresh[2:, :] - sp.eye(2) - GW * dmat * reduced).applyfunc(sp.cancel) == sp.zeros(2)
    assert (T - reduced.subs({d: D[0, 0], e: D[1, 1]})).applyfunc(sp.cancel) == sp.zeros(2)
    # Certify the entire unattenuated+compensating area exchange on both axes.
    b, t, R, S0, k, c = sp.symbols("b t R S0 k c")
    diag = (1 - R * S0) * b + R * S0 * k
    off = (1 - R * S0) * b + R * S0 * (c - k)
    assert sp.expand((diag + off) * t - 2 * (b + (c / 2 - b) * R * S0) * t) == 0
    # Full settled physical fields and a clipped wall camera with eye inside the gap.
    # The chart integral of r on this clip includes both complete windows.
    assert all(intersection(clip, w) == w for w in windows)
    lx, ly = light
    shade = sp.And(*(sp.And(v >= low, v <= hi) for v, (low, hi) in zip((x, y), S)))
    E = sp.Piecewise(
        (0, shade), (rho_w * power * H / (H**2 + (x - lx) ** 2 + (y - ly) ** 2) ** Q(3, 2), True)
    )
    origin_mass = lit_mass(W)
    for name, mom, emission, base_clip in (
        ("uniform", sp.Matrix([area(W), r1]), 1, area(clip)),
        ("shadowed lamp", sp.Matrix([origin_mass, 0]), E, lit_mass(clip)),
    ):
        p = T * mom
        w = mom + GW * D * p
        coeff_p = rho_p * D * w
        coeff_w = rho_w * D * p
        fields = (a * coeff_p[0] + r * coeff_p[1], emission + coeff_w[0] + r * coeff_w[1])
        view = base_clip + area(clip) * coeff_w[0] + r1 * coeff_w[1]
        nodes, outputs = sp.cse((*fields, view), order="none")
        print(
            name,
            "center",
            *[z.subs({x: Q(1, 4), y: Q(97, 50)}).evalf(14) for z in fields],
            "unfiltered core",
            *[z.subs({x: origin[0] + L / 2, y: origin[1] + L / 2}).evalf(14) for z in fields],
            "clipped wall integral",
            view.evalf(17),
            "nodes",
            len(nodes),
            "operations",
            sum(sp.count_ops(z) for _, z in nodes) + sum(map(sp.count_ops, outputs)),
            flush=True,
        )
    print("cold exact geometric bounds and equilibrium together ms", preparation)
    return T


if __name__ == "__main__":
    verify()
