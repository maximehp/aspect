"""Two wall gains, one fixed paper shape: passive realizability on the ordinary gap."""

import sympy as sp

from .patterned_artwork import P, Q, W, h, radii, rho_p, rho_w


def certificate():
    # Conservative distance to every paper point from one exterior wall corner.
    corner = (W[0][0], W[1][0])
    nearest2 = sum((max(a - c, 0, c - b)) ** 2 for (a, b), c in zip(P, corner))
    paper_area = sp.prod(b - a for a, b in P)
    upper = rho_p * rho_w * paper_area * h * h / (sp.pi * (h * h + nearest2) ** 2)
    assert upper < Q(1, 50000)

    # A real positive example: the paper shape survives a wall gain edit.
    # S=K*1_W and M=K*g use the four-corner operations in patterned_artwork.
    a, b = Q(3, 4), Q(1, 4000000)
    dx2 = sum(max(abs(p - w) for p in pair for w in zone) ** 2 for pair, zone in zip(P, W))
    tent_mass = sp.prod(radii)
    m_lower = tent_mass * h * h / (sp.pi * (h * h + dx2) ** 2)
    s_over_g_lower = 1 - sum(h / r for r in radii)
    assert a / s_over_g_lower <= rho_p and b / m_lower <= rho_w
    g, S, M = sp.symbols("g S M", positive=True)
    for gain in (Q(1), Q(1, 2)):
        p = a / (1 - gain * a * b)
        w = 1 / (1 - gain * a * b)
        assert sp.cancel(p * g - a * g / S * (w * S)) == 0
        assert sp.cancel(w - 1 - gain * b / M * p * M) == 0
    assert a * b < upper
    return upper, a * b


if __name__ == "__main__":
    upper, example = certificate()
    print("Universal round-trip upper bound:", upper, upper.evalf(12))
    print("Exact example round-trip:", example, example.evalf(12))
