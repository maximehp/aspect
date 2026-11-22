"""Unfiltered 4 cm exchange with an exact, spatially patterned material control."""

from dataclasses import dataclass, replace
from time import perf_counter

import sympy as sp

from .region_optics import rectangle_integral, rectangle_transfer
from .shuttered_artwork import P, W, h, rho_p, rho_w
from .surface_geometry import Rectangle, x, y

S, M, G = sp.symbols("S M G", real=True)
Q = sp.Rational
paper = Rectangle((0, 0, h), (1, 0, 0), (0, 1, 0), *P, orientation=-1)
wall = replace(paper, origin=(0, 0, 0), x_bounds=W[0], y_bounds=W[1], orientation=1)
center = tuple((lo + hi) / 2 for lo, hi in P)
radii = tuple((hi - lo) / 2 for lo, hi in P)


def tent_pieces():
    for sx in (-1, 1):
        for sy in (-1, 1):
            domains = [tuple(sorted((c, c + s * r))) for c, s, r in zip(center, (sx, sy), radii)]
            g = (1 - sx * (x - center[0]) / radii[0]) * (1 - sy * (y - center[1]) / radii[1])
            yield domains, g


def tent():
    return sp.prod(sp.Max(0, 1 - abs(t - c) / r) for t, c, r in zip((x, y), center, radii))


@dataclass(frozen=True)
class Coatings:
    wall_footprint: sp.Expr
    tent_footprint: sp.Expr
    paper: sp.Expr
    wall: sp.Expr
    c0: sp.Rational
    c1: sp.Rational
    c2: sp.Rational

    @classmethod
    def author(cls, c0, c1, c2):
        # s and m are physical fields of a single crossing. Each has an
        # elementary endpoint primitive, available before any feedback solve.
        s = rectangle_transfer(wall, paper)
        m = sum(
            rectangle_transfer(replace(paper, x_bounds=domain[0], y_bounds=domain[1]), wall, g)
            for domain, g in tent_pieces()
        )
        lower = 1 - h / radii[0] - h / radii[1]
        assert min(c0, c1, c2) > 0 and lower > 0
        assert 1 / (lower * (c0 + c1)) <= rho_p and c2 / lower <= rho_w
        return cls(s, m, G / (c0 * S + c1 * M), c2 * G / M, c0, c1, c2)

    def compile(self):
        # Treat the independently derived footprint fields as algebraic
        # variables. Equality of coefficients gives a pose-wide certificate.
        s, m, g = S, M, G
        material_p, material_w = self.paper, self.wall
        a, b = sp.symbols("a b")
        balances = (a * g - material_p * (s + b * m), b * g - material_w * a * m)
        equations = [
            c
            for residual in balances
            for c in sp.Poly(sp.fraction(sp.cancel(residual))[0], s, m, g).coeffs()
        ]
        roots = sp.solve(equations, (a, b), dict=True)
        if len(roots) != 1:
            raise ValueError("These coatings do not close the proposed driven fields")
        return roots[0][a], roots[0][b]


def check():
    c0, c1, c2 = Q(1, 2), Q(37, 50), Q(37, 50)
    started = perf_counter()
    coating = Coatings.author(c0, c1, c2)
    t1 = perf_counter()
    a, b = coating.compile()
    t2 = perf_counter()
    assert (a, b) == (2, Q(37, 25))
    g = tent()
    # Check equality after returning the actual area expressions to the physical law.
    # m is the same footprint incident on either parallel plane because the
    # identical tent is zero-extended outside its authored support.
    assert sp.cancel(a * G - coating.paper * (S + b * M)) == 0
    assert sp.cancel(b * G - coating.wall * a * M) == 0
    # Two independent positive sources: uniform wall (intensity I) and a paper
    # lamp emitting its known first-crossing pattern (intensity J).
    I, J = sp.symbols("I J", positive=True)
    rp, rw = G / (c0 * S + c1 * M), c2 * G / M
    assert sp.cancel((I + J) * a * G - J * rp * S - rp * (I * S + (I + J) * b * M)) == 0
    assert sp.cancel(I + (I + J) * b * G - I - rw * (I + J) * a * M) == 0
    # An independent edited wall gain still stays passive; the same two-profile
    # trial then provably fails on a uniform drive.
    broken = replace(coating, wall=coating.wall / 2, c2=c2 / 2)
    try:
        broken.compile()
    except ValueError:
        pass
    else:
        raise AssertionError("The mismatched material relation was accepted")
    xb, yb = (-Q(61, 100), -Q(53, 100)), (Q(204, 100), Q(212, 100))
    contains = [
        (domain, g0)
        for domain, g0 in tent_pieces()
        if all(lo <= vl < vh <= hi for (lo, hi), (vl, vh) in zip(domain, (xb, yb)))
    ]
    assert len(contains) == 1
    integral = rectangle_integral(a * contains[0][1], xb, yb)
    print(
        "Coating endpoint construction / driven solve ms:", (t1 - started) * 1000, (t2 - t1) * 1000
    )
    print("Operations on paper/wall fields:", sp.count_ops(a * g), sp.count_ops(1 + b * g))
    print("Uniform wall amplitudes and orthographic paper clip:", a, b, integral)


if __name__ == "__main__":
    check()
