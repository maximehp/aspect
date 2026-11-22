"""Exact lighting edits of the curved three-plane scene in its optical mass coordinate."""

from dataclasses import dataclass
from time import perf_counter

import sympy as sp

from .curved_shutter_feedback import prepare
from .region_optics import Camera, project_rectangle
from .surface_geometry import x, y
from .three_plane_feedback import Q, axes

s = sp.Symbol("s", real=True)


def polynomial_coordinate(expr, coordinate, mass):
    """Recover a polynomial in mass by exact division in the authored coordinate."""
    p = sp.Poly(sp.cancel(expr), coordinate)
    f = sp.Poly(mass, coordinate)
    result = 0
    while not p.is_zero:
        power, rem = divmod(p.degree(), f.degree())
        if rem:
            raise ValueError("Axial marginal lies outside the polynomial mass coordinate")
        coefficient = p.LC() / f.LC() ** power
        result += coefficient * s**power
        p -= coefficient * f**power
    return sp.sympify(result)


def split(frozen, i, drive):
    axial, transverse = ((x, y), (y, x))[i]
    f = frozen.F.subs(x, axial)
    lo, hi = (frozen.faces[i].geometry.y_bounds, frozen.faces[i].geometry.x_bounds)[i]
    anti = sp.Poly(sp.expand(frozen.w * drive), transverse).integrate().as_expr()
    marginal = (anti.subs(transverse, hi) - anti.subs(transverse, lo)) / f.diff(axial)
    g = polynomial_coordinate(marginal, axial, f)
    return g, sp.factor(drive - frozen.w * g.subs(s, f))


def area_poly(expr):
    anti = sp.Poly(expr, s).integrate().as_expr()
    return lambda hi: anti.subs(s, hi) - anti.subs(s, 0)


@dataclass(frozen=True)
class AxialSolution:
    particular: sp.Matrix
    amplitudes: tuple
    rates: tuple
    total: object

    def oriented(self, t):
        a, b = self.rates
        k = sp.sqrt(a * b)
        h0, h1 = self.amplitudes
        return self.particular.subs(s, t) + sp.Matrix(
            [
                h0 * sp.cos(k * t) - a * h1 * sp.sin(k * t) / k,
                h1 * sp.cos(k * t) + b * h0 * sp.sin(k * t) / k,
            ]
        )

    def expressions(self):
        return self.oriented(s)[0], self.oriented(self.total - s)[1]

    def moments(self):
        a, b = self.rates
        k = sp.sqrt(a * b)
        L = self.total
        co = sp.sin(k * L) / k
        sn = 2 * sp.sin(k * L / 2) ** 2 / k**2
        h0, h1 = self.amplitudes
        return sp.Matrix([area_poly(v)(L) for v in self.particular]) + sp.Matrix(
            [co * h0 - a * sn * h1, co * h1 + b * sn * h0]
        )


def solve_open(rates, total, g):
    a, b = rates
    k = sp.sqrt(a * b)
    # U=(f_A(s),f_B(S-s)). The second forcing is the full derivative
    # in s of g_B(S-s). The mandatory two endpoint values recover both constants.
    forcing = sp.Matrix([g[0], g[1].subs(s, total - s)]).diff(s)
    inv = sp.Matrix([[0, 1 / b], [-1 / a, 0]])
    term = forcing
    p = sp.zeros(2, 1)
    while term != sp.zeros(2, 1):
        term = -inv * term
        p += term
        term = -term.diff(s)
    p = p.applyfunc(sp.expand)
    h1 = g[1].subs(s, total) - p[1].subs(s, 0)
    h0 = (g[0].subs(s, total) - p[0].subs(s, total) + a * h1 * sp.sin(k * total) / k) / sp.cos(
        k * total
    )
    return AxialSolution(p, (h0, h1), rates, total)


def settle(frozen, supplies):
    split_drives = [split(frozen, i, e) for i, e in enumerate(supplies[:2])]
    g, residual = zip(*split_drives)
    rates = tuple(f.reflectance * frozen.gain for f in frozen.faces[:2])
    open_pair = solve_open(rates, frozen.total, g)
    m0 = open_pair.moments()
    response = frozen.optical_mass * sp.Matrix(rates)
    c_face = frozen.faces[2]
    rho = c_face.reflectance * frozen.gain
    c = (c_face.integrate(frozen.w * supplies[2]) + rho * frozen.total * sum(m0)) / (
        1 - rho * frozen.total * sum(response)
    )
    # Add the frozen response to C's scalar return to the independent solution.
    moments = m0 + c * response
    reaction = frozen.recover(c * sp.Matrix(rates), c * response)
    F = frozen.F
    pair = open_pair.expressions()
    fields = tuple(
        frozen.w * f.subs(s, coord) + r + old
        for f, coord, r, old in zip(pair, (F, F.subs(x, y)), residual, reaction[:2])
    )
    return (*fields, supplies[2] + rho * frozen.w * sum(moments)), c, open_pair, g


def check():
    _, _, _, _, _, f = prepare()
    # Author the marginal coefficients in physical coordinates; the compiler
    # recovers their dependence on F by polynomial division.
    A = (61 * x**3 + 1296 * x**2 + 9216 * x - 10573) / 36864
    B = A.subs(x, y)
    z = 8 * (y - 1) - 1
    extra = sp.sin(71 * x) * sp.legendre(2, z) / 8
    drives = (f.w * (1 + A) + extra, f.w * (2 + (B / f.total) ** 2), 1 + (x - 1) * (y - 1))
    start = perf_counter()
    fields, c, result, g = settle(f, drives)
    build_ms = (perf_counter() - start) * 1000
    assert g == (1 + s, 2 + (s / f.total) ** 2)
    # Independent area balance certificate. Differentiate the two original
    # cumulative equations and recover their integration constants at opposite ends.
    a, b = result.rates
    M = sp.Matrix([[0, -a], [b, 0]])
    G = sp.Matrix([g[0], g[1].subs(s, f.total - s)])
    assert (result.particular.diff(s) - M * result.particular - G.diff(s)).applyfunc(
        sp.expand
    ) == sp.zeros(2, 1)
    U = result.oriented(s)
    assert sp.cancel(U[0].subs(s, f.total) - g[0].subs(s, f.total)) == 0
    assert sp.cancel(U[1].subs(s, 0) - g[1].subs(s, f.total)) == 0
    m = result.moments()
    column = f.optical_mass * sp.Matrix([a, b])
    rho = f.faces[2].reflectance * f.gain
    assert (
        sp.cancel(
            c - f.faces[2].integrate(f.w * drives[2]) - rho * f.total * (sum(m) + c * sum(column))
        )
        == 0
    )
    assert split(f, 0, drives[0])[1] == extra or sp.simplify(split(f, 0, drives[0])[1] - extra) == 0
    try:
        split(f, 0, f.w * (1 + x))
    except ValueError:
        pass
    else:
        raise AssertionError("Physical x was accepted as a polynomial of the cubic mass coordinate")
    nodes, roots = sp.cse(fields, order="none")
    import mpmath as mp

    read = sp.lambdify((x, y), fields, "mpmath", cse=True)
    with mp.workdps(55):
        values = read(mp.mpf(9) / 8, mp.mpf(11) / 10)
    eye = Camera((1, Q(5, 4), Q(1, 2)), axes[0], (0, -1, 0))
    view = project_rectangle(
        f.faces[2].geometry,
        fields[2],
        eye,
        ((0, Q(3, 16)), (0, Q(3, 16))),
        [face.geometry for face in f.faces[:2]],
    )
    print(
        "lighting edit ms",
        build_ms,
        "nodes",
        len(nodes),
        "ops",
        sum(sp.count_ops(e) for _, e in nodes) + sum(map(sp.count_ops, roots)),
        "three fields",
        [mp.nstr(v, 15) for v in values],
        "clip",
        view.integral.evalf(18),
        flush=True,
    )
    return fields


if __name__ == "__main__":
    check()
