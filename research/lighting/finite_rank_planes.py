"""Exact whole-face feedback for two reciprocal, certified finite-rank planes.

Run the R14 reference with: uv run --with sympy research/lighting/finite_rank_planes.py
"""

from collections.abc import Callable
from dataclasses import dataclass

import sympy as sp
from sympy.polys.matrices import DomainMatrix

if __package__:
    from .region_optics import rectangle_integral
    from .surface_geometry import Rectangle, exact_expression, plane_visibility, u, v, x, y
else:
    from region_optics import rectangle_integral
    from surface_geometry import Rectangle, exact_expression, plane_visibility, u, v, x, y


@dataclass(frozen=True)
class ReciprocalExchange:
    """Geometric kernel in physical area measure, with face-local minimal factors."""

    density: sp.Expr
    factors: tuple | None

    @property
    def rank(self):
        return sp.oo if self.factors is None else len(self.factors)

    def reverse(self):
        swap = {x: u, y: v, u: x, v: y}
        pairs = None if self.factors is None else tuple((b, a) for a, b in self.factors)
        return ReciprocalExchange(self.density.xreplace(swap), pairs)

    def transfer(self, source, field):
        """Incident field on the first face from a whole field on the second face."""
        if self.factors is None:
            raise NotImplementedError("Infinite-rank exchange needs a separate area primitive")
        return sum(
            (a * _area(source, b * exact_expression(field)) for a, b in self.factors), sp.S.Zero
        )


def _polynomial_factors(poly):
    """Factor its rectangular coefficient matrix, then reconstruct both chart bases."""
    terms = poly.rep.terms()
    rows = sorted({powers[:2] for powers, _ in terms})
    cols = sorted({powers[2:] for powers, _ in terms})
    rindex = {key: i for i, key in enumerate(rows)}
    cindex = {key: i for i, key in enumerate(cols)}
    entries = [poly.domain.zero] * (len(rows) * len(cols))
    for powers, coefficient in terms:
        entries[rindex[powers[:2]] * len(cols) + cindex[powers[2:]]] = coefficient
    matrix = DomainMatrix.from_list_flat(entries, (len(rows), len(cols)), poly.domain)
    reduced, pivots = matrix.rref()
    left = matrix.extract(range(len(rows)), pivots).to_Matrix()
    right = reduced.extract(range(len(pivots)), range(len(cols))).to_Matrix()
    # Both output functions use their own local (x,y) chart.
    a = left.T * sp.Matrix([x**i * y**j for i, j in rows])
    b = right * sp.Matrix([x**i * y**j for i, j in cols])
    return tuple(zip(a, b))


def _coefficient_field(polynomials):
    """An effective real field for exact algebraic optical constants and pi."""
    coeffs = {c for p in polynomials for c in p.coeffs()}
    algebraics = set()
    for coeff in coeffs:
        for part in sp.fraction(sp.together(coeff)):
            for constant in sp.Poly(part, sp.pi, domain="EX").coeffs():
                if constant.is_algebraic is not True or constant.is_real is not True:
                    raise ValueError(
                        "Expected coefficients rational in pi over real algebraic numbers"
                    )
                if not constant.is_Rational:
                    algebraics.add(constant)
    field = (
        sp.QQ.algebraic_field(*sorted(algebraics, key=sp.default_sort_key)) if algebraics else sp.QQ
    )
    return field.frac_field(sp.pi) if any(c.has(sp.pi) for c in coeffs) else field


def rational_rank(density):
    """R14 on one regular, full-dimensional product of two surface charts.

    Use (x,y) for the first endpoint and (u,v) for the second. The caller
    supplies the actual rational branch on the product, away from its poles.
    """
    density = sp.cancel(exact_expression(density))
    coords = (x, y, u, v)
    if density.free_symbols.difference(coords):
        raise ValueError("Specialize scene parameters before testing rank")
    if density == 0:
        return ReciprocalExchange(sp.S.Zero, ())
    try:
        num, den = (sp.Poly(f, *coords) for f in sp.fraction(density))
    except sp.PolynomialError as exc:
        raise ValueError("Rank detection needs a rational chart branch") from exc
    coefficient_field = _coefficient_field((num, den))
    num, den = (p.set_domain(coefficient_field) for p in (num, den))
    if den.is_zero:
        raise ValueError("The specialized kernel denominator vanishes identically")
    if num.is_zero:
        return ReciprocalExchange(sp.S.Zero, ())
    common = num.gcd(den)
    num, den = num.exquo(common), den.exquo(common)
    density = num.as_expr() / den.as_expr()
    denominator = _polynomial_factors(den)
    if len(denominator) != 1:
        return ReciprocalExchange(density, None)
    da, db = denominator[0]
    factors = tuple((sp.cancel(a / da), sp.cancel(b / db)) for a, b in _polynomial_factors(num))
    return ReciprocalExchange(density, factors)


def surface_exchange(first, second, transmission=1):
    """R14 on a certified regular, clear and mutually facing rational chart product.

    Density and reciprocity use physical area on both faces. The normalization
    of each chart normal is a one-endpoint weight and preserves the minimum rank.
    """
    source = {x: u, y: v}
    delta = second.at(u, v) - first.position
    # Cancel each geometric quantity before multiplying rational chart
    # denominators. On a sphere the shared squared chord cancels entirely.
    distance2 = sp.factor(delta.dot(delta))
    cos1 = sp.factor(first.area_vector.dot(delta))
    cos2 = sp.factor(second.area_vector.xreplace(source).dot(-delta))
    core = rational_rank(exact_expression(transmission) * cos1 * cos2 / (sp.pi * distance2**2))
    ja, jb = first.area_density, second.area_density
    density = sp.factor(core.density / (ja * jb.xreplace(source)))
    factors = (
        None
        if core.factors is None
        else tuple((sp.factor(a / ja), sp.factor(b / jb)) for a, b in core.factors)
    )
    return ReciprocalExchange(density, factors)


def plane_exchange(first, second, transmission=1, blockers=()):
    """Compile the physical reciprocal law from two oriented rectangle charts.

    Transmission is the authored reciprocal transmission on the working
    chords, expressed in the first-to-second ordering, including its direction
    convention. Reverse transport is obtained only by swapping endpoints.
    """
    delta = second.chart.at(u, v) - first.chart.position
    c1, c2 = first.normal.dot(delta).expand(), -second.normal.dot(delta).expand()
    facing = []
    for cosine, face, coords in ((c1, second, (u, v)), (c2, first, (x, y))):
        limits = [cosine.xreplace(dict(zip(coords, p))) for p in face.polygon]
        if max(limits) <= 0:
            return rational_rank(0)
        facing.append(min(limits) >= 0)
    visibility = plane_visibility(first, second, blockers)
    if visibility.area == "blocked" or transmission == 0:
        return rational_rank(0)
    if visibility.area == "unclassified":
        raise NotImplementedError("The visibility predicate has no certified rank partition")
    law = surface_exchange(first.chart, second.chart, transmission)
    if visibility.area == "partial" and law.density != 0:
        # A separating facet of a proper parallel-screen mask depends on both
        # endpoints. R8 excludes finite rank for this moving support.
        return ReciprocalExchange(
            sp.Piecewise((law.density, visibility.predicate), (0, True)), None
        )
    if not all(facing):
        # Each planar horizon is a condition on just the opposite endpoint.
        ra = sp.S.One if facing[1] else sp.Piecewise((1, c2 > 0), (0, True))
        sb = sp.S.One if facing[0] else sp.Piecewise((1, c1 > 0), (0, True))
        pairs = (
            None
            if law.factors is None
            else tuple((a * ra, b * sb.xreplace({u: x, v: y})) for a, b in law.factors)
        )
        law = ReciprocalExchange(law.density * ra * sb, pairs)
    if visibility.predicate != sp.true:
        # A blocker may touch only boundary chords. Preserve its point trace
        # in the density; such source subsets have zero area at every receiver.
        law = ReciprocalExchange(
            sp.Piecewise((law.density, visibility.predicate), (0, True)), law.factors
        )
    return law


@dataclass(frozen=True)
class Plane:
    """Expressions in the plane's own area chart and its exact area integral."""

    emission: sp.Expr
    reflectance: sp.Expr
    integrate: Callable[[sp.Expr], sp.Expr]
    geometry: Rectangle | None = None


def rectangular_plane(
    x_bounds,
    y_bounds,
    emission,
    reflectance,
    *,
    origin=(0, 0, 0),
    axis_x=(1, 0, 0),
    axis_y=(0, 1, 0),
    orientation=1,
):
    """A finite oriented face in a world-space orthonormal chart."""
    geometry = Rectangle(origin, axis_x, axis_y, x_bounds, y_bounds, orientation)

    def integrate(field):
        return rectangle_integral(field, geometry.x_bounds, geometry.y_bounds)

    return Plane(exact_expression(emission), exact_expression(reflectance), integrate, geometry)


def _area(plane, field):
    value = exact_expression(plane.integrate(field))
    if value.has(x, y):
        raise ValueError("A completed exact whole-plane moment is required")
    return value


def settle_planes(first, second, factors):
    """Return both complete field expressions in their respective plane charts.

    Each (a, b) is one term of the certified physical area kernel, a on the
    first face and b on the second. Reciprocity uses the same term in reverse.
    The factors exclude the receiving reflectance, which belongs to each face.
    """
    emission1, emission2 = map(exact_expression, (first.emission, second.emission))
    rho1, rho2 = map(exact_expression, (first.reflectance, second.reflectance))
    if isinstance(factors, ReciprocalExchange):
        if factors.factors is None:
            raise NotImplementedError("The physical exchange has infinite rank")
        factors = factors.factors
    factors = tuple((exact_expression(a), exact_expression(b)) for a, b in factors)
    if not factors:
        return emission1, emission2

    a, b = (sp.Matrix(weights) for weights in zip(*factors))

    def moments(plane, weights, emission, reflectance):
        source = (weights * emission).applyfunc(lambda f: _area(plane, f))
        gram = (reflectance * weights * weights.T).applyfunc(lambda f: _area(plane, f))
        return source, gram

    e1, g1 = moments(first, a, emission1, rho1)
    e2, g2 = moments(second, b, emission2, rho2)
    # m1 = e1 + g1 m2 and m2 = e2 + g2 m1. Eliminate only the amplitudes.
    system = (sp.eye(len(factors)) - g1 * g2).to_DM()
    rhs = (e1 + g1 * e2).to_DM()
    system, rhs = system.unify(rhs)
    numerator, denominator = system.solve_den(rhs)
    m1 = numerator.to_Matrix() / system.domain.to_sympy(denominator)
    m2 = (e2 + g2 * m1).applyfunc(sp.cancel)
    return (sp.cancel(emission1 + rho1 * a.dot(m2)), sp.cancel(emission2 + rho2 * b.dot(m1)))


def check_rank_four_pair():
    """Replay both R14 poses and verify the original balances as polynomials."""
    q = sp.Rational
    paper = rectangular_plane(
        (-q(1, 2), q(1, 2)), (-q(1, 2), q(1, 2)), (8 + 2 * x - y) / 10, (60 + 15 * x) / 100
    )
    # The full physical filter is min(1, raw transmission). Bound it over
    # every chord of both poses before using its polynomial branch.
    sx, sy = q(132, 100), q(92, 100)
    assert (1 + sx**2 + sy**2) ** 2 * (1 + sx / 2 + sx**2 / 4 + sy**2 / 8) < 128

    w = sp.Symbol("w", real=True)  # receiving ordinate during the independent check

    def physical_integral(source_plane, field, dx, dy):
        # Slopes always run from the lower face to the upper face, even when
        # the upper face emits. The filter is positive since 1+d/2+d²/4 > 0.
        distance_squared = 1 + dx**2 + dy**2
        transmission = distance_squared**2 * (1 + dx / 2 + dx**2 / 4 + dy**2 / 8) / 128
        density = sp.cancel(transmission / (sp.pi * distance_squared**2))
        return source_plane.integrate(density * field).xreplace({u: x, w: y})

    for x_bounds, y_bounds, reference in [
        ((-27, 53), (-42, 18), "0.800255003367399540"),
        ((2, 82), (-22, 38), "0.800281122962791715"),
    ]:
        wall = rectangular_plane(
            tuple(q(z, 100) for z in x_bounds),
            tuple(q(z, 100) for z in y_bounds),
            (35 - 12 * x + 9 * y) / 100,
            (5 - y) / 10,
            origin=(0, 0, 1),
            orientation=-1,
        )
        dx, dy = u - x, v - y
        transmission = (1 + dx**2 + dy**2) ** 2 * (1 + dx / 2 + dx**2 / 4 + dy**2 / 8) / 128
        law = plane_exchange(paper.geometry, wall.geometry, transmission)
        assert law.rank == 4
        paper_field, wall_field = settle_planes(paper, wall, law)
        for face, field, incoming in [
            (paper, paper_field, physical_integral(wall, wall_field, x - u, y - w)),
            (wall, wall_field, physical_integral(paper, paper_field, u - x, w - y)),
        ]:
            assert sp.cancel(field - face.emission - face.reflectance * incoming) == 0

        total = paper.integrate(paper_field).evalf(24)
        assert abs(total - q(reference)) < q(1, 10**18)
        print(f"Wall bounds (cm) {x_bounds} × {y_bounds}, whole paper {total}")


if __name__ == "__main__":
    check_rank_four_pair()
