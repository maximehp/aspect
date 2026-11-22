"""Exact acceptance checks for the whole-surface research API.

Run from the repository root: uv run --with sympy -m research.lighting.check_plane_optics
"""

from dataclasses import replace

import sympy as sp

from .finite_rank_planes import (
    check_rank_four_pair,
    plane_exchange,
    rational_rank,
    rectangular_plane,
    settle_planes,
    surface_exchange,
)
from .region_optics import (
    Camera,
    polygon_moment,
    project_chart_region,
    project_rectangle,
    rectangle_exchange,
    rectangle_integral,
    rectangle_transfer,
    sphere_zone_integral,
)
from .surface_geometry import (
    RayFamily,
    Rectangle,
    SurfaceChart,
    clear_segment,
    plane_visibility,
    reflect_direction,
    u,
    v,
    vector,
    x,
    y,
)

Q = sp.Rational
A = Rectangle((0, 0, 0), (1, 0, 0), (0, 1, 0), (-1, 1), (-1, 1))
B = replace(A, origin=(0, 0, 1), orientation=-1)
camera = Camera((0, 0, -1), (1, 0, 0), (0, 1, 0), 1)


def equal(a, b):
    assert sp.simplify(sp.expand_log(a - b, force=False)) == 0, (a, b)


def check_rank_and_reciprocity():
    cross = 2 + x * u + y * v
    expr = sp.expand((1 + x * u) * (1 + y * v) * cross) / sp.expand(
        (1 + x * x) * (2 + v * v) * cross
    )
    law = rational_rank(expr)
    assert law.rank == 4
    equal(expr, sum(a * b.xreplace({x: u, y: v}) for a, b in law.factors))
    equal(law.reverse().density, expr.xreplace({x: u, y: v, u: x, v: y}))
    assert rational_rank(0).rank == 0 and rational_rank(1 / (2 + x * x + u * u)).rank == sp.oo
    algebraic = sp.sqrt(2) + sp.pi
    assert rational_rank((algebraic * x + y) * (u / algebraic + v)).rank == 1
    assert plane_exchange(A, B).rank == sp.oo
    assert plane_exchange(A, replace(B, orientation=1)).rank == 0
    try:
        rational_rank(sp.sin(x * u))
    except ValueError:
        pass
    else:
        raise AssertionError("An ineligible branch was classified as rational")

    left = rectangular_plane((0, 1), (0, 2), x, 0)
    right = rectangular_plane((0, 3), (0, 1), 1 + y, 0)
    law = rational_rank((x + y) * (2 + u) / (1 + v))
    equal(
        left.integrate((1 + x) * law.transfer(right, 1 + y)),
        right.integrate((1 + y) * law.reverse().transfer(left, 1 + x)),
    )
    assert settle_planes(left, right, law) == (x, 1 + y)
    # Opposite sides of disjoint open pieces of one inward sphere, with a
    # different parameter speed on the second piece. Area reciprocity remains exact.
    sphere = SurfaceChart.sphere((0, 0, 0), 2)
    one = SurfaceChart(sphere.position, x < 0, -1)
    other = SurfaceChart(sphere.position.xreplace({x: 2 * x + 1}), x > 0, -1)
    spherical = surface_exchange(one, other)
    assert spherical.rank == 1
    equal(spherical.density, 1 / (16 * sp.pi))
    cylinder = SurfaceChart.cylinder((0, 0, 0), 3, (-2, 2))
    equal(cylinder.area_density, 6 / (1 + x * x))
    assert cylinder.domain.subs(y, 3) == sp.false


def check_visibility_and_mirrors():
    screen = replace(A, origin=(0, 0, Q(1, 2)), x_bounds=(-1, 0))
    rel = plane_visibility(A, B, [screen])
    assert rel.area == "partial"
    for px, wx, visible in [(-1, 0, False), (0, 0, False), (-1, 1, False), (0, 1, True)]:
        assert bool(rel.predicate.subs({x: px, y: 0, u: wx, v: 0})) == visible
    # The two half screens together cover the whole pair.
    assert plane_visibility(A, B, [screen, replace(screen, x_bounds=(0, 1))]).area == "blocked"
    assert plane_visibility(A, B, [replace(screen, x_bounds=(2, 3))]).area == "clear"
    assert plane_visibility(A, B, [replace(screen, origin=(0, 0, 0))]).area == "clear"
    touch = plane_visibility(A, B, [replace(screen, x_bounds=(1, 2))])
    assert touch.area == "clear" and touch.predicate.subs({x: 1, y: 0, u: 1, v: 0}) == sp.false
    dx, dy = u - x, v - y
    transmission = (1 + dx * dx + dy * dy) ** 2 / 100
    assert plane_exchange(A, B, transmission).rank == 1
    assert plane_exchange(A, B, transmission, [screen]).rank == sp.oo
    assert plane_exchange(A, B, transmission, [screen, replace(screen, x_bounds=(0, 1))]).rank == 0
    # The open chord excludes endpoints. A coplanar chord may just graze a corner.
    for start, end, clear in [
        ((0, 0, 1), (0, 0, 0), True),
        ((0, 0, -1), (0, 0, 1), False),
        ((-2, 0, 0), (2, 0, 0), False),
        ((-2, 2, 0), (0, 0, 0), False),
        ((-2, 0, 0), (0, 2, 0), False),
        ((-2, 0, 0), (-1, 1, 0), True),
        ((-2, 1, 0), (2, 1, 0), False),
        ((-2, 2, 0), (2, 2, 0), True),
        ((0, 0, 0), (0, 0, 0), True),
    ]:
        assert bool(clear_segment(start, end, [A])) == clear
        assert bool(clear_segment(end, start, [A])) == clear
    oblique = replace(screen, axis_x=(Q(3, 5), 0, Q(4, 5)), x_bounds=(-1, 1))
    angular_mask = plane_visibility(A, B, [oblique])
    assert angular_mask.area == "unclassified"
    for a, expected in [(0, False), (1, True)]:
        assert bool(angular_mask.predicate.subs({x: a, y: 0, u: a, v: 0})) == expected
    try:
        plane_exchange(A, B, transmission, [oblique])
    except NotImplementedError:
        pass
    else:
        raise AssertionError("Unclassified oblique visibility was published as a rank")

    r = RayFamily((x, y, 1), (Q(1, 4), 0, -1))
    reflection = r.reflect(A)
    assert reflection.origin == vector((x + Q(1, 4), y, 0))
    assert reflection.direction == vector((Q(1, 4), 0, 1))
    assert reflection.domain.subs({x: 0, y: 1}) == sp.true
    assert reflection.domain.subs({x: 1, y: 0}) == sp.false
    masked = r.reflect(A, [screen])
    assert masked.domain.subs({x: -Q(1, 2), y: 0}) == sp.false
    assert masked.domain.subs({x: 0, y: 0}) == sp.true
    twice = reflection.reflect(B)
    assert twice.direction == r.direction and twice.origin == vector((x + Q(1, 2), y, 1))
    assert twice.domain.subs({x: 0, y: 0}) == sp.true
    assert twice.domain.subs({x: Q(3, 4), y: 0}) == sp.false
    assert RayFamily((0, 0, 1), (1, 0, 0)).reflect(A).domain == sp.false
    assert RayFamily((0, 0, 1), (0, 0, 1)).reflect(A).domain == sp.false
    d, n = vector((x, 1, -1)), (1, 2, 3)
    assert reflect_direction(reflect_direction(d, n), n) == d


def check_endpoints():
    # Differentiate the *assembled* rectangle primitive in two independent
    # source bounds to recover the original continuous area density.
    a, b = sp.symbols("a b", positive=True)
    source = replace(A, x_bounds=(0, a), y_bounds=(0, b))
    field = 2 + 3 * x - y + 4 * x * y
    at_origin = rectangle_transfer(source, B, field).subs({x: 0, y: 0})
    equal(at_origin.diff(a, b), field.subs({x: a, y: b}) / (sp.pi * (1 + a * a + b * b) ** 2))
    one = replace(A, x_bounds=(0, 1), y_bounds=(0, 1))
    two = replace(B, x_bounds=(0, 1), y_bounds=(0, 1))
    expected = (
        2 / sp.pi * (sp.log(Q(4, 3)) / 2 + 2 * sp.sqrt(2) * sp.atan(1 / sp.sqrt(2)) - sp.pi / 2)
    )
    equal(rectangle_exchange(one, two), expected)
    moved = replace(two, origin=(Q(1, 4), Q(1, 3), 2), x_bounds=(0, 2))
    equal(rectangle_exchange(one, moved), rectangle_exchange(moved, one))
    equal(rectangle_integral(1 / ((1 + x) * (2 + y) ** 2), (0, 1), (0, 1)), sp.log(2) / 6)
    try:
        rectangle_integral(1 / (1 - x), (0, 1), (0, 1))
    except ValueError:
        pass
    else:
        raise AssertionError("A boundary pole was integrated as a regular moment")


def check_projection():
    # The screen crop and the projected blocker occupy positive areas.
    ortho = replace(camera, focal_length=None)
    half = replace(A, origin=(0, 0, 0), x_bounds=(-1, 0))
    view = project_rectangle(
        B, 1 + x, ortho, window=((-1, Q(1, 2)), (-1, 1)), blockers=(half, half)
    )
    equal(view.integral, Q(5, 4))
    assert len(view.image_polygons) == 1
    equal(project_rectangle(B, 1 / (2 + x), ortho).integral, 2 * sp.log(3))
    assert view.image_domain.subs({x: 0, y: 0}) == sp.false
    assert view.image_domain.subs({x: Q(1, 2), y: 0}) == sp.true
    # A zero-area crop leaves a visible edge, and an edge-on opaque sheet
    # removes a line of image directions without changing the integral.
    edge = project_rectangle(B, 1, ortho, window=((1, 2), (-1, 1)))
    assert edge.integral == 0 and edge.image_domain.subs({x: 1, y: 0}) == sp.true
    edge_on = replace(A, axis_x=(0, 0, 1), x_bounds=(0, Q(1, 2)))
    line = project_rectangle(B, 1, ortho, blockers=[edge_on])
    assert line.integral == 4 and line.image_domain.subs({x: 0, y: 0}) == sp.false
    assert line.image_domain.subs({x: Q(1, 2), y: 0}) == sp.true
    equal(project_rectangle(B, 1, camera, blockers=(half,)).integral, Q(1, 2))
    assert project_rectangle(A, 1, camera).integral == 0
    # A tilted image has a nonconstant depth Jacobian. Integrate the known
    # image-space strip independently of the production chart-edge primitive.
    tilt = Rectangle((0, 0, 2), (Q(3, 5), 0, Q(4, 5)), (0, 1, 0), (0, 1), (0, 1), -1)
    eye = replace(camera, origin=(0, 0, 0))
    result = project_rectangle(tilt, x * x, eye)
    assert result.image_domain.subs({x: Q(3, 4), y: 0}) == sp.false
    equal(result.image_field, (10 * x / (3 - 4 * x)) ** 2)
    equal(
        result.integral,
        sp.integrate((10 * x / (3 - 4 * x)) ** 2 * (3 - 4 * x) / 6, (x, 0, Q(3, 14))),
    )
    equal(polygon_moment(x * y, [(0, 0), (0, 1), (1, 0)]), Q(1, 24))
    # Front silhouette of a unit sphere centered three units in front of the eye.
    equal(sphere_zone_integral((0, 0, 3), 1, (-1, -Q(1, 3)), eye, lambda X, Y, Z: 1), sp.pi / 8)
    equal(sphere_zone_integral((0, 0, 3), 1, (-1, -Q(1, 3)), eye, lambda X, Y, Z: X), 0)
    equal(
        sphere_zone_integral(
            (0, 0, 3), 1, (-1, 0), replace(eye, focal_length=None), lambda X, Y, Z: 1 + X * X
        ),
        5 * sp.pi / 4,
    )
    # A supplied exact primitive can also consume a nonpolynomial field.
    chart = B.chart

    def exponential_patch(density, region):
        assert region == chart.domain
        return sp.integrate(density, (x, -1, 1), (y, -1, 1))

    _, _, weighted = project_chart_region(chart, sp.exp(x), camera, exponential_patch)
    equal(weighted, (sp.E - 1 / sp.E) / 2)


def check_plane_workflow():
    lower = rectangular_plane((0, 1), (0, 1), x + y, Q(1, 2))
    upper = rectangular_plane((0, 1), (0, 1), 1 + x * y, Q(1, 3), origin=(0, 0, 1), orientation=-1)
    distance2 = 1 + (u - x) ** 2 + (v - y) ** 2
    # A passive reciprocal filter on these faces gives constant density 1/(10 pi).
    law = plane_exchange(lower.geometry, upper.geometry, distance2**2 / 10)
    assert law.rank == 1
    lower_field, upper_field = settle_planes(lower, upper, law)
    gain = 1 / (10 * sp.pi)
    upper_mean = (Q(5, 4) + gain / 3) / (1 - gain**2 / 6)
    equal(lower_field, x + y + gain * upper_mean / 2)
    equal(upper.integrate(upper_field), upper_mean)
    eye = Camera((0, 0, Q(1, 2)), (1, 0, 0), (0, -1, 0))
    crop = project_rectangle(lower.geometry, lower_field, eye, ((0, Q(1, 2)), (-1, 0)))
    equal(crop.integral, Q(3, 8) + gain * upper_mean / 4)

    # The documented nominal artwork footprints in metres, in a common chart.
    h, a, b = Q(1, 25), Q(17, 5), Q(37, 20)
    wall = replace(A, x_bounds=(-a, a), y_bounds=(0, 2 * b))
    paper = replace(
        B, origin=(0, 0, h), x_bounds=(-Q(61, 100), Q(111, 100)), y_bounds=(Q(96, 100), Q(292, 100))
    )
    assert plane_exchange(wall, paper).rank == sp.oo
    first_crossing = rectangle_transfer(wall, paper)
    sa, sb = sp.sqrt(h * h + a * a), sp.sqrt(h * h + b * b)
    equal(
        first_crossing.subs({x: 0, y: b}),
        2 * (a * sp.atan(b / sa) / sa + b * sp.atan(a / sb) / sb) / sp.pi,
    )


if __name__ == "__main__":
    for check in (
        check_rank_and_reciprocity,
        check_visibility_and_mirrors,
        check_endpoints,
        check_projection,
        check_plane_workflow,
        check_rank_four_pair,
    ):
        check()
        print(check.__name__, "passed", flush=True)
