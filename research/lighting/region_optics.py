"""Endpoint integration and projection of known fields on continuous regions."""

from dataclasses import dataclass
from functools import cached_property
from itertools import product

import sympy as sp
from sympy.core.relational import Relational

if __package__:
    from .surface_geometry import (
        clear_segment,
        exact_expression,
        interval,
        unit_frame,
        vector,
        x,
        y,
    )
else:
    from surface_geometry import clear_segment, exact_expression, interval, unit_frame, vector, x, y


def _axis_moment(symbol, degree, denominator, a, b):
    if not denominator.has(symbol):
        return (b ** (degree + 1) - a ** (degree + 1)) / ((degree + 1) * denominator)
    num, den = sp.fraction(sp.cancel(symbol**degree / denominator))
    quotient, remainder = sp.div(num, den, symbol)
    result = sum(
        k * (b ** (i + 1) - a ** (i + 1)) / (i + 1) for (i,), k in sp.Poly(quotient, symbol).terms()
    )
    if remainder == 0:
        return result
    for root, m in sp.Poly(den, symbol).all_roots(multiple=False):
        if root.is_real is None:
            raise NotImplementedError("The pole's real branch must be decidable")
        if root.is_real and a <= root <= b:
            raise ValueError("The area moment has a pole on its interval")
        rest = sp.div(den, (symbol - root) ** m, symbol, domain="EX")[0]
        regular = remainder / rest
        for j in range(m):
            order = m - j
            coef = regular.diff(symbol, j).subs(symbol, root) / sp.factorial(j)
            if order == 1:
                # Nonreal poles stay in one open half-plane along the real edge.
                value = (
                    sp.log(abs((b - root) / (a - root)))
                    if root.is_real
                    else sp.log(b - root) - sp.log(a - root)
                )
            else:
                value = ((b - root) ** (1 - order) - (a - root) ** (1 - order)) / (1 - order)
            result += coef * value
    return result


def rectangle_integral(field, x_bounds, y_bounds):
    """Polynomial moments and regular rational moments with separable axis denominators."""
    a, b = interval(x_bounds)
    c, d = interval(y_bounds)
    numerator, denominator = sp.fraction(sp.together(exact_expression(field)))
    dx = dy = sp.S.One
    if denominator.has(x, y):
        numerator, denominator = sp.fraction(sp.cancel(numerator / denominator))
        parts = sp.separatevars(denominator, symbols=(x, y), dict=True)
        if parts is None:
            raise NotImplementedError("This rectangle density needs a joint area primitive")
        dx, dy, denominator = parts[x], parts[y], parts["coeff"]
    terms = sp.Poly(numerator, x, y).terms()
    mx = {i: _axis_moment(x, i, dx, a, b) for i in {powers[0] for powers, _ in terms}}
    my = {j: _axis_moment(y, j, dy, c, d) for j in {powers[1] for powers, _ in terms}}
    return sum(coef * mx[i] * my[j] for (i, j), coef in terms) / denominator


def _parallel_gap(source, receiver):
    if source.normal.cross(receiver.normal) != sp.zeros(3, 1):
        raise NotImplementedError("This rectangle endpoint law requires parallel faces")
    distance = source.normal.dot(receiver.origin - source.origin)
    if distance <= 0 or source.normal.dot(receiver.normal) >= 0:
        return sp.S.Zero
    return distance


def rectangle_transfer(source, receiver, field=1):
    """A clear bilinear rectangle source produces an expression on the whole receiver."""
    h = _parallel_gap(source, receiver)
    if h == 0:
        return h
    s, t = source.coordinates(receiver.chart.position)
    a, b = sp.Dummy("a"), sp.Dummy("b")
    poly = sp.Poly(exact_expression(field).xreplace({x: s + a, y: t + b}), a, b)
    if any(i > 1 or j > 1 for i, j in poly.monoms()):
        raise NotImplementedError("The parallel gap primitive requires a bilinear source")
    coeff = [poly.coeff_monomial(term) for term in (1, a, b, a * b)]
    terms = []
    for i, j in product(range(2), repeat=2):
        du, dv = source.x_bounds[i] - s, source.y_bounds[j] - t
        ru, rv = sp.sqrt(h * h + du * du), sp.sqrt(h * h + dv * dv)
        along_v, along_u = sp.atan(dv / ru) / ru, sp.atan(du / rv) / rv
        primitives = (
            du * along_v + dv * along_u,
            -h * h * along_v,
            -h * h * along_u,
            -h * h * sp.log(h * h + du * du + dv * dv) / 2,
        )
        terms.append((-1) ** (i + j) * sum(k * f for k, f in zip(coeff, primitives)))
    return sum(terms) / (2 * sp.pi)


def rectangle_exchange(first, second):
    """Whole-area unit exchange between clear, axis-aligned parallel rectangles."""
    h = _parallel_gap(first, second)
    if h == 0:
        return h
    if abs(first.axis_x.dot(second.axis_x)) not in (0, 1):
        raise NotImplementedError("The double rectangle primitive requires aligned edge axes")
    corners = [first.coordinates(second.chart.at(a, b)) for a, b in second.polygon]
    ranges = [(min(axis), max(axis)) for axis in zip(*corners)]
    bounds = (first.x_bounds, first.y_bounds)

    def primitive(z, d):
        return (
            (z * z - d * d) * sp.log(z * z + d * d) / 2 - 3 * z * z / 2 + 2 * d * z * sp.atan(z / d)
        )

    total = 0
    for k in (0, 1):
        a, b = bounds[1 - k]
        c, e = ranges[1 - k]
        for i, j in product(range(2), repeat=2):
            d = sp.sqrt(h * h + (bounds[k][i] - ranges[k][j]) ** 2)
            edge = (
                primitive(b - c, d)
                - primitive(a - c, d)
                - primitive(b - e, d)
                + primitive(a - e, d)
            )
            total -= (-1) ** (i + j) * edge
    return total / (4 * sp.pi)


def _area2(poly):
    return sum(a * d - b * c for (a, b), (c, d) in zip(poly, poly[1:] + poly[:1]))


def _clip(poly, line):
    """Clip a convex chart polygon by line >= 0. Keep its positive-area closure."""
    if not poly:
        return ()
    values = [line.xreplace({x: a, y: b}) for a, b in poly]
    result = []
    for i, p in enumerate(poly):
        q, a, b = poly[i - 1], values[i - 1], values[i]
        if a * b < 0:
            result.append(tuple(sp.cancel((a * t - b * s) / (a - b)) for s, t in zip(q, p)))
        if b >= 0:
            result.append(p)
    return tuple(result) if len(result) >= 3 and _area2(result) != 0 else ()


def _subtract(poly, sides):
    # Each emitted piece is outside the first failed side of the convex shadow.
    pieces = []
    for side in sides:
        if not poly:
            break
        if side == 0:
            continue
        outside = _clip(poly, -side)
        if outside:
            pieces.append(outside)
        poly = _clip(poly, side)
    return pieces


def polygon_moment(field, polygon, depth=1, power=0):
    """Polygon edge primitive, including separable rational moments on axis rectangles."""
    field, depth = exact_expression(field), exact_expression(depth)
    if not isinstance(power, int) or power < 0:
        raise ValueError("Expected a nonnegative integer depth power")
    poly = tuple(tuple(map(exact_expression, p)) for p in polygon)
    if len(poly) < 3:
        return sp.S.Zero
    if _area2(poly) < 0:
        poly = poly[::-1]
    if power == 0:
        depth = sp.S.One
    dpoly = sp.Poly(depth, x, y)
    if dpoly.total_degree() > 1 or any(depth.xreplace({x: a, y: b}) <= 0 for a, b in poly):
        raise ValueError("Projected depth must be affine and positive on the region")
    if field.is_polynomial(x, y) is not True and len(poly) == 4:
        horizontal, vertical = (sorted(set(values)) for values in zip(*poly))
        if len(horizontal) == len(vertical) == 2 and set(poly) == set(
            product(horizontal, vertical)
        ):
            return rectangle_integral(field / depth**power, horizontal, vertical)

    # Change coordinates to (s,t)=(depth, transverse), then apply Green to
    # an antiderivative in t. Each remaining edge integral is polynomial or
    # a sum of explicit powers of depth and a logarithm.
    s, t = sp.Dummy("s"), sp.Dummy("t")
    dx, dy = depth.diff(x), depth.diff(y)
    if dx == dy == 0:
        transformed, points = field.xreplace({x: s, y: t}) / depth**power, poly
        scale, power = sp.S.One, 0
    else:
        z0 = depth.xreplace({x: 0, y: 0})
        if dx != 0:
            substitutions, transverse, scale = {x: (s - z0 - dy * t) / dx, y: t}, 1, dx
        else:
            substitutions, transverse, scale = {x: t, y: (s - z0 - dx * t) / dy}, 0, -dy
        transformed = field.xreplace(substitutions)
        points = tuple((depth.xreplace({x: a, y: b}), (a, b)[transverse]) for a, b in poly)
    anti = sp.Poly(transformed, t).integrate().as_expr()
    total = 0
    for (a, b), (c, d) in zip(points, points[1:] + points[:1]):
        if a == c:
            continue
        edge = sp.Poly(anti.subs(t, b + (s - a) * (d - b) / (c - a)), s)
        for (i,), coefficient in edge.terms():
            n = i - power + 1
            integral = (c**n - a**n) / n if n else sp.log(c / a)
            total -= coefficient * integral
    return sp.factor_terms(total / scale)


@dataclass(frozen=True)
class Camera:
    origin: tuple
    right: tuple
    up: tuple
    focal_length: object = None  # None selects orthographic projection.

    def __post_init__(self):
        right, up = unit_frame(self.right, self.up)
        object.__setattr__(self, "origin", vector(self.origin))
        object.__setattr__(self, "right", right)
        object.__setattr__(self, "up", up)
        if self.focal_length is not None:
            f = exact_expression(self.focal_length)
            if not f.is_positive:
                raise ValueError("The focal length must be positive")
            object.__setattr__(self, "focal_length", f)

    @cached_property
    def forward(self):
        return self.right.cross(self.up)

    def coordinates(self, point):
        q = point - self.origin
        return self.right.dot(q), self.up.dot(q), self.forward.dot(q)


@dataclass(frozen=True)
class ProjectedRegion:
    chart_polygons: tuple
    image_polygons: tuple
    image_field: object
    integral: object
    image_domain: object = sp.false


def _shadow(rectangle, blocker, camera):
    """Pull a blocker's four edges and strict depth order back to the target chart."""
    point, n = rectangle.chart.position, blocker.normal
    ht = n.dot(point - blocker.origin).expand()
    if ht == 0:  # The optical segment ends in the blocker's plane.
        return None
    if camera.focal_length is None:
        rate = n.dot(camera.forward)
        if rate == 0:
            return None  # Edge-on blocker has zero projected area.
        back = ht / rate
        depth = camera.coordinates(point)[2]
        if sp.expand(depth - back) == 0:
            return None  # Blocker at the ray origin.
        hit = point - back * camera.forward
        return [back, depth - back, *blocker.sides(*blocker.coordinates(hit))]
    he = n.dot(camera.origin - blocker.origin)
    if he == 0:
        return None
    sign = sp.sign(he)
    start = blocker.sides(*blocker.coordinates(camera.origin))
    end = blocker.sides(*blocker.coordinates(point))
    return [-sign * ht, *(sign * (he * q - ht * p) for p, q in zip(start, end))]


def project_rectangle(rectangle, field, camera, window=None, blockers=(), near=0, primitive=None):
    """Project an oriented known face onto a screen, clipping its actual visible area.

    An optional primitive(field, chart_polygon, depth, power) integrates the
    specified density exactly for field classes beyond the polynomial default.
    """
    field, near = exact_expression(field), exact_expression(near)
    blockers = tuple(blockers)
    if near < 0:
        raise ValueError("Near depth must be nonnegative")
    point = rectangle.chart.position
    a, b, z = camera.coordinates(point)
    f = camera.focal_length
    n = rectangle.normal
    facing = -n.dot(camera.forward) if f is None else n.dot(camera.origin - rectangle.origin)
    if facing <= 0 or sp.expand(z) == 0:
        return ProjectedRegion((), (), sp.S.Zero, sp.S.Zero)
    poly = _clip(rectangle.polygon, z - near)
    scale, depth = (sp.S.One, sp.S.One) if f is None else (f, z)
    if window is not None:
        left, right = interval(window[0])
        bottom, top = interval(window[1])
        for side in (
            scale * a - left * depth,
            right * depth - scale * a,
            scale * b - bottom * depth,
            top * depth - scale * b,
        ):
            poly = _clip(poly, side)
    regions = [poly] if poly else []
    for blocker in blockers:
        sides = _shadow(rectangle, blocker, camera)
        if sides is not None:
            regions = [piece for region in regions for piece in _subtract(region, sides)]
    screen = (scale * a / depth, scale * b / depth)
    if any(depth.xreplace({x: i, y: j}) <= 0 for region in regions for i, j in region):
        raise ValueError("Unbounded image at the pinhole horizon; supply a finite clip")
    image_polys = tuple(
        tuple(tuple(sp.cancel(k.xreplace({x: i, y: j})) for k in screen) for i, j in region)
        for region in regions
    )
    if f is None:
        start = camera.origin + x * camera.right + y * camera.up
        direction = camera.forward
    else:
        start = camera.origin
        direction = x * camera.right + y * camera.up + f * camera.forward
    denominator = n.dot(direction)
    hit = start + direction * n.dot(rectangle.origin - start) / denominator
    i, j = rectangle.coordinates(hit)
    # Polygons are area closures. For exact edge ownership, keep the ray test
    # on screen coordinates, including blockers whose projected area is zero.
    hit_depth = sp.cancel(camera.coordinates(hit)[2])
    inside = sp.And(
        hit_depth > 0,
        hit_depth >= near,
        *(sp.cancel(side) >= 0 for side in rectangle.sides(i, j)),
        clear_segment(start, hit, blockers),
    )
    if window is not None:
        inside = sp.And(inside, x >= left, x <= right, y >= bottom, y <= top)

    # Clear variable denominators before testing a parallel screen ray.
    def cleared(relation):
        num, den = sp.fraction(sp.cancel(relation.lhs - relation.rhs))
        return relation.func(num * den, 0)

    image_domain = sp.And(
        sp.Ne(denominator, 0), inside.replace(lambda expr: isinstance(expr, Relational), cleared)
    )
    image_field = field.xreplace({x: sp.cancel(i), y: sp.cancel(j)})
    power = 0 if f is None else 3
    integrate = polygon_moment if primitive is None else primitive
    total = sum(
        (
            exact_expression(integrate(field * scale**2 * facing, region, depth, power))
            for region in regions
        ),
        sp.S.Zero,
    )
    if total.has(x, y):
        raise ValueError("Projected region primitive left free chart coordinates")
    return ProjectedRegion(tuple(regions), image_polys, image_field, total, image_domain)


def project_chart_region(chart, field, camera, primitive):
    """Project a known, first-visible chart branch using its direct area primitive.

    The primitive receives the flat-image density in chart coordinates and the
    exact domain predicate. It must respect the domain and finish the integral.
    """
    a, b, z = camera.coordinates(chart.position)
    f = camera.focal_length
    if f is None:
        image_map = (a, b)
        facing = -chart.area_vector.dot(camera.forward)
        jacobian = facing
    else:
        image_map = (f * a / z, f * b / z)
        facing = chart.area_vector.dot(camera.origin - chart.position)
        jacobian = f**2 * facing / z**3
    visible = sp.And(chart.domain, z > 0, facing > 0)
    if visible is sp.false:
        return image_map, visible, sp.S.Zero
    result = exact_expression(primitive(sp.factor(exact_expression(field) * jacobian), visible))
    if result.has(x, y):
        raise ValueError("Chart primitive left free chart coordinates")
    return image_map, visible, result


def sphere_zone_integral(center, radius, heights, camera, field, orientation=1):
    """Polynomial radiance over a complete visible spherical latitude band.

    Heights are fractions of radius along camera.forward. field(X,Y,Z) returns
    the polynomial in world coordinates. The domain can include an axial cap.
    """
    center, r = vector(center), exact_expression(radius)
    lo, hi = interval(heights)
    if not r.is_positive or lo < -1 or hi > 1 or orientation not in (-1, 1):
        raise ValueError("Invalid spherical zone")
    eye = camera.origin - center
    ex, ey, ez = (axis.dot(eye) for axis in (camera.right, camera.up, camera.forward))
    a, b, z = sp.symbols("_nx _ny _nz", real=True, cls=sp.Dummy)
    world = center + r * (a * camera.right + b * camera.up + z * camera.forward)
    polynomial = exact_expression(field(*world))
    if camera.focal_length is None:
        lo = max(lo, ez / r)
        if orientation == 1:
            hi = min(hi, sp.S.Zero)
        else:
            lo = max(lo, sp.S.Zero)
        if lo >= hi:
            return sp.S.Zero
        polynomial *= -orientation * z
        power = 0
    else:
        if r * hi <= ez:
            return sp.S.Zero
        if r * lo <= ez:
            raise ValueError("Clip the spherical zone at positive pinhole depth")
        lateral = sp.sqrt(ex**2 + ey**2)
        length = sp.sqrt(eye.dot(eye))
        limits = [lo, hi]
        if length != 0:
            limits += [h for h in (ez / length, -ez / length) if lo < h < hi]
        signs = [
            orientation * (ez * h - r + s * lateral * sp.sqrt(1 - h * h))
            for h in limits
            for s in (-1, 1)
        ]
        if max(signs) <= 0:
            return sp.S.Zero
        if min(signs) < 0:
            raise NotImplementedError("Split the band at the partial silhouette")
        polynomial *= orientation * (ex * a + ey * b + ez * z - r) * camera.focal_length**2
        power = 3
    # The integral around each latitude kills odd powers. The even powers
    # leave a univariate polynomial times the pinhole depth denominator.
    marginal = sp.S.Zero
    for (i, j, k), coefficient in sp.Poly(polynomial, a, b, z).terms():
        if i % 2 or j % 2:
            continue
        m, n = i // 2, j // 2
        angle = (
            2
            * sp.pi
            * sp.factorial(i)
            * sp.factorial(j)
            / (4 ** (m + n) * sp.factorial(m) * sp.factorial(n) * sp.factorial(m + n))
        )
        marginal += coefficient * angle * (1 - z * z) ** (m + n) * z**k
    t = sp.Dummy("depth")
    coeffs = sp.Poly(marginal.subs(z, (t + ez) / r), t)
    low, high = r * lo - ez, r * hi - ez
    out = 0
    for (i,), coefficient in coeffs.terms():
        n = i - power + 1
        out += coefficient * ((high**n - low**n) / n if n else sp.log(high / low))
    return sp.factor_terms(r * out)
