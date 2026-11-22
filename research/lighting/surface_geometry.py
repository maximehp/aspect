"""Exact surface charts, rectangular apertures and transformations of ray families."""

from dataclasses import dataclass
from functools import cached_property
from itertools import product

import sympy as sp

x, y, u, v = sp.symbols("x y u v", real=True)


def exact_expression(value):
    value = sp.sympify(value)
    if value.has(sp.Float, sp.Integral, sp.nan, sp.zoo, sp.oo, -sp.oo):
        raise ValueError("Use finite exact expressions with completed integrals")
    return value


def vector(components):
    values = sp.ImmutableMatrix([exact_expression(z) for z in components])
    if values.shape != (3, 1):
        raise ValueError("A spatial vector needs three components")
    return values


def unit_frame(right, up):
    right, up = vector(right), vector(up)
    if any(sp.simplify(z) != 0 for z in (right.dot(right) - 1, up.dot(up) - 1, right.dot(up))):
        raise ValueError("The two chart axes must be orthonormal")
    return right, up


def interval(bounds):
    start, end = map(exact_expression, bounds)
    if not (end - start).is_positive:
        raise ValueError("Expected an exactly ordered nonempty interval")
    return start, end


@dataclass(frozen=True)
class SurfaceChart:
    """A regular oriented parameterization in (x,y), restricted to its domain."""

    position: sp.ImmutableMatrix
    domain: object = sp.true
    orientation: int = 1

    def __post_init__(self):
        object.__setattr__(self, "position", vector(self.position))
        object.__setattr__(self, "domain", exact_expression(self.domain))
        if exact_expression(self.orientation) not in (-1, 1):
            raise ValueError("Chart orientation must be +1 or -1")
        if self.area_vector == sp.zeros(3, 1):
            raise ValueError("Degenerate surface parameterization")

    @cached_property
    def area_vector(self):
        return self.orientation * self.position.diff(x).cross(self.position.diff(y)).applyfunc(
            sp.factor
        )

    @cached_property
    def area_density(self):
        return sp.sqrt(sp.factor(self.area_vector.dot(self.area_vector)))

    def at(self, a, b):
        return self.position.xreplace({x: exact_expression(a), y: exact_expression(b)})

    @classmethod
    def sphere(cls, center, radius, domain=sp.true):
        """Outward stereographic chart of a sphere, excluding its south pole."""
        r = exact_expression(radius)
        if not r.is_positive:
            raise ValueError("Expected a positive sphere radius")
        t = x * x + y * y
        return cls(vector(center) + r * vector((2 * x, 2 * y, 1 - t)) / (1 + t), domain)

    @classmethod
    def cylinder(cls, center, radius, height_bounds):
        """Outward tangent-half-angle chart of a finite circular cylinder's side."""
        r = exact_expression(radius)
        if not r.is_positive:
            raise ValueError("Expected a positive cylinder radius")
        lo, hi = interval(height_bounds)
        return cls(
            vector(center) + vector((r * (1 - x * x) / (1 + x * x), 2 * r * x / (1 + x * x), y)),
            sp.And(y >= lo, y <= hi),
        )


@dataclass(frozen=True)
class Rectangle:
    origin: tuple
    axis_x: tuple
    axis_y: tuple
    x_bounds: tuple
    y_bounds: tuple
    orientation: int = 1

    def __post_init__(self):
        if exact_expression(self.orientation) not in (-1, 1):
            raise ValueError("Rectangle orientation must be +1 or -1")
        axes = unit_frame(self.axis_x, self.axis_y)
        for name, value in zip(
            ("origin", "axis_x", "axis_y", "x_bounds", "y_bounds"),
            (vector(self.origin), *axes, interval(self.x_bounds), interval(self.y_bounds)),
        ):
            object.__setattr__(self, name, value)

    @cached_property
    def normal(self):
        return self.orientation * self.axis_x.cross(self.axis_y)

    @cached_property
    def polygon(self):
        a, b = self.x_bounds
        c, d = self.y_bounds
        return ((a, c), (b, c), (b, d), (a, d))

    @cached_property
    def chart(self):
        return SurfaceChart(
            self.origin + x * self.axis_x + y * self.axis_y,
            sp.And(*(bound >= 0 for bound in self.sides(x, y))),
            self.orientation,
        )

    def coordinates(self, point):
        d = point - self.origin
        return self.axis_x.dot(d), self.axis_y.dot(d)

    def sides(self, a, b):
        return (
            a - self.x_bounds[0],
            self.x_bounds[1] - a,
            b - self.y_bounds[0],
            self.y_bounds[1] - b,
        )


def reflect_direction(direction, normal):
    d, n = vector(direction), vector(normal)
    norm2 = sp.factor(n.dot(n))
    if norm2 == 0:
        raise ValueError("Reflection requires a regular surface normal")
    return (d - 2 * d.dot(n) * n / norm2).applyfunc(sp.cancel)


@dataclass(frozen=True)
class RayFamily:
    origin: tuple
    direction: tuple
    domain: object = sp.true

    def __post_init__(self):
        object.__setattr__(self, "origin", vector(self.origin))
        object.__setattr__(self, "direction", vector(self.direction))
        object.__setattr__(self, "domain", exact_expression(self.domain))
        if self.direction == sp.zeros(3, 1):
            raise ValueError("A ray needs a nonzero propagation direction")

    def reflect(self, mirror, blockers=()):
        """Reflect all forward, transverse hits on this finite two-sided mirror."""
        n, d, start = mirror.normal, self.direction, self.origin
        den = sp.factor(n.dot(d))
        height = n.dot(mirror.origin - start)
        if den == 0:
            return RayFamily(start, d, sp.false)
        # Homogeneous side tests keep the domain defined even on parallel rays.
        a, b = mirror.coordinates(start)
        side_limits = mirror.sides(a, b)
        du, dv = mirror.axis_x.dot(d), mirror.axis_y.dot(d)
        tests = [
            (bound * den + height * slope) * den >= 0
            for bound, slope in zip(side_limits, (du, -du, dv, -dv))
        ]
        valid = sp.And(self.domain, height * den > 0, *tests)
        hit = (start + height * d / den).applyfunc(sp.cancel)
        if blockers:
            valid = sp.And(valid, clear_segment(start, hit, blockers))
        return RayFamily(hit, reflect_direction(d, n), valid)


def _strict_feasible(rows):
    """Fourier–Motzkin elimination for an open cell of the endpoint product."""
    while rows:
        constraints = set()
        for row in rows:
            pivot = next((a for a in row[:-1] if a != 0), None)
            if pivot is None:
                if row[-1] <= 0:
                    return False
            else:
                constraints.add(tuple(a / abs(pivot) for a in row))
        if not constraints:
            break
        k = min(
            range(len(next(iter(constraints))) - 1),
            key=lambda j: (
                sum(1 for r in constraints if r[j] > 0) * sum(1 for r in constraints if r[j] < 0)
            ),
        )
        pos = [r for r in constraints if r[k] > 0]
        neg = [r for r in constraints if r[k] < 0]
        rows = [r[:k] + r[k + 1 :] for r in constraints if r[k] == 0]
        for a, b in product(pos, neg):
            rows.append(tuple(a[i] / a[k] - b[i] / b[k] for i in range(len(a)) if i != k))
    return True


def _linear_row(expr):
    coords = (x, y, u, v)
    return tuple(expr.diff(z) for z in coords) + (expr.xreplace(dict.fromkeys(coords, 0)),)


@dataclass(frozen=True)
class Visibility:
    """The predicate on the face domains, including edges, and its area classification."""

    predicate: object
    area: str


def clear_segment(start, end, blockers):
    """Exact open-segment visibility, including coplanar chords and edge hits."""
    start, end = vector(start), vector(end)
    delta = end - start
    if delta == sp.zeros(3, 1):
        return sp.true
    occlusions = []
    for screen in blockers:
        h = screen.normal.dot(start - screen.origin).expand()
        k = screen.normal.dot(end - screen.origin).expand()
        if (h * k).is_positive or (h == k and h.is_nonzero):
            continue
        a = screen.sides(*screen.coordinates(start))
        b = screen.sides(*screen.coordinates(end))
        crosses = sp.And(h * k < 0, *((h * q - k * p) * (h - k) >= 0 for p, q in zip(a, b)))
        coplanar = sp.And(sp.Eq(h, 0), sp.Eq(k, 0))
        if coplanar != sp.false:
            # Entering and leaving slab times are compared without division.
            admits = [sp.Or(p > 0, q > 0, sp.And(sp.Eq(p, 0), sp.Eq(q, 0))) for p, q in zip(a, b)]
            order = [
                sp.Or(a[i] >= 0, b[j] >= 0, b[i] * a[j] >= a[i] * b[j])
                for i in range(4)
                for j in range(4)
                if i != j
            ]
            crosses = sp.Or(crosses, sp.And(coplanar, sp.Ne(delta.dot(delta), 0), *admits, *order))
        occlusions.append(crosses)
    return sp.Not(sp.Or(*occlusions))


def plane_visibility(first, second, blockers=()):
    """Whole chord predicate; parallel layers also have an exact area classification."""
    blockers = tuple(blockers)
    if not blockers:
        return Visibility(sp.true, "clear")
    n = first.normal
    gap = n.dot(second.origin - first.origin)
    if (
        n.cross(second.normal) != sp.zeros(3, 1)
        or gap == 0
        or any(n.cross(screen.normal) != sp.zeros(3, 1) for screen in blockers)
    ):
        pred = clear_segment(first.chart.position, second.chart.at(u, v), blockers)
        area = "clear" if pred == sp.true else ("blocked" if pred == sp.false else "unclassified")
        return Visibility(pred, area)
    domain = tuple(map(_linear_row, (*first.sides(x, y), *second.sides(u, v))))
    shadows, conditions = [], []
    for screen in blockers:
        t = n.dot(screen.origin - first.origin) / gap
        if not 0 < t < 1:
            continue
        hit = (1 - t) * first.chart.position + t * second.chart.at(u, v)
        sides = screen.sides(*screen.coordinates(hit))
        conditions.append(sp.And(*(a >= 0 for a in sides)))
        rows = tuple(map(_linear_row, sides))
        if _strict_feasible(domain + rows):
            shadows.append(rows)

    def has_open_chord(i, cell):
        if i == len(shadows):
            return True
        for row in shadows[i]:
            outside = cell + (tuple(-a for a in row),)
            if _strict_feasible(outside) and has_open_chord(i + 1, outside):
                return True
        return False

    area = "clear" if not shadows else ("partial" if has_open_chord(0, domain) else "blocked")
    return Visibility(sp.Not(sp.Or(*conditions)), area)
