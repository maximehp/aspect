"""Research check for composing two diffuse transfers at fixed ray displacement.

Run from the repository root with Python, NumPy, SciPy and mpmath. The endpoint evaluator
integrates both common translation coordinates. Only the independent oracle uses
spatial quadrature. The two displacement coordinates of a diffuse emitter remain.
"""

import itertools
import json
import subprocess
from collections import Counter

import mpmath as mp
import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.integrate import quad_vec
from scipy.spatial import ConvexHull
from scipy.special import spence

TAU = 2 * np.pi
RGB = np.array([[0.64, 0.24, -0.14], [0.47, -0.16, 0.14], [0.35, 0.07, 0.18]])
ONE = Poly([1.0])


def scene_at(tick):
    script = """import {motionPose} from './src/motion-benchmark.js';
    console.log(JSON.stringify(motionPose(Number(process.argv[1])/60,0,1).scene));"""
    return json.loads(
        subprocess.check_output(["node", "--input-type=module", "-e", script, str(tick)], text=True)
    )


def aperture(source, ceiling, displacement):
    floor_mid = np.array(source["center"])[[0, 2]]
    ceiling_mid = np.array(ceiling["center"])[[0, 2]]
    floor_half = np.array([np.linalg.norm(source[k]) for k in ("axisU", "axisV")])
    ceiling_half = np.array([np.linalg.norm(ceiling[k]) for k in ("axisU", "axisV")])
    return (
        np.maximum(floor_mid + displacement - floor_half, ceiling_mid - ceiling_half),
        np.minimum(floor_mid + displacement + floor_half, ceiling_mid + ceiling_half),
    )


def projected_boundary(box, slope, height, low, high):
    """Boundary of the projected rounded box intersected with the finite aperture."""
    if np.any(high <= low):
        return []
    project = np.array([[1, -slope[0], 0], [0, -slope[1], 1]])
    center = project @ box["center"] + height * slope
    radius = box["radius"]
    axes = np.asarray(box["axes"])
    half = np.array(box["halfSize"]) - radius
    vertices = np.array(
        [
            center + project @ ((np.array(s) * half) @ axes)
            for s in itertools.product((-1, 1), repeat=3)
        ]
    )
    polygon = vertices[ConvexHull(vertices).vertices]
    offsets = np.roll(polygon, -1, axis=0) - polygon
    normals = np.column_stack((offsets[:, 1], -offsets[:, 0]))
    stretch = radius * (np.eye(2) + np.outer(slope, slope) / (1 + np.sqrt(1 + slope @ slope)))
    circle = normals @ stretch
    circle /= np.linalg.norm(circle, axis=1)[:, None]
    shifts = circle @ stretch
    angles = np.arctan2(circle[:, 1], circle[:, 0])

    ends = [(0, low[0]), (0, high[0]), (1, low[1]), (1, high[1])]
    crossings = [[] for _ in ends]
    boundary = []

    def clip(point, cuts, make_piece, end):
        # The cuts are all and only the analytic boundary intersections. A
        # representative point chooses the exact sign between successive roots.
        knots = {0.0, end}
        for i, roots in enumerate(cuts):
            for t in roots:
                if -1e-13 <= t <= end + 1e-13:
                    t = np.clip(t, 0, end)
                    crossings[i].append(point(t)[1 - ends[i][0]])
                    knots.add(t)
        knots = sorted(knots)
        for a, b in itertools.pairwise(knots):
            if b - a < 1e-14:
                continue
            p = point((a + b) / 2)
            if np.all(low <= p) and np.all(p <= high):
                boundary.append(make_piece(a, b))

    def line(p, q):
        return ("line", p, q)

    for i, p in enumerate(polygon):
        start = p + shifts[i]
        vec = offsets[i]
        cuts = [[(e - start[k]) / vec[k]] if abs(vec[k]) > 1e-15 else [] for k, e in ends]
        clip(
            lambda t, start=start, vec=vec: start + vec * t,
            cuts,
            lambda a, b, start=start, vec=vec: line(start + vec * a, start + vec * b),
            1.0,
        )
        begin = angles[i - 1]
        width = (angles[i] - begin) % TAU

        def point(t, p=p, begin=begin):
            return p + stretch @ np.array([np.cos(begin + t), np.sin(begin + t)])

        cuts = []
        for k, e in ends:
            row = stretch[k]
            value = (e - p[k]) / np.linalg.norm(row)
            roots = []
            if abs(value) <= 1:
                phase = np.arctan2(row[1], row[0]) - begin
                roots = [(phase + sign * np.arccos(value)) % TAU for sign in (-1, 1)]
            cuts.append(roots)
        clip(
            point,
            cuts,
            lambda a, b, p=p, begin=begin: ("arc", p, stretch, begin + a, begin + b),
            width,
        )

    for j, ((axis, value), hits) in enumerate(zip(ends, crossings)):
        if len(hits) < 2:
            continue
        other = 1 - axis
        a, b = max(low[other], min(hits)), min(high[other], max(hits))
        if b <= a:
            continue
        p, q = np.zeros(2), np.zeros(2)
        p[axis] = q[axis] = value
        p[other], q[other] = (b, a) if j in (0, 3) else (a, b)
        boundary.append(line(p, q))
    return boundary


def parameterize(piece, origin):
    """Real rational parameter, symmetric about the middle of an elliptic arc."""
    if piece[0] == "line":
        p, q = piece[1:]
        return (*(Poly([a, b]) for a, b in zip(p - origin, q - p)), ONE, 0.0, 1.0)
    _, c, stretch, start, end = piece
    middle = (start + end) / 2
    e = np.array([np.cos(middle), np.sin(middle)])
    radius, tangent = stretch @ e, stretch @ [-e[1], e[0]]
    x, z = (Poly([a + b, 2 * t, a - b]) for a, b, t in zip(c - origin, radius, tangent))
    bound = np.tan((end - start) / 4)
    return x, z, Poly([1.0, 0.0, 1.0]), -bound, bound


def log_ratio(a, p, q):
    return np.log1p((q - p) / (p - a))


def log_over_pole(a, b, p, q):
    """Integral of log((t-b)/(p-b))/(t-a), with continuation along the real interval."""
    if abs(a - b) < 5e-14 * max(1, abs(a), abs(b)):
        return log_ratio(a, p, q) ** 2 / 2

    def u(t):
        return (t - a) / (b - a)

    slope = (1 / (b - a)).imag
    cut = None
    if slope:
        root = p - u(p).imag / slope
        if p < root < q and u(root).real >= 1:
            cut = root
    knots = [p, cut, q] if cut is not None else [p, q]
    result = 0j
    for left, right in itertools.pairwise(knots):
        side = np.sign(u((left + right) / 2).imag)

        def endpoint(t, side=side):
            v = u(t)
            if v.real > 1 and abs(v.imag) <= 1e-13 * max(1.0, abs(v.real)):
                x = v.real
                log = np.log(x - 1) - 1j * side * np.pi
                li2 = np.pi**2 / 6 - np.log(x) * log - spence(x)
                return log, li2
            return np.log(1 - v), spence(1 - v)

        log, first = endpoint(left)
        _, last = endpoint(right)
        result += (log_ratio(b, p, left) - log) * log_ratio(a, left, right) + first - last
    return result


def boundary_weights(piece, origin, depth, axial_gradient=True):
    """Moments of 1, x-X and z-Z with the wall kernel, including its 1/pi."""
    x, z, den, p, q = parameterize(piece, origin)
    squared = x * x + z * z + depth**2 * den * den
    # A straight line uses a linear chart. On a circular arc squared may have
    # a common exact denominator factor, handled below by division with remainder.
    dx = x.deriv() * den - x * den.deriv()
    jacobian = x * z.deriv() - z * x.deriv()
    moments = np.zeros(3)
    geometric_roots = None
    chart_roots = [1j, -1j] if den.degree() == 2 else []
    if np.any(dx.coef):
        # Build the denominator before rounding its coefficients. The chart poles
        # and the geometric poles of a nearly circular arc can be very close.
        with mp.workdps(55):
            X, Z, D = (Poly([mp.mpf(float(a)) for a in v.coef]) for v in (x, z, den))
            Q = X * X + Z * Z + mp.mpf(float(depth)) ** 2 * D * D
            roots = mp.polyroots(list(reversed(Q.coef)), extraprec=140, maxsteps=200)
            geometric_roots = [complex(root) for root in roots]
            if D.degree() == 2:
                roots += [mp.j, -mp.j]
            derivative = X.deriv() * D - X * D.deriv()
            weights = (D, X, Z) if axial_gradient else (D, X)
            moments[: len(weights)] = rational_integrals(
                [w * derivative for w in weights], D * Q, roots, p, q
            )
    if axial_gradient and np.any(jacobian.coef):
        # d arg(x+i z) = Im sum dt/(t-a). Integrate each logarithm at endpoints.
        roots = (x + 1j * z).roots()
        if geometric_roots is None:
            geometric_roots = squared.roots()
        source_roots = [(b, 1) for b in geometric_roots] + [(b, -2) for b in chart_roots]
        log_start = np.log(squared(p) / (depth * den(p)) ** 2)
        area = 0j
        for a in roots:
            if abs(a.imag) < 1e-13 and p <= a.real <= q:
                raise ArithmeticError("boundary goes through radial primitive origin")
            area += log_start * log_ratio(a, p, q)
            area += sum(m * log_over_pole(a, b, p, q) for b, m in source_roots)
        moments[2] += area.imag / 2
    return moments * depth / (2 * np.pi)


def rational_integrals(numerators, denominator, roots, p, q):
    """The endpoint logarithm and pole derivative are shared by all spatial weights."""
    quotients, remainders = zip(*(divmod(n, denominator) for n in numerators))
    result = [v.integ()(q) - v.integ()(p) for v in quotients]
    poles = list(roots)
    while poles:
        a = poles.pop()
        coincident = [v for v in poles if abs(v - a) < mp.mpf("1e-30") * max(1, abs(a))]
        if len(coincident) > 1:
            raise ArithmeticError("higher-order coincident poles require another primitive")
        log = mp.log1p((q - p) / (p - a))
        if coincident:
            poles.remove(coincident[0])
            g = denominator.deriv(2)(a) / 2
            simple = log / g
            double = (1 / (p - a) - 1 / (q - a) - simple * denominator.deriv(3)(a) / 6) / g
            for i, remainder in enumerate(remainders):
                result[i] += remainder(a) * double + remainder.deriv()(a) * simple
        else:
            weight = log / denominator.deriv()(a)
            for i, remainder in enumerate(remainders):
                result[i] += remainder(a) * weight
    if any(abs(v.imag) > mp.mpf("1e-18") * (1 + abs(v.real)) for v in result):
        raise ArithmeticError("lost conjugate symmetry in boundary evaluation")
    return np.array([float(v.real) for v in result])


def color_coefficients(source, displacement, origin):
    half = np.array([np.linalg.norm(source[k]) for k in ("axisU", "axisV")])
    gradient = RGB[:, 1:] / half
    intercept = RGB[:, 0] + gradient @ (origin - displacement - np.array(source["center"])[[0, 2]])
    return np.column_stack((intercept, gradient))


class ProjectedShadow:
    """A finite visibility boundary for an incident ray displacement.

    The final receiver position and the three source color coefficients stay
    free. Neither a display coordinate nor a color enters boundary construction.
    """

    def __init__(self, source, ceiling, solid, displacement):
        self.height = ceiling["center"][1]
        gap = self.height - source["center"][1]
        self.density = gap**2 / (np.pi * (gap**2 + displacement @ displacement) ** 2)
        self.boundary = projected_boundary(
            solid,
            displacement / gap,
            self.height,
            *aperture(source, ceiling, displacement),
        )

    def weights(self, wall, axial_gradient=True):
        origin = np.asarray(wall)[[0, 2]]
        depth = self.height - wall[1]
        if depth <= 0:
            raise ValueError("use the one-sided trace at a joint")
        return self.density * sum(
            (boundary_weights(piece, origin, depth, axial_gradient) for piece in self.boundary),
            np.zeros(3),
        )


def directional_term(source, ceiling, box, wall, displacement):
    shadow = ProjectedShadow(source, ceiling, box, displacement)
    coefficients = color_coefficients(source, displacement, np.asarray(wall)[[0, 2]])
    weights = shadow.weights(wall, np.any(coefficients[:, 2]))
    return np.asarray(ceiling["color"]) * (coefficients @ weights), Counter(
        p[0] for p in shadow.boundary
    )


def projected_z_section(box, slope, height):
    """Independent dual construction. At a ceiling x, minimize the 3D
    solid's supporting plane over its transverse slope to get each z limit.
    """
    center = np.asarray(box["center"])[[0, 2]] + (height - box["center"][1]) * slope
    axes = np.asarray(box["axes"])
    radius = box["radius"]
    vectors = (axes[:, [0, 2]] - np.outer(axes[:, 1], slope)) * (
        np.asarray(box["halfSize"]) - radius
    )[:, None]
    gx, gz = vectors.T
    aa, bb, cc = 1 + slope[0] ** 2, slope[0] * slope[1], 1 + slope[1] ** 2

    def limit(x, side):
        knots = sorted({-side * z / u for u, z in zip(gx, gz) if u != 0})
        points = list(knots)
        bounds = [-np.inf, *knots, np.inf]
        for lo, hi in itertools.pairwise(bounds):
            mid = (
                (lo + hi) / 2
                if np.isfinite(lo + hi)
                else (
                    hi - max(1.0, abs(hi))
                    if np.isfinite(hi)
                    else lo + max(1.0, abs(lo))
                    if np.isfinite(lo)
                    else 0.0
                )
            )
            slope0 = center[0] - x + np.sign(mid * gx + side * gz) @ gx
            gap = radius**2 * aa - slope0**2
            if gap > 0:
                root = -side * bb / aa - slope0 * np.sqrt((cc - bb * bb / aa) / (aa * gap))
                if lo <= root <= hi:
                    points.append(root)

        def plane(t):
            return (
                (center[0] - x) * t
                + side * center[1]
                + sum(abs(t * gx + side * gz))
                + radius * np.sqrt(aa * t * t + 2 * side * bb * t + cc)
            )

        return min(map(plane, points))

    return lambda x: (-limit(x, -1), limit(x, 1))


def independent_term(source, ceiling, box, wall, displacement):
    low, high = aperture(source, ceiling, displacement)
    height = ceiling["center"][1]
    gap = height - source["center"][1]
    depth = height - wall[1]
    origin = np.asarray(wall)[[0, 2]]
    coefficients = color_coefficients(source, displacement, origin)
    dx, dz = displacement
    projected_x = np.array([1.0, -dx / gap, 0])
    rad = box["radius"]
    mid = projected_x @ box["center"] + height * dx / gap
    half = abs(np.array(box["axes"]) @ projected_x) @ (np.array(box["halfSize"]) - rad)
    half += rad * np.linalg.norm(projected_x)
    left, right = max(low[0], mid - half), min(high[0], mid + half)
    if right <= left:
        return np.zeros(3)
    z_section = projected_z_section(box, displacement / gap, height)

    def section(x):
        z0, z1 = z_section(x)
        z0, z1 = max(z0, low[1]) - wall[2], min(z1, high[1]) - wall[2]
        if z1 <= z0:
            return np.zeros(3)
        a = np.hypot(x - wall[0], depth)

        def primitive(z):
            q = a * a + z * z
            return np.array([-1 / q, -(x - wall[0]) / q, np.arctan(z / a) / a - z / q])

        return coefficients @ (primitive(z1) - primitive(z0)) * depth / (2 * np.pi)

    value, _ = quad_vec(section, left, right, epsabs=2e-13, epsrel=2e-10)
    density = gap**2 / (np.pi * (gap**2 + dx * dx + dz * dz) ** 2)
    return density * np.asarray(ceiling["color"]) * value


def current_frame(source, ceiling, wall_face, box, wall):
    """Express the current geometry in the common planar frame of this identity."""
    x = np.asarray(source["axisU"], float)
    x = x / np.linalg.norm(x)
    z = np.asarray(source["axisV"], float)
    z = z / np.linalg.norm(z)
    y = np.cross(z, x)
    if y @ (np.asarray(ceiling["center"]) - source["center"]) < 0:
        y = -y
    if z @ (np.asarray(source["center"]) - wall_face["center"]) < 0:
        raise ValueError("fixture expects source V to point away from the wall")
    frame = np.array([x, y, z])
    center = np.asarray(source["center"], float)

    def chart(s):
        return dict(
            s,
            center=frame @ (np.array(s["center"]) - center),
            axisU=frame @ s["axisU"],
            axisV=frame @ s["axisV"],
        )

    f, c, w = [chart(s) for s in (source, ceiling, wall_face)]
    for shape, axis in ((f, 1), (c, 1), (w, 2)):
        if max(abs(shape[k][axis]) / np.linalg.norm(shape[k]) for k in ("axisU", "axisV")) > 1e-12:
            raise ValueError("the current normals do not meet this identity's assumptions")
    for shape in (f, c):
        if max(abs(shape["axisU"][2]), abs(shape["axisV"][0])) > 1e-12:
            raise ValueError("this aperture intersection needs aligned planar rectangles")
    solid = dict(
        box,
        center=frame @ (np.array(box["center"]) - center),
        axes=np.asarray(box["axes"]) @ frame.T,
    )
    return f, c, solid, frame @ (np.array(wall) - center)


def trial(source, ceiling, wall_face, box, wall, delta):
    f, c, solid, w = current_frame(source, ceiling, wall_face, box, wall)
    # Projection of the entire solid is licensed only between the planes.
    span = (
        abs(solid["axes"][:, 1]) @ (np.asarray(solid["halfSize"]) - solid["radius"])
        + solid["radius"]
    )
    y = solid["center"][1]
    if y - span >= c["center"][1] or y + span <= f["center"][1]:
        return np.zeros(3), Counter(), 0.0
    if y - span <= f["center"][1] or y + span >= c["center"][1]:
        raise ValueError("solid crosses a transfer plane; depth clipping is required")
    args = (f, c, solid, w, np.asarray(delta))
    value, pieces = directional_term(*args)
    reference = independent_term(*args)
    if not np.allclose(value, reference, rtol=5e-7, atol=2e-12):
        raise AssertionError((delta, value, reference))
    return value, pieces, float(max(abs(value - reference)))


def wedge_gain(angle, exponent):
    # The coefficient is computed once for the current wedge and authored mode.
    c = mp.cos(angle)
    if exponent == 0:
        return (1 + c) / 2
    return (
        mp.sin(angle) ** 2
        / 2
        * mp.beta(exponent + 2, 1 - exponent)
        * mp.hyp2f1(exponent + 2, 1 - exponent, 2, (1 + c) / 2)
    )


def wedge_results():
    results = []
    for theta in (0.63, np.pi / 2, 2.2):
        for frequency in (0.0, 0.85, 2.1):
            exponent = 1j * frequency
            m = complex(wedge_gain(theta, exponent))

            # Independent real-space integral in log distance. The tails decay
            # as exp(2v) and exp(-v); the omitted tails are below 1e-20 here.
            def kernel(v, theta=theta, exponent=exponent):
                u = np.exp(v)
                return (
                    np.sin(theta) ** 2
                    / 2
                    * np.exp((2 + exponent) * v)
                    / (1 - 2 * np.cos(theta) * u + u * u) ** 1.5
                )

            measured = quad_vec(kernel, -55, 55, epsabs=1e-13)[0]
            rho1, rho2 = np.array([0.66, 0.60, 0.47]), np.array([0.82, 0.77, 0.66])
            e1, e2 = (
                (np.array([0.64, 0.47, 0.35]), np.array([0.12, 0.18, 0.14]))
                if frequency == 0
                else (np.array([0.24, -0.16, 0.07]), np.array([-0.02, 0.08, 0.04]))
            )
            a = (e1 + rho1 * m * e2) / (1 - rho1 * rho2 * m * m)
            b = e2 + rho2 * m * a
            defect = max(
                max(abs(a - e1 - rho1 * measured * b)),
                max(abs(b - e2 - rho2 * measured * a)),
            )
            assert abs(measured - m) < 1e-12 and defect < 1e-12
            results.append(
                {
                    "angle": theta,
                    "frequency": frequency,
                    "multiplier": [m.real, m.imag],
                    "absolute_error": abs(measured - m),
                    "settled_defect": defect,
                }
            )
    return results


def affine_contour(boundary, matrix, offset):
    """Push the actual visibility boundary through a prescribed planar reflection."""
    result = []
    reverse = np.linalg.det(matrix) < 0
    for piece in boundary:
        if piece[0] == "line":
            p, q = (matrix @ v + offset for v in piece[1:])
            result.append(("line", q, p) if reverse else ("line", p, q))
        else:
            _, center, ellipse, a, b = piece
            ellipse = matrix @ ellipse
            if reverse:
                ellipse[:, 1] *= -1
                a, b = -b, -a
            result.append(("arc", matrix @ center + offset, ellipse, a, b))
    return result


def third_reflection(source, ceiling, wall, box):
    """Floor -> ceiling -> wall -> ceiling, for two prescribed incident directions.

    The last observation can move. The intermediate footprint fits on the wall
    for these directions, verified from the finite ceiling aperture below.
    """
    displacement = np.array([0.07, -0.3])
    shadow = ProjectedShadow(source, ceiling, box, displacement)
    height = ceiling["center"][1]
    z_wall = wall["center"][2]
    low, high = aperture(source, ceiling, displacement)
    section = projected_z_section(box, displacement / height, height)
    results = []
    for slope in (0.25, 0.4):
        # Coordinates on the north wall are x and distance below its top edge.
        A = np.diag([1.0, slope])
        b = np.array([0.0, -slope * z_wall])
        bounds = np.array([A @ v + b for v in itertools.product(*zip(low, high))])
        wall_half_x = np.linalg.norm(wall["axisU"])
        if (
            bounds[:, 0].min() < wall["center"][0] - wall_half_x
            or bounds[:, 0].max() > wall["center"][0] + wall_half_x
            or bounds[:, 1].min() < 0
            or bounds[:, 1].max() > 2 * np.linalg.norm(wall["axisV"])
        ):
            raise ValueError("projected footprint needs clipping on the next surface")
        contour = affine_contour(shadow.boundary, A, b)
        normal_weight = 1 / (np.pi * np.hypot(1.0, slope))
        factors = shadow.density * normal_weight * np.array(ceiling["color"]) * wall["color"]
        for receiver_x, depth in ((-3.35, 0.15), (-2.7, 1.25)):
            foot = np.array([receiver_x, 0.0])
            previous_foot = np.linalg.solve(A, foot - b)
            coefficients = color_coefficients(source, displacement, previous_foot)
            coefficients[:, 1:] = np.linalg.solve(A.T, coefficients[:, 1:].T).T
            moments = sum((boundary_weights(pc, foot, depth) for pc in contour), np.zeros(3))
            value = factors * (coefficients @ moments)

            # Independent reference integrates x across the original solid's
            # support. It uses the dual supporting planes, never the pushed contour.
            def inner(
                x, slope=slope, receiver_x=receiver_x, depth=depth, coefficients=coefficients
            ):
                z0, z1 = section(x)
                a0 = max(z0, low[1])
                a1 = min(z1, high[1])
                if a1 <= a0:
                    return np.zeros(3)
                u0, u1 = slope * (a0 - z_wall), slope * (a1 - z_wall)
                a = np.hypot(x - receiver_x, depth)

                def primitive(u):
                    q = a * a + u * u
                    return np.array([-1 / q, -(x - receiver_x) / q, np.arctan(u / a) / a - u / q])

                return depth / (2 * np.pi) * coefficients @ (primitive(u1) - primitive(u0))

            gx = np.array([1.0, -displacement[0] / height, 0.0])
            center = gx @ box["center"] + displacement[0]
            radius = box["radius"]
            half = abs(np.asarray(box["axes"]) @ gx) @ (
                np.asarray(box["halfSize"]) - radius
            ) + radius * np.linalg.norm(gx)
            check = (
                factors
                * quad_vec(
                    inner,
                    max(low[0], center - half),
                    min(high[0], center + half),
                    epsabs=2e-12,
                    epsrel=1e-10,
                )[0]
            )
            error = max(abs(value - check))
            assert np.allclose(value, check, rtol=5e-8, atol=5e-13)
            results.append(
                {
                    "slope": slope,
                    "receiver_x": receiver_x,
                    "depth": depth,
                    "boundary": Counter(pc[0] for pc in contour),
                    "value": value.tolist(),
                    "absolute_error": error,
                }
            )
    return results


def expression_work(source, ceiling, box):
    """Count special function calls in one representative composed expression."""
    from contextlib import ExitStack
    from sys import modules
    from unittest.mock import patch

    counts = Counter()

    def counted(name, func):
        def call(*args, **kwargs):
            counts[name] += 1
            return func(*args, **kwargs)

        return call

    snapshots = {}
    with ExitStack() as context:
        for module, attr, name in (
            (Poly, "roots", "double_root_solves"),
            (mp, "polyroots", "high_precision_root_solves"),
            (mp, "log1p", "high_precision_endpoint_logs"),
            (modules[__name__], "spence", "dilogarithms"),
            (modules[__name__], "projected_boundary", "outlines"),
        ):
            context.enter_context(patch.object(module, attr, counted(name, getattr(module, attr))))
        delta = np.array([0.07, -0.3])
        shadow = ProjectedShadow(source, ceiling, box, delta)
        wall = [-3.35, 3.55, -4.4]
        m = shadow.weights(wall)
        snapshots["first_wall"] = dict(counts)
        counts.clear()
        col = color_coefficients(source, delta, np.asarray(wall)[[0, 2]])
        edited = col.copy()
        edited[0] *= 0.5
        assert np.isclose((edited @ m)[0], 0.5 * (col @ m)[0])
        snapshots["recolor_at_same_receiver"] = dict(counts)
        shadow.weights([-3.31, 3.52, -4.4])
        snapshots["moved_receiver"] = dict(counts)
        counts.clear()
        affine_x = shadow.weights(wall, axial_gradient=False)
        assert np.allclose(affine_x[:2], m[:2], atol=2e-15, rtol=1e-12)
        snapshots["no_longitudinal_gradient"] = dict(counts)
        counts.clear()
        shift = np.diag([1.0, 0.25])
        boundary = affine_contour(shadow.boundary, shift, np.array([0.0, 1.1]))
        for piece in boundary:
            boundary_weights(piece, np.array([wall[0], 0.0]), 0.15)
        snapshots["third_reflection"] = dict(counts)
    return snapshots


def main():
    from scipy.spatial.transform import Rotation

    results = []

    def record(label, args):
        value, pieces, error = trial(*args)
        results.append(
            {
                "case": label,
                "displacement": list(args[-1]),
                "wall": list(args[-2]),
                "boundary": pieces,
                "value": value.tolist(),
                "absolute_error": error,
            }
        )
        return value

    for tick in (2, 3):
        scene = scene_at(tick)
        surfaces = {s["id"]: s for s in scene["rectangles"]}
        f, c, w = (surfaces[k] for k in ("floor", "ceiling", "north-wall"))
        box = scene["roundedBoxes"][0]
        for dx, dz, x, y in (
            (0.07, -0.3, -3.35, 3.55),
            (0.15, 3.1, -2.9, 2.4),
            (-0.2, -2.7, -3.33, 3.4),
            (0.8, 1.0, -3.35, 3.55),
            (0.0, 0.0, -3.35, 3.55),
        ):
            record(f"replay-{tick}", (f, c, w, box, [x, y, w["center"][2]], [dx, dz]))

    pose = np.array([-3.35, 3.55, w["center"][2]])
    delta = [0.07, -0.3]
    for a in (-0.37, 0.14, 0.73):
        # Independent radius, attitude, position and rigid motion of the room.
        rotation = Rotation.from_rotvec([0.19 * a, 0.73 * a, -0.24 * a]).as_matrix()
        tuned = dict(
            box,
            axes=np.asarray(box["axes"]) @ rotation.T,
            center=np.asarray(box["center"]) + [0.04 * a, 0.2 * a, -0.34 * a],
            radius=0.021 + 0.007 * np.sin(3.7 * a),
        )
        before = record(f"parameters-{a}", (f, c, w, tuned, pose, delta))
        rigid = Rotation.from_rotvec([0.43, -0.67, -0.21]).as_matrix()
        offset = np.array([0.7, -1.3, 0.27])

        def move(shape, rigid=rigid, offset=offset):
            result = dict(shape, center=rigid @ shape["center"] + offset)
            if "axes" in shape:
                result["axes"] = np.asarray(shape["axes"]) @ rigid.T
            else:
                for k in ("axisU", "axisV"):
                    result[k] = rigid @ shape[k]
            return result

        after = record(
            f"rigid-{a}",
            tuple(map(move, (f, c, w, tuned))) + (rigid @ pose + offset, delta),
        )
        assert np.allclose(before, after, rtol=2e-8, atol=1e-13)

    # Translate the solid through an aperture tangency at fixed direction.
    step = np.array(delta)
    slope = step / (c["center"][1] - f["center"][1])
    gx = np.array([1.0, -slope[0], 0.0])
    xmax = (
        gx @ box["center"]
        + c["center"][1] * slope[0]
        + abs(np.asarray(box["axes"]) @ gx) @ (np.asarray(box["halfSize"]) - box["radius"])
        + box["radius"] * np.linalg.norm(gx)
    )
    start = aperture(f, c, step)[0][0] - xmax
    through = []
    for shift in (-0.004, 0.0, 0.004):
        moved = dict(box, center=np.asarray(box["center"]) + [start + shift, 0, 0])
        through.append(record(f"visibility-event-{shift}", (f, c, w, moved, pose, delta)))
    assert max(abs(through[0])) == 0 and max(abs(through[1])) < 1e-13 and min(through[2]) > 0

    # The contact limit of this directional shadow is measured before applying
    # the next wall albedo. The chosen edge coordinate is inside the footprint.
    disp = np.array([0.0, -4.0])
    mask = ProjectedShadow(f, c, box, disp)
    edge = np.array([pose[0], c["center"][1], w["center"][2]])
    inside = projected_z_section(box, disp / c["center"][1], c["center"][1])(edge[0])
    assert inside[0] < edge[2] < inside[1]
    col = color_coefficients(f, disp, edge[[0, 2]])
    limit = 0.5 * mask.density * col[:, 0] * c["color"]
    depths = []
    for depth in (0.15, 0.01, 0.0001, 0.000001):
        face = edge - [0, depth, 0]
        inc = (col @ mask.weights(face)) * c["color"]
        depths.append({"depth": depth, "value": inc.tolist()})
    assert max(abs(inc - limit)) < 1e-7
    # The mutual exchange of the two local traces can be eliminated for
    # arbitrary external forcing along their edge by two scalar equations.
    g = 0.5
    outgoing = (2 * limit) / (1 - g * g * np.array(c["color"]) * w["color"])
    returned = g * np.array(w["color"]) * outgoing
    assert np.allclose(
        outgoing, 2 * limit + g * np.array(c["color"]) * returned, atol=1e-15, rtol=0
    )

    below = dict(box, center=[box["center"][0], -0.5, box["center"][2]])
    record("outside-depth", (f, c, w, below, pose, delta))
    crossing = dict(box, center=[box["center"][0], 0.01, box["center"][2]])
    try:
        trial(f, c, w, crossing, pose, delta)
    except ValueError as err:
        if "depth clipping" not in str(err):
            raise
    else:
        raise AssertionError("a crossing solid must not use its full projection")
    print(
        json.dumps(
            {
                "directional": results,
                "wedge": wedge_results(),
                "third_reflection": third_reflection(f, c, w, box),
                "expression_work": expression_work(f, c, box),
                "directional_edge": {"limit": limit.tolist(), "checks": depths},
                "unresolved": ["solid crossing transfer plane"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
