"""Finite-plane feedback in the reduced room equilibrium with both endpoints free."""

import runpy
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt
from pathlib import Path

from flint import arb, ctx

base = runpy.run_path(Path(__file__).with_name("lamp-endpoint.py"))
dot, sub, ball = base["dot"], base["sub"], base["ball"]


@lru_cache(maxsize=2048)
def rule(n, precision):
    return [arb.legendre_p_root(n, k, weight=True) for k in range(n)]


class FiniteSheetFeedback:
    """A state-free two-point kernel acting on all remaining oriented owners."""

    def __init__(self, trace):
        if any(
            r["status"] not in ("zero", "fixed physical aperture")
            for r in trace["rows"]
        ):
            raise ValueError("Unresolved mutual aperture on the eliminated face")
        normal = trace["normal"]
        self.axis = next(i for i, x in enumerate(normal) if x)
        if sum(x * x for x in normal) != 1:
            raise ValueError("Expected an axial plane chart")
        self.sign = normal[self.axis]
        self.dims = [k for k in range(3) if k != self.axis]

        def points(v):
            return [[Q(int(x), int(p[3])) for x in p[:3]] for p in v]

        vertices = points(trace["vertices"])
        self.level = vertices[0][self.axis]
        xy = [[p[k] for k in self.dims] for p in vertices]
        if sum(x[0] * y[1] - x[1] * y[0] for x, y in zip(xy, xy[1:] + xy[:1])) < 0:
            xy.reverse()
        self.edges = list(zip(xy, xy[1:] + xy[:1]))
        self.ports = {}
        self.owners = {r["source"] for r in trace["rows"]}
        for r in trace["rows"]:
            if r["status"] == "zero":
                continue
            poly = points(r["vertices"])
            # Clipping the actual axial sheet by the parallel receiving horizon
            # leaves a rectangle. Retain its exact endpoints as kernel support.
            limits = [
                (min(v[k] for v in poly), max(v[k] for v in poly)) for k in range(3)
            ]
            axis = next(k for k, (a, b) in enumerate(limits) if a == b)
            if set(map(tuple, poly)) != set(product(*(set(x) for x in limits))):
                raise ValueError("Expected a rectangular physical input")
            d = next(
                p[axis] - poly[0][axis] for p in vertices if p[axis] != poly[0][axis]
            )
            n = [(1 if d > 0 else -1) if k == axis else 0 for k in range(3)]
            self.ports[(r["source"], r["side"])] = (limits, n)

    def __call__(self, port_a, x, port_b, y, tolerance=Q(1, 10**12)):
        if tolerance <= 0:
            raise ValueError("Expected a positive scalar tolerance")
        if any(
            name not in self.owners or side not in (-1, 1)
            for name, side in (port_a, port_b)
        ):
            raise ValueError("Unknown oriented room owner")
        x, y = [list(map(Q, p)) for p in (x, y)]
        if any(len(p) != 3 for p in (x, y)):
            raise ValueError("Expected two world positions")
        ports = [self.ports.get(key) for key in (port_a, port_b)]
        if not all(ports):
            return arb(0), 0
        if any(
            any(v < a or v > b for v, (a, b) in zip(p, port[0]))
            for p, port in zip([x, y], ports)
        ):
            return arb(0), 0
        h, j = [self.sign * (p[self.axis] - self.level) for p in (x, y)]
        if not h or not j:
            return arb(0), 0
        if h < 0 or j < 0:
            raise ArithmeticError("Endpoint outside the physical hemisphere")
        u, v = [[p[k] for k in self.dims] for p in (x, y)]
        na, nb = [port[1] for port in ports]
        an, bn = [[n[k] for k in self.dims] for n in [na, nb]]
        al, ah = base["distance_range"](self.edges, u, h)
        bl, bh = base["distance_range"](self.edges, v, j)
        lo, hi = bl / ah, bh / al
        product = lo * hi
        shift = max(
            0,
            64
            + (product.denominator.bit_length() - product.numerator.bit_length()) // 2,
        )
        c = Q(
            isqrt((product.numerator << (2 * shift)) // product.denominator), 1 << shift
        )
        q = max(abs((z - c) / (z + c)) for z in (lo, hi))
        q2 = base["ratio_bound"](x, y, self.axis, self.level)
        if q * q > q2:
            c = j / h
        else:
            q2 = q * q
        with ctx.workprec(192):
            edges = []
            for a, b in self.edges:
                direction = sub(b, a)
                length = ball(dot(direction, direction)).sqrt()
                e = [ball(t) / length for t in direction]
                edges.append((list(map(ball, a)), list(map(ball, b)), e, [e[1], -e[0]]))
            U, V = [list(map(ball, p)) for p in [u, v]]
            h2, j2 = ball(h * h), ball(j * j)
            separation = ball(dot(sub(u, v), sub(u, v)))

            def J(z):
                A = ball(c) * (1 - z) / 2
                B = (1 + z) / 2
                K = A + B
                o = [(A * t + B * s) / K for t, s in zip(U, V)]
                height = (A * h2 + B * j2) / K + A * B * separation / K**2
                a = dot(an, sub(o, U)) + ball(
                    na[self.axis] * (self.level - x[self.axis])
                )
                b = dot(bn, sub(o, V)) + ball(
                    nb[self.axis] * (self.level - y[self.axis])
                )
                F1 = F2 = F3 = boundary = arb(0)
                for start, end, e, normal in edges:
                    r = sub(start, o)
                    d = dot(r, normal)
                    t, w = dot(r, e), dot(sub(end, o), e)
                    s = height + d * d
                    root = s.sqrt()
                    l, r = s + t * t, s + w * w
                    e1 = ((w / root).atan() - (t / root).atan()) / root
                    e2 = (w / r - t / l + e1) / (2 * s)
                    e3 = (w / r**2 - t / l**2 + 3 * e2) / (4 * s)
                    F1 += d * e1
                    F2 += d * e2
                    F3 += d * e3
                    gn, kn = dot(an, normal), dot(bn, normal)
                    boundary += ((a * kn + b * gn) + gn * kn * d) * e3 + kn * dot(
                        an, e
                    ) * (1 / l**2 - 1 / r**2) / 4
                I2 = F1 / (2 * height)
                I3 = (F2 + 2 * I2) / (4 * height)
                I4 = (F3 + 4 * I3) / (6 * height)
                return (a * b * I4 + (dot(an, bn) * I3 - boundary) / 6) / K**4

            scale = ball(h * j * c * c) / arb.pi() ** 2
            if not q2:
                return scale * J(arb(0)), 0
            center = J(arb(0))
            if not center > 0:
                raise ArithmeticError("Positive finite-sheet kernel unresolved")
            radius = ball(q2).sqrt() / (1 + (1 - ball(q2)).sqrt())
            power = (1 + radius**2) ** 4
            degree = 0
            while True:
                power *= radius * (degree + 8) / (degree + 1)
                ratio = radius * (degree + 9) / (degree + 2)
                if ratio < 1:
                    err = 2 * center * scale * power / (1 - ratio)
                    if err < ball(tolerance):
                        break
                degree += 1
            count = (degree + 4) // 2
            val = sum(w * (1 - z * z) * J(z) for z, w in rule(count, ctx.prec)) * 3 / 4
            out = scale * val + arb(0, err.abs_upper())
            if not out.is_finite() or out.rad() > 2 * ball(tolerance):
                raise ArithmeticError("Scalar finite-sheet return unresolved")
            return out, count


class EliminatedSheets:
    """Known supply and feedback added to the remaining physical room equations."""

    def __init__(self, geometry):
        traces = geometry["traces"]
        self.owners = {r["source"] for r in traces[0]["rows"]}
        self.colors = {t["receiver"]: list(map(Q, t["color"])) for t in traces}
        self.sheets = {}
        self.rows = {}
        self.edges = {}
        self.drives = {}
        self.intensity = list(map(Q, geometry["intensity"]))
        lamp = list(map(Q, geometry["lamp"]))
        polynomial = runpy.run_path(
            Path(__file__).with_name("rectangle-polynomial.py")
        )["RectanglePolynomial"]
        for t in traces:
            if sum(Q(x)**2 for x in t["normal"]) != 1:
                continue  # The rectangular endpoint recurrence needs an axial chart.
            if any(
                r["status"] not in ("zero", "fixed physical aperture")
                for r in t["rows"]
            ):
                continue
            owner = t["receiver"], t["side"]
            sheet = FiniteSheetFeedback(t)
            if t["lamp"] == "unclassified":
                raise ValueError("Supplied trace has unresolved lamp visibility")
            self.sheets[owner] = sheet
            vertices = [[Q(int(x), int(v[3])) for x in v[:3]] for v in t["vertices"]]
            emission = (
                polynomial(vertices, t["center"], t["emission"])
                if t["emission"]
                else None
            )
            for port, (limits, normal) in sheet.ports.items():
                self.rows.setdefault(port, []).append(owner)
                for source in sheet.ports:
                    self.edges.setdefault((port, source), []).append(owner)
                lit = (
                    base["compile_aperture"]([vertices], lamp, normal, sheet.axis)
                    if t["lamp"] == "clear"
                    else None
                )
                if lit or emission:
                    self.drives.setdefault(port, []).append((owner, lit, emission))
        if any(owner in self.rows for owner in self.sheets):
            raise ValueError(
                "The selected traces have mutual transfer and cannot be eliminated together"
            )

    def validate(self, port, p):
        if (
            port in self.sheets
            or port[0] not in self.owners
            or port[1] not in (-1, 1)
            or len(p) != 3
        ):
            raise ValueError("Expected a position on a remaining oriented room owner")

    def feedback(self, port, x, source, y, tolerance=Q(1, 10**12)):
        self.validate(port, x)
        self.validate(source, y)
        routes = self.edges.get((port, source), ())
        with ctx.workprec(192):
            rgb = [arb(0) for _ in range(3)]
            for owner in routes:
                unit, _ = self.sheets[owner](
                    port, x, source, y, tolerance / len(routes)
                )
                for k, rho in enumerate(self.colors[port[0]]):
                    rgb[k] += unit * ball(rho * self.colors[owner[0]][k])
            return rgb

    def supply(self, port, x, tolerance=Q(1, 10**12)):
        """T_RE B_E at x, including emission and light reflected from the fixed lamp."""
        self.validate(port, x)
        x = list(map(Q, x))
        with ctx.workprec(192):
            rgb = [arb(0) for _ in range(3)]
            for owner, lit, emission in self.drives.get(port, ()):
                sheet = self.sheets[owner]
                limits, n = sheet.ports[port]
                if (
                    any(v < a or v > b for v, (a, b) in zip(x, limits))
                    or x[sheet.axis] == sheet.level
                ):
                    continue
                gain = self.colors[port[0]]
                if lit:
                    peak = max(Q(1), max(self.intensity))
                    value, *_ = base["evaluate"](lit(x), tolerance / peak)
                    for k, rho in enumerate(self.colors[owner[0]]):
                        rgb[k] += value * ball(rho * gain[k] * self.intensity[k])
                if emission:
                    for k, value in enumerate(emission(x, n, tolerance)):
                        rgb[k] += value * ball(gain[k])
            return rgb


class StudioEquations:
    """Evaluate the actual reduced right-hand side and kernel at chosen endpoints.

    Only the optical predicates and squared physical factors come from Node.
    Neither part solves the remaining spatial equilibrium.
    """

    def __init__(self, geometry):
        self.graph = geometry
        self.reduction = EliminatedSheets(geometry)

    def evaluate(self, points, pairs, tolerance=Q(1, 10**12)):
        import json
        import subprocess

        def encoded(x):
            return (
                {k: str(Q(v)) for k, v in x.items()}
                if isinstance(x, dict)
                else str(Q(x))
            )

        def real(x):
            return (
                real(x["a"]) + ball(Q(x["root"])).sqrt() * real(x["b"])
                if isinstance(x, dict)
                else ball(Q(x))
            )

        sources = [(tuple(p["owner"]), p["p"]) for p in points]
        for port, x in sources:
            self.reduction.validate(port, x)
        # Fractions remain exact at the geometry-language boundary.
        request = dict(
            name=self.graph["name"],
            sceneHash=self.graph["sceneHash"],
            points=[
                dict(
                    owner=port,
                    p=list(map(encoded, x)),
                    radical=p.get("radical"),
                    normal=list(map(encoded, p.get("normal", []))),
                )
                for p, (port, x) in zip(points, sources)
            ],
            pairs=pairs,
        )
        response = json.loads(
            subprocess.check_output(
                ["node", str(Path(__file__).with_name("reduced-incidence.mjs"))],
                input=json.dumps(request),
                text=True,
            )
        )
        with ctx.workprec(192):
            rhs = []
            for (port, x), direct in zip(sources, response["supplied"], strict=True):
                extra = (
                    self.reduction.supply(port, x, tolerance)
                    if port in self.reduction.drives
                    else [arb(0)] * 3
                )
                rhs.append(
                    [
                        v + real(a).nonnegative_part().sqrt() + real(b)
                        for v, a, b in zip(
                            extra, direct["lampSquared"], direct["emission"]
                        )
                    ]
                )
            kernel = []
            for (a, b), direct in zip(pairs, response["kernels"], strict=True):
                extra = (
                    self.reduction.feedback(*sources[a], *sources[b], tolerance)
                    if (sources[a][0], sources[b][0]) in self.reduction.edges
                    else [arb(0)] * 3
                )
                kernel.append(
                    [
                        v + real(w).nonnegative_part().sqrt() / arb.pi()
                        for v, w in zip(extra, direct)
                    ]
                )
        return rhs, kernel
