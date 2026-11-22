"""Six complete area moments of the actual conic lamp aperture under an arbitrary convex clip."""

from dataclasses import dataclass
from itertools import pairwise

import mpmath as mp

from .clipped_lamp_moments import Conic, LampMoments, line_flux
from .disk_return_moments import val
from .planar_gap_exchange import area2, sides


def slabs(poly):
    bands = []
    for a, b in pairwise(sorted({p[1] for p in poly})):
        m = (a + b) / 2
        edges = []
        for p, q in sides(poly):
            if min(p[1], q[1]) < m < max(p[1], q[1]):
                slope = (q[0] - p[0]) / (q[1] - p[1])
                edges.append((slope, p[0] - slope * p[1]))
        if len(edges) != 2:
            raise ValueError("Expected a nondegenerate convex polygon")
        bounds = sorted(edges, key=lambda line: line[0] * m + line[1])
        bands.append((a, b, *bounds))
    return bands


def straight(a, b, H):
    first = line_flux(a, b, H)
    length = abs(b - a)
    if not length or a.imag == b.imag:
        return (0,) * 6
    u, v = ((b - a) / length).real, ((b - a) / length).imag
    s = u * a.real + v * a.imag
    z0, z1 = mp.hypot(H, abs(a)), mp.hypot(H, abs(b))
    L = 2 * mp.atanh(length / (z0 + z1))
    X = H * v * ((a.real - u * s) * L + u * (z1 - z0))
    Y = H * u * ((a.imag - v * s) * L + v * (z1 - z0))
    return convert(a, b, H, (*first, X, Y))


def convert(a, b, H, raw):
    f, x, y, xy, xdY, ydX = raw

    def end(z):
        return H * z.imag * mp.asinh(z.real / mp.hypot(H, z.imag))

    return (f, x, y, xy, end(b) - end(a) - ydX - H * H * f, xdY - H * H * f)


@dataclass(frozen=True)
class PreparedEdge:
    edge: object
    chart: object
    full: tuple

    def flux(self, t, u, a, b, H):
        if t == 0 and u == 1:
            return self.full
        if self.chart:
            return convert(a, b, H, self.chart.flux(t, u))
        return straight(a, b, H)


@dataclass(frozen=True)
class ConvexLamp:
    lamp: tuple
    H: object
    edges: tuple

    @classmethod
    def freeze(cls, source):
        prepared = []
        for edge in source.edges:
            a, b = edge.point(0), edge.point(1)
            if not edge.curve and not edge.N[1].imag:
                continue
            chart = (
                Conic.freeze(edge.N, edge.W, source.H, quadratic=True)
                if edge.curve
                else None
            )
            full = (
                convert(a, b, source.H, chart.flux(0, 1))
                if chart
                else straight(a, b, source.H)
            )
            prepared.append(PreparedEdge(edge, chart, full))
        return cls(source.lamp, source.H, tuple(prepared))

    def moments(self, polygon):
        # The Green form only contains dY. Horizontal source and clip edges have zero flux.
        poly = tuple(tuple(v - l for v, l in zip(p, self.lamp)) for p in polygon)
        if not poly or not area2(poly):
            return (0,) * 6
        total = [mp.mpf(0)] * 6
        for yl, yr, left, right in slabs(poly):
            low, high = val(yl), val(yr)
            left, right = tuple(map(val, left)), tuple(map(val, right))
            for E in self.edges:
                e = E.edge
                knots = sorted(
                    {
                        0,
                        1,
                        *e.roots_at(1, low),
                        *e.roots_at(1, high),
                        *e.line_roots(1, -left[0], -left[1]),
                        *e.line_roots(1, -right[0], -right[1]),
                    }
                )
                for t, u in pairwise(knots):
                    m = e.point((t + u) / 2)
                    if not low < m.imag < high:
                        continue
                    xl = left[0] * m.imag + left[1]
                    xr = right[0] * m.imag + right[1]
                    if m.real <= xl:
                        continue
                    a, b = e.point(t), e.point(u)

                    def cutline(line, a=a, b=b):
                        return straight(
                            mp.mpc(line[0] * a.imag + line[1], a.imag),
                            mp.mpc(line[0] * b.imag + line[1], b.imag),
                            self.H,
                        )

                    P = cutline(left)
                    Q = cutline(right) if m.real >= xr else E.flux(t, u, a, b, self.H)
                    for j in range(6):
                        total[j] += Q[j] - P[j]
        return tuple(total)


def verify():
    from fractions import Fraction as Fr
    from time import perf_counter_ns

    import numpy as np
    from flint import ctx
    from scipy.integrate import quad_vec

    from .cosine_lamp_native_patch import midpoint
    from .native_angular_strength import section
    from .native_wall_outline import aperture, compact_edges, conic
    from .planar_native_umbra import arrangement
    from .studio_lamp_certificate import scene

    data = scene()
    with ctx.workprec(270), mp.workdps(55):
        prep = aperture(arrangement["native_aperture"]())
        tri, rows, _ = prep
        L = LampMoments.compile(compact_edges(prepared=prep), data)
        t = perf_counter_ns()
        F = ConvexLamp.freeze(L)
        ct = (perf_counter_ns() - t) / 1e6
        x0, y0 = map(float, tri[0][:2])
        dx = float(tri[1][0] - tri[0][0])
        dy = float(tri[2][1] - tri[0][1])
        lx, ly = map(float, F.lamp)
        H = float(F.H)
        shapes = (
            (("-2.49", "1.348"), ("-2.47", "1.324"), ("-2.46", "1.340")),
            (
                ("-2.865", "1.492"),
                ("-2.830", "1.488"),
                ("-2.832", "1.504"),
                ("-2.864", "1.508"),
            ),
            (
                ("-.70", "1.716"),
                ("-.59", "1.714"),
                ("-.58", "1.755"),
                ("-.64", "1.761"),
            ),
            (("1.2", "2.0"), ("1.21", "1.99"), ("1.22", "2.01")),
            (("-3.4", "0"), ("3.4", "0"), ("3.4", "3.7"), ("-3.4", "3.7")),
        )
        for i, points in enumerate(shapes):
            poly = tuple(tuple(map(Fr, p)) for p in points)
            t = perf_counter_ns()
            got = np.array(F.moments(poly), float)
            mt = (perf_counter_ns() - t) / 1e6
            ref = np.zeros(6)
            for yl, yr, left, right in slabs(poly):
                extra = []
                for slope, b in (left, right):
                    for e in L.edges:
                        c = val(slope * F.lamp[1] + b - F.lamp[0])
                        for t in e.line_roots(1, -val(slope), -c):
                            extra.append(float(e.point(t).imag) + ly)
                for low, high, spans in rows:
                    if not spans:
                        continue
                    a, b = (
                        y0 + dy * float(midpoint(conic["point"](v)))
                        for v in (low, high)
                    )
                    a, b = max(float(yl), a), min(float(yr), b)
                    if a >= b:
                        continue

                    def axis(y, spans=spans, left=left, right=right):
                        B = H * H + (y - ly) ** 2

                        def inner(x):
                            X = x - lx
                            Y = y - ly
                            Z = np.sqrt(B + X * X)
                            v = H * X / (B * Z)
                            q = -H / Z
                            return np.array(
                                [
                                    v,
                                    q,
                                    Y * v,
                                    Y * q,
                                    H * (np.arcsinh(X / np.sqrt(B)) - X / Z),
                                    Y * Y * v,
                                ]
                            )

                        total = np.zeros(6)
                        for left_edge, right_edge in spans:
                            l, r = (
                                x0 + dx * section(q, (y - y0) / dy)
                                for q in (left_edge, right_edge)
                            )
                            l = max(l, float(left[0]) * y + float(left[1]))
                            r = min(r, float(right[0]) * y + float(right[1]))
                            if l < r:
                                total += inner(r) - inner(l)
                        return total

                    ref += quad_vec(
                        axis,
                        a,
                        b,
                        points=[v for v in extra if a < v < b],
                        epsabs=2e-15,
                        epsrel=5e-12,
                    )[0]
            assert np.allclose(got, ref, rtol=2e-10, atol=3e-16), (points, got, ref)
            print(
                "polygon, solid angle, X²/Y², max absolute difference, prepared ms, query ms",
                i,
                got[0],
                got[-2:],
                max(abs(got - ref)),
                ct,
                mt,
                flush=True,
            )


if __name__ == "__main__":
    verify()
