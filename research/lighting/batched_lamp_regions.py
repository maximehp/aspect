"""Shared exact straight-edge fluxes and signed conic corrections for nested angular openings."""

from dataclasses import dataclass
from functools import cache
from itertools import pairwise

import numpy as np
from flint import arb

from .clipped_lamp_moments import Edge, LampMoments, line_flux
from .frozen_radial_endpoints import real


def line_moments(ax, ay, bx, by, H):
    """Green flux of 1, X, Y, XY along an oriented straight segment."""
    dx, dy = bx - ax, by - ay
    length = np.hypot(dx, dy)
    u = np.divide(dx, length, out=np.zeros_like(length), where=length != 0)
    v = np.divide(dy, length, out=np.zeros_like(length), where=length != 0)
    z0 = np.sqrt(H * H + ax * ax + ay * ay)
    z1 = np.sqrt(H * H + bx * bx + by * by)
    s = u * ax + v * ay
    # Integral of dl/sqrt(H²+X²+Y²) on the actual line, including zero length.
    log = 2 * np.arctanh(length / (z0 + z1))

    # The triangle sides are great-circle arcs seen from the physical point lamp.
    def angle(x0, y0, z0, x1, y1, z1):
        return 2 * np.arctan2(
            x0 * y1 - y0 * x1, (H + z0) * (H + z1) + x0 * x1 + y0 * y1
        )

    A = np.hypot(H, ay)
    B = np.hypot(H, by)
    solid = (
        angle(0, ay, A, ax, ay, z0)
        + angle(ax, ay, z0, bx, by, z1)
        + angle(bx, by, z1, 0, by, B)
    )
    y = H * (u * log + np.arcsinh(ax / A) - np.arcsinh(bx / B))
    zz = (dx * (bx + ax) + dy * (by + ay)) / (z0 + z1)
    return np.array([solid, -H * v * log, y, -H * v * ((ay - v * s) * log + v * zz)])


def vertical_flux(x, a, b, H):
    A = np.hypot(x, H)
    zl = np.hypot(A, a)
    zh = np.hypot(A, b)
    return np.array(
        [
            np.arctan(x * b / (H * zh)) - np.arctan(x * a / (H * zl)),
            -2 * H * np.arctanh((b - a) / (zl + zh)),
            H * (np.arcsinh(x / np.hypot(H, a)) - np.arcsinh(x / np.hypot(H, b))),
            -H * (b - a) * (a + b) / (zl + zh),
        ]
    )


def interval(start, delta, lo, hi):
    d = np.where(delta == 0, 1, delta)
    a, b = (lo - start) / d, (hi - start) / d
    return (
        np.where(delta == 0, 0, np.minimum(a, b)),
        np.where(
            delta == 0, np.where((lo <= start) & (start <= hi), 1, -1), np.maximum(a, b)
        ),
    )


def pieces(bounds, width, point):
    """An axis of all nested windows, returning their true edges and affine weights."""
    a, b = bounds
    if point:
        zero = np.zeros((len(width), 1))
        return (a - width[:, None], a + width[:, None], zero + 1, zero)
    l, r = np.minimum(a + width, b - width), np.maximum(a + width, b - width)
    left = np.array([a - width, l, r]).T
    right = np.array([l, r, b + width]).T
    c = np.array([width - a, np.minimum(2 * width, b - a), b + width]).T
    k = np.broadcast_to([1, 0, -1], c.shape)
    return left, right, c, k


@dataclass(frozen=True)
class Lens:
    bounds: np.ndarray
    differential: np.ndarray
    contour: LampMoments


@dataclass(frozen=True)
class Batched:
    original: LampMoments
    lines: np.ndarray
    precise_lines: tuple
    lenses: tuple

    @classmethod
    def freeze(cls, original):
        lines = []
        lenses = []
        for e in original.edges:
            a, b = e.point(0), e.point(1)
            if a.imag != b.imag:
                lines.append((a.real, a.imag, b.real - a.real, b.imag - a.imag))
            if not e.curve:
                continue
            # A rational quadratic Bézier segment is contained in its Euclidean
            # control triangle when its three homogeneous weights have the same sign.
            n = e.N
            w = e.W
            assert min(w[0], w[0] + w[1] / 2, sum(w)) > 0
            c = (n[0] + n[1] / 2) / (w[0] + w[1] / 2)
            corners = np.array([[float(v.real), float(v.imag)] for v in (a, b, c)])
            bounds = np.stack(
                (
                    np.nextafter(corners.min(axis=0), -np.inf),
                    np.nextafter(corners.max(axis=0), np.inf),
                )
            )
            back = Edge((b, a - b), (1,), None, e.H, line_flux(b, a, e.H))
            lens = LampMoments(original.lamp, original.H, (e, back))
            lenses.append(
                Lens(
                    bounds,
                    np.array([float(x + y) for x, y in zip(e.whole, back.whole)]),
                    lens,
                )
            )
        return cls(
            original,
            np.array(lines, float),
            tuple(tuple(real(v).mid() for v in row) for row in lines),
            tuple(lenses),
        )

    def evaluate(self, target, bands, point, guarded=True):
        if not bands:
            return 0.0
        width = np.array([float(w) for w, _ in bands])
        rates = np.array([v for _, v in bands])
        center = self.original.lamp
        target_box = tuple((q, q) for q in target) if point else target
        x, y = [
            pieces(tuple(float(v - c) for v in b), width, point)
            for b, c in zip(target_box, center)
        ]
        if guarded and not point:
            total = self.precise_regions(target, bands)
        else:
            total = self.straight_regions(x, y, rates)
        for lens in self.lenses:
            lo, hi = lens.bounds
            inside = []
            possible = []
            for i, (l, r, c, k) in enumerate((x, y)):
                inside.append((l <= lo[i]) & (hi[i] <= r))
                possible.append(np.any((l < hi[i]) & (lo[i] < r), axis=1))
            full = np.any(inside[0], axis=1) & np.any(inside[1], axis=1)
            ii = np.flatnonzero(full)
            if len(ii):
                a, b = [np.argmax(v[ii], axis=1) for v in inside]
                c, k = x[2][ii, a], x[3][ii, a]
                d, f = y[2][ii, b], y[3][ii, b]
                total += np.dot(
                    rates[ii],
                    lens.differential @ np.array([c * d, k * d, c * f, k * f]),
                )
            for i in np.flatnonzero(possible[0] & possible[1] & ~full):
                w = bands[i][0]
                if point:
                    value = lens.contour.region(tuple((q - w, q + w) for q in target))
                else:
                    value = lens.contour.projected(target, w)
                total += rates[i] * float(value)
        return total

    def straight_regions(self, x, y, rates):
        # Broadcast over physical lobes, x and y polynomial pieces, and frozen edges.
        xl, xr, xc, xk = (v[:, :, None, None] for v in x)
        yl, yr, yc, yk = (v[:, None, :, None] for v in y)
        ax, ay, dx, dy = self.lines.T
        start, end = interval(ay, dy, yl, yr)
        start, end = np.maximum(0, start), np.minimum(1, end)
        middle = interval(ax, dx, xl, xr)
        # For a vertical boundary exactly at xl or xr assign it to only one branch.
        along = (dx != 0) | ((ax > xl) & (ax < xr))
        left = np.maximum(start, middle[0])
        right = np.minimum(end, middle[1])
        H = float(self.original.H)
        coeff = np.broadcast_arrays(xc * yc, xk * yc, xc * yk, xk * yk)
        total = 0.0
        ids = np.nonzero((left < right) & along)
        if len(ids[0]):
            n = ids[-1]
            a, b = left[ids], right[ids]
            start_y, end_y = ay[n] + dy[n] * a, ay[n] + dy[n] * b
            v = line_moments(ax[n] + dx[n] * a, start_y, ax[n] + dx[n] * b, end_y, H)
            v -= vertical_flux(x[0][ids[0], ids[1]], start_y, end_y, H)
            total += sum(
                np.sum(rates[ids[0]] * c[ids[:3] + (np.zeros_like(n),)] * i)
                for c, i in zip(coeff, v)
            )
        # Saturated x-prefix when the entire strip lies on the left of the boundary.
        t = (xr - ax) / np.where(dx == 0, 1, dx)
        left = np.where(dx > 0, np.maximum(start, t), start)
        right = np.where(dx < 0, np.minimum(end, t), end)
        ids = np.nonzero((left < right) & ((dx != 0) | (ax >= xr)))
        if len(ids[0]):
            n = ids[-1]
            a, b = left[ids], right[ids]
            start_y, end_y = ay[n] + dy[n] * a, ay[n] + dy[n] * b
            v = vertical_flux(x[1][ids[0], ids[1]], start_y, end_y, H) - vertical_flux(
                x[0][ids[0], ids[1]], start_y, end_y, H
            )
            total += sum(
                np.sum(rates[ids[0]] * c[ids[:3] + (np.zeros_like(n),)] * i)
                for c, i in zip(coeff, v)
            )
        return total

    def precise_regions(self, box, bands):
        # Use a common endpoint value whenever two clipped pieces meet, before
        # the cancellations between the four bilinear area moments.
        H = real(self.original.H)

        @cache
        def vertical(x, y):
            z = (H * H + x * x + y * y).sqrt()
            return (
                (x * y / (H * z)).atan(),
                -H * (y / (H * H + x * x).sqrt()).asinh(),
                -H * (x / (H * H + y * y).sqrt()).asinh(),
                -H * z,
            )

        @cache
        def edge_at(i, y):
            ax, ay, dx, dy = self.precise_lines[i]
            if not dx:
                return vertical(ax, y)
            if y == ay:
                return (0, 0, 0, 0)
            t = (y - ay) / dy
            bx = ax + t * dx
            L = (dx * dx + dy * dy).sqrt()
            u, v = dx / L, dy / L
            z0 = (H * H + ax * ax + ay * ay).sqrt()
            z1 = (H * H + bx * bx + y * y).sqrt()
            log = 2 * (t * L / (z0 + z1)).atanh()
            A = (H * H + ay * ay).sqrt()
            B = (H * H + y * y).sqrt()

            def angle(cross, dot, z0, z1):
                return 2 * arb.atan2(cross, (H + z0) * (H + z1) + dot)

            solid = (
                angle(-ay * ax, ay * ay, A, z0)
                + angle(ax * y - ay * bx, ax * bx + ay * y, z0, z1)
                + angle(bx * y, y * y, z1, B)
            )
            return (
                solid,
                -H * v * log,
                H * (u * log + (ax / A).asinh() - (bx / B).asinh()),
                -H * v * ((ay - v * (u * ax + v * ay)) * log + v * (z1 - z0)),
            )

        def axis(span, org, width):
            a, b = (v - org for v in span)
            middle = sorted((a + width, b - width))
            return [
                (real(l).mid(), real(r).mid(), real(c).mid(), k)
                for l, r, c, k in (
                    (a - width, middle[0], width - a, 1),
                    (*middle, min(b - a, 2 * width), 0),
                    (middle[1], b + width, b + width, -1),
                )
                if l < r
            ]

        total = arb(0)
        for width, rate in bands:
            xs, ys = [axis(span, o, width) for span, o in zip(box, self.original.lamp)]
            for i, (ax, ay, dx, dy) in enumerate(self.precise_lines):
                low, high = sorted((ay, (ay + dy).mid()))
                orient = 1 if dy > 0 else -1
                for yl, yr, yc, yk in ys:
                    l, r = max(low, yl), min(high, yr)
                    if l >= r:
                        continue
                    for xl, xr, xc, xk in xs:
                        coeff = (xc * yc, xk * yc, xc * yk, xk * yk)
                        if not dx:
                            if ax <= xl:
                                continue
                            x = min(ax, xr)
                            intervals = [(l, r, x)]
                        else:
                            xa = (ax + (l - ay) * dx / dy).mid()
                            xb = (ax + (r - ay) * dx / dy).mid()
                            if max(xa, xb) <= xl:
                                continue
                            if min(xa, xb) >= xr:
                                intervals = [(l, r, xr)]
                            else:
                                yx = [(ay + (x - ax) * dy / dx).mid() for x in (xl, xr)]
                                knots = sorted({l, r, *(y for y in yx if l < y < r)})
                                intervals = []
                                for l0, r0 in pairwise(knots):
                                    xm = ax + ((l0 + r0) / 2 - ay) * dx / dy
                                    if xm > xl:
                                        intervals.append(
                                            (l0, r0, xr if xm >= xr else None)
                                        )
                        for l0, r0, x in intervals:
                            U, V = vertical(xl, l0), vertical(xl, r0)
                            P, Q = (
                                (edge_at(i, l0), edge_at(i, r0))
                                if x is None
                                else (vertical(x, l0), vertical(x, r0))
                            )
                            value = sum(
                                c * (s - p - v + u)
                                for c, s, p, v, u in zip(coeff, Q, P, V, U)
                                if c
                            )
                            total += orient * rate * value
        return float(total)

    def region(self, box):
        return self.original.region(box)

    def weighted_regions(self, point, bands):
        return self.evaluate(point, bands, True)

    def weighted_projected(self, clip, bands):
        return self.evaluate(clip, bands, False)


def verify():
    import resource
    from dataclasses import replace
    from fractions import Fraction as Fr
    from statistics import median

    import mpmath as mp
    from flint import ctx

    from .native_angular_strength import physical_slopes, timed
    from .native_paper_matte_port import Frozen, Matte
    from .native_wall_outline import aperture, compact_edges
    from .planar_native_umbra import arrangement
    from .radial_hidden_paper import box, mids
    from .studio_lamp_certificate import scene

    data = scene()
    with ctx.workprec(270), mp.workdps(55):
        prep = aperture(geom := arrangement["native_aperture"]())
        L = LampMoments.compile(compact_edges(prepared=prep), data)
        base = Frozen.compile(data, geom, prep, L)
        slopes = physical_slopes(base.core.old)
        fs, ms = timed(lambda: tuple(Batched.freeze(f) for f in base.core.old.lamp))
        cpu = base.recoat_source(slopes)
        old = base.core.old
        fastbase = replace(base, core=replace(base.core, old=replace(old, lamp=fs)))
        fast, prepare = timed(fastbase.recoat_source, slopes)
        raw = cpu.core.old
        new = fast.core.old
        points = [
            tuple(map(Fr, pt))
            for pt in (("-.597", "1.885"), (".25", "1.94"), ("1", "1.05"))
        ]
        rect = box(("-.652", "-.625"), ("2.028", "2.055"))
        clip = tuple(((a + t) / 2, (b + t) / 2) for t, (a, b) in zip(mids(rect), rect))
        for f in fs:
            # Include an actual partial curved lens, a vertex, and two ordinary new face queries.
            for (x, y), w in [
                (("-2.475", "1.335"), ".004"),
                (("-2.85", "1.497"), ".004"),
                (("-.597", "1.885"), ".32"),
                (("1", "1.05"), "2.0"),
            ]:
                p = tuple(map(Fr, (x, y)))
                r = Fr(w)
                C = tuple((v - r / 4, v + r / 3) for v in p)
                for q, point in ((p, True), (C, False)):
                    out = f.evaluate(q, [(r, 1)], point)
                    orig = (
                        f.original.weighted_regions
                        if point
                        else f.original.weighted_projected
                    )(q, [(r, 1)])
                    assert abs(out - orig) < 4e-14, (x, y, r, point, out, orig)
        coarse = sum(f.evaluate(clip, new.bands, False, guarded=False) for f in fs[:1])
        oracle = fs[0].original.weighted_projected(clip, new.bands)
        print("unguarded clip relative error", (coarse - oracle) / oracle)
        peak = 0.0
        for target, method in [(p, "receive") for p in points] + [
            (q, "projected") for q in (rect, clip, old.g.P)
        ]:
            a = getattr(new, method)(target)
            b = getattr(raw, method)(target)
            peak = max(peak, max(abs((a[:2] - b[:2]) / b[:2])))
            print(
                "target, direct, reference, relative",
                target,
                a[:2],
                b[:2],
                (a[:2] - b[:2]) / b[:2],
                flush=True,
            )
            assert np.allclose(a, b, rtol=5e-12, atol=1e-17)
        face, install = timed(Matte.attach, fast, ((rect, 0.87),))
        state = face.settle(0, [30, 0, 0, 0], 0.73, [0])
        prior = Matte.attach(cpu, ((rect, 0.87),))
        standard = prior.settle(0, [30, 0, 0, 0], 0.73, [0])
        for fun, q in (
            ("old_point", points[0]),
            ("new_point", mids(rect)),
            ("new_region", clip),
            ("old_region", old.g.P),
        ):
            x = getattr(face, fun)(q, state)
            y = getattr(prior, fun)(q, standard)
            assert np.isclose(x, y, rtol=1e-8, atol=1e-16), (fun, x, y)
        for method, q in [
            (new.receive, points[0]),
            (new.projected, clip),
            (face.new_region, clip),
        ]:
            args = (q, state) if method == face.new_region else (q,)
            results = [timed(method, *args)[1] for _ in range(41)]
            print(method.__name__, "median ms", median(results))
        print(
            "lens preparation, edited freeze, installation ms, max tested relative difference, peak RSS",
            ms,
            prepare,
            install,
            peak,
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
