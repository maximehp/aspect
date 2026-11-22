"""Independent full-domain finite-wall certificate. Integer convolutions use FLINT/GMP."""

from fractions import Fraction as F
from time import perf_counter

import numpy as np
from flint import arb, ctx, fmpz

from .ordinary_slat_order import envelopes
from .rounded_slat_actions import Shadow
from .studio_lamp_certificate import WallLamp

S = 2**25  # field units
Q = 2**34  # Lambertian cell-mass units
TICKS = 200  # per metre
RADIUS = 140  # half-width in verification cells


def number(x):
    return arb(x.numerator) / x.denominator


def cell_mask(planes, box):
    """Cells wholly / possibly inside a convex intersection of exact halfplanes."""
    x0, x1, y0, y1 = box
    i = np.arange(x1 - x0, dtype=np.int64)[:, None]
    j = np.arange(y1 - y0, dtype=np.int64)
    sure = np.ones((len(i), len(j)), bool)
    possible = sure.copy()
    for a, b, c in planes:
        a, b, c = F(a, TICKS), F(b, TICKS), F(c)
        c += a * x0 + b * y0
        scale = max(abs(a), abs(b), abs(c))
        if not scale:
            continue
        A, B, C = (int(v * 2**40 // scale) for v in (a, b, c))
        base = A * i + B * j + C
        # Each fixed coefficient rounds down by less than 1 in these units.
        sure &= base + min(A, 0) + min(B, 0) > 0
        possible &= base + max(A, 0) + max(B, 0) + (x1 - x0) + (y1 - y0) + 1 >= 0
    return sure, possible


def planes(poly):
    area = sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(poly, poly[1:] + poly[:1]))
    if area < 0:
        poly = poly[::-1]
    return [
        (p[1] - q[1], q[0] - p[0], p[0] * q[1] - q[0] * p[1])
        for p, q in zip(poly, poly[1:] + poly[:1])
    ]


def wall_tail_bound(wall, paper, h, patch=None):
    """Evaluate the existing four-half-plane omitted-wall proof outwards."""
    margins = []
    for i, ((a, b), (c, d)) in enumerate(zip(wall, paper)):
        if patch is not None:
            c = min(c, F(patch.box[2 * i], 100))
            d = max(d, F(patch.box[2 * i + 1], 100))
        margins.extend((c - a, b - d))
    assert min(margins) > 0
    H = number(h)
    total = arb(0)
    for m in map(number, margins):
        s = (H * H + m * m).sqrt()
        total += (H * H / (2 * s * (s + m))) ** 2
    return float(np.nextafter(float(total.upper()), np.inf))


def corrected_wall_tail(wall_bound, exterior, surface_boxes, gap):
    # Subtract a guaranteed minimum row mass of the exterior minorant.
    # Its four endpoint extrema bound the farthest distance on each rectangle.
    total = arb(0)
    for a, b, c, d in exterior.boxes:
        xlo, xhi, ylo, yhi = (F(t, 100) for t in (a, b, c, d))
        mins = []
        for (l, r), (bot, top) in surface_boxes:
            dx = max(abs(xlo - r), abs(xhi - l))
            dy = max(abs(ylo - top), abs(yhi - bot))
            mins.append(number(gap**2 / (gap**2 + dx**2 + dy**2) ** 2) / arb.pi())
        areas = [number((r - l) * (t - bot)) for (l, r), (bot, t) in surface_boxes]
        total += (
            number((xhi - xlo) * (yhi - ylo))
            * min(mins)
            * sum(g * area for g, area in zip(mins, areas))
        )
    return float(np.nextafter(float((arb(wall_bound) - total).upper()), np.inf))


def isolated_shadow(data):
    from .studio_lamp_certificate import ranges

    by_id = {s["id"]: s for s in data["sheets"]}
    p, w = by_id["print-paper"], by_id["north-wall"]
    H = data["lamp"][2] - w["center"][2]
    h = p["center"][2] - w["center"][2]
    return tuple(
        tuple(l + (v - l) * H / (H - h) for v in span)
        for l, span in zip(data["lamp"], ranges(p)[:2])
    )


def source_bounds(data, wall, isolated=False):
    box = tuple(v * (TICKS // 100) for v in wall.box)
    shape = tuple(h - l for l, h in zip(box[::2], box[1::2]))
    lit = np.ones(shape, bool)
    possible = lit.copy()
    if isolated:
        (a, b), (c, d) = isolated_shadow(data)
        inside, overlap = cell_mask(
            [(1, 0, -a), (-1, 0, b), (0, 1, -c), (0, -1, d)], box
        )
        lit &= ~overlap
        possible &= ~inside
    else:
        native = WallLamp(data)
        for block in native.sheets:
            inside, overlap = cell_mask([p[:3] for p in block], box)
            lit &= ~overlap
            possible &= ~inside
        with ctx.workprec(300):
            inner, outer = envelopes(Shadow.prepare(data))
        _, overlap = cell_mask(planes(outer), box)
        inside, _ = cell_mask(planes(inner), box)
        lit &= ~overlap
        possible &= ~inside
    lx, ly, lz = map(float, data["lamp"])
    wall_z = float(
        next(s["center"][2] for s in data["sheets"] if s["id"] == "north-wall")
    )
    H = lz - wall_z
    far, near = [], []
    for a, b, l in zip(box[::2], box[1::2], (lx, ly)):
        v = np.arange(a, b + 1) / TICKS - l
        far.append(np.maximum(abs(v[1:]), abs(v[:-1])))
        near.append(np.maximum(0, np.maximum(v[:-1], -v[1:])))

    def flux(v):
        r2 = H * H + v[0][:, None] ** 2 + v[1] ** 2
        return H / (r2 * np.sqrt(r2))

    # Direct basic operations and sqrt only, all native coordinates < 10 m,
    # H > 5 m. The absolute pad also covers the decimal->binary conversion.
    return (
        lit * (flux(far) - 1e-13),
        possible * (flux(near) + 1e-13),
        int((possible & ~lit).sum()),
    )


def hat_bounds(chart, rgb, ch):
    """Outward bounds for exact bilinear fields at all verification vertices."""
    k = chart.step * (TICKS // 100)
    nodes = rgb[..., ch]
    bounds = []
    for lower in (True, False):
        a = (np.floor(nodes * S) if lower else np.ceil(nodes * S)).astype(np.int64)
        for axis in (0, 1):
            z = np.moveaxis(a, axis, 0)
            index = np.arange((len(z) - 1) * k + 1)
            left = np.minimum(index // k, len(z) - 2)
            t = (index - k * left)[:, None]
            v = (k - t) * z[left] + t * z[left + 1]
            a = np.moveaxis(v // k if lower else -((-v) // k), 0, axis)
        bounds.append(a)
    return bounds


def extrema(bounds):
    return [
        op.reduce([a[:-1, :-1], a[1:, :-1], a[:-1, 1:], a[1:, 1:]])
        for op, a in zip((np.minimum, np.maximum), bounds)
    ]


def masses(h):
    with ctx.workprec(112):
        gap = number(h)
        coords = [arb(i) / TICKS for i in range(RADIUS + 1)]
        scales = [(gap * gap + x * x).sqrt() for x in coords]
        # Signed rectangle primitive of the physical kernel, by two derivatives.
        f = [
            [
                (x / u * (y / u).atan() + y / v * (x / v).atan()) / (2 * arb.pi())
                for y, v in zip(coords, scales)
            ]
            for x, u in zip(coords, scales)
        ]
        lo, hi = np.empty((2, RADIUS, RADIUS), np.int64)
        for i in range(RADIUS):
            for j in range(RADIUS):
                val = Q * (f[i + 1][j + 1] - f[i][j + 1] - f[i + 1][j] + f[i][j])
                lo[i, j] = int(val.lower().floor().unique_fmpz())
                hi[i, j] = int(val.upper().ceil().unique_fmpz())
        assert lo.min() >= 0 and (hi - lo).max() <= 2

        def mirror(z):
            z = np.vstack([z[::-1], z])
            return np.hstack([z[:, ::-1], z])

        return mirror(lo), mirror(hi)


class IntegerLeg:
    """Zero-extended linear convolution; disjoint 64-bit digits, no rounded FFT."""

    def __init__(self, shape, kernels):
        hi, wi = shape
        hk, wk = kernels[0].shape
        self.shape = (hi + hk - 1, wi + wk - 1)
        self.width = self.shape[1]
        self.k = tuple(self.pack(v) for v in kernels)
        self.kernel_sum = int(kernels[1].sum())
        self.kernel_span = int((kernels[1] - kernels[0]).sum())

    def pack(self, a):
        h, w = a.shape
        buf = np.zeros((h, self.width), dtype="<u8")
        buf[:, :w] = a
        return fmpz(int.from_bytes(buf.tobytes(), "little"))

    def evaluate(self, lower, upper):
        # Use the opposite kernel enclosure for the negative part.
        result = []
        for a, lo, hi in [(lower, *self.k), (upper, *self.k[::-1])]:
            maximum = max(abs(int(a.min())), abs(int(a.max())))
            assert maximum * self.kernel_sum < 2**63

            def unpack(n):
                raw = int(n).to_bytes(8 * self.shape[0] * self.width, "little")
                grid = np.frombuffer(raw, dtype="<u8").reshape(self.shape)
                r = RADIUS - 1
                return grid[r : r + a.shape[0] + 1, r : r + a.shape[1] + 1].astype(
                    np.int64
                )

            pos = unpack(self.pack(np.maximum(a, 0)) * lo)
            if a.min() < 0:
                pos -= unpack(self.pack(np.maximum(-a, 0)) * hi)
            result.append(pos / (S * Q))
        return result


def enclose(chart, values, channel):
    v = hat_bounds(chart, values, channel)
    return v, extrema(v)


class Certificate:
    def __init__(self, data, wall, h):
        self.source_lo, self.source_hi, self.uncertain_cells = source_bounds(data, wall)
        self.isolated = source_bounds(data, wall, isolated=True)[:2]
        self.wall = wall
        self.h = h
        self.leg = IntegerLeg(self.source_lo.shape, masses(h))

    def slices(self, chart, vertices):
        return tuple(
            slice((a - w) * (TICKS // 100), (b - w) * (TICKS // 100) + int(vertices))
            for a, b, w in zip(chart.box[::2], chart.box[1::2], self.wall.box[::2])
        )

    def compare(self, candidate, transferred, src, gain, chart):
        # K f is C2 across all candidate boundaries. Extend f by zero.
        # Include possible mass beyond the truncated square in both directions.
        fmin = min(0.0, src[0].min() / S)
        fmax = max(0.0, src[1].max() / S)
        tail = float(self.h) ** 2 / (float(self.h) ** 2 + (RADIUS / TICKS) ** 2)
        lo, hi = transferred
        mid_defect = max(
            np.max(candidate[1] / S - gain * lo), np.max(gain * hi - candidate[0] / S)
        )
        nodal = max(
            np.max(candidate[1] / S - gain * (lo + tail * fmin)),
            np.max(gain * (hi + tail * fmax) - candidate[0] / S),
        )
        lift = gain * 0.9 * (fmax - fmin) / (4 * (TICKS * float(self.h)) ** 2)
        # Bilinear candidate has zero pure second derivatives in each verifier cell.
        # Short final float evaluation and source flux arithmetic are outward padded.
        # True chart endpoints differ from integer cm by < 1e-15 m (driver checks).
        # Sum of area symmetric differences < 1e-13 m^2. K <= 1/(pi*h^2),
        # |field| < 10, one-sided slopes < 1000/m, and |grad K|_1 <= 2/h.
        # Constant extension covers any microscopic strip at an outer edge.
        pad = 1e-9
        assert (
            max(
                abs(fmin),
                abs(fmax),
                abs(candidate[0]).max() / S,
                abs(candidate[1]).max() / S,
            )
            < 10
        )
        total = float(max(0, nodal) + lift + pad)
        residual_lo = candidate[0] / S - gain * (hi + tail * fmax) - pad
        residual_hi = candidate[1] / S - gain * (lo + tail * fmin) + pad
        lower = np.maximum(residual_lo, -residual_hi)
        worst = np.unravel_index(lower.argmax(), lower.shape)

        def xy(ij):
            return [a / 100 + int(i) / TICKS for a, i in zip(chart.box[::2], ij)]

        probes = [
            (0, 0),
            (0, lower.shape[1] // 2),
            (lower.shape[0] // 2, lower.shape[1] // 2),
            (lower.shape[0] - 1, lower.shape[1] - 1),
        ]
        locations = [
            dict(xy=xy(i), signed=[float(residual_lo[i]), float(residual_hi[i])])
            for i in probes
        ]
        arithmetic = (
            3 / S + gain * (4 / S + (fmax - fmin) * self.leg.kernel_span / Q) + 1e-12
        )
        return dict(
            upper=total,
            physical_rounding_pad=pad,
            probes=locations,
            witnessed_lower=float(max(0, lower[worst])),
            witness_xy=xy(worst),
            nodal_before_tail=float(mid_defect),
            tail_allowance=float(nodal - mid_defect),
            between_nodes=float(lift),
            arithmetic_included_at_most=float(arithmetic),
        )

    def run(self, fields, wallvals, light, rp, rw, power):
        out = []
        t = perf_counter()
        for c in range(3):
            wnodes, wcells = enclose(self.wall, wallvals, c)
            surface_cells = [np.zeros(self.source_lo.shape, np.int64) for _ in range(2)]
            nodes = []
            for chart, values, albedo in fields:
                v, cells = enclose(chart, values, c)
                nodes.append((chart, v, albedo[c]))
                for dst, k in zip(surface_cells, cells):
                    dst[self.slices(chart, False)] = k
            wsource = []
            bounds = (
                self.isolated
                if light == "isolated"
                else (self.source_lo, self.source_hi)
            )
            for k, bound, op in zip(wcells, bounds, (np.floor, np.ceil)):
                E = (
                    op(
                        S
                        * (
                            bound * rw[c] * power[c]
                            + (-1e-13 if op is np.floor else 1e-13)
                        )
                    ).astype(np.int64)
                    if light
                    else S
                )
                wsource.append(k + E)
            toward_p = self.leg.evaluate(*wsource)
            toward_w = self.leg.evaluate(*surface_cells)
            row = [
                self.compare(
                    v, [a[self.slices(ch, True)] for a in toward_p], wsource, g, ch
                )
                for ch, v, g in nodes
            ]
            row += [self.compare(wnodes, toward_w, surface_cells, rw[c], self.wall)]
            out.append(row)
        error = []
        for c, row in enumerate(out):
            wall_defect = row[-1]["upper"]
            active = [(g[c], r["upper"]) for (_, _, g), r in zip(fields, row)]
            union = max((r + g * wall_defect) / (1 - g * rw[c]) for g, r in active)
            wall_error = wall_defect + rw[c] * union
            error.append(
                [float((r + g * wall_error) * (1 + 1e-12)) for g, r in active]
                + [float(wall_error * (1 + 1e-12))]
            )
        return dict(
            settled_error_upper_by_channel=error,
            order=["paper"] + (["reflector"] if len(fields) > 1 else []) + ["wall"],
            by_channel=out,
            seconds=perf_counter() - t,
        )


def certified_product(A, x):
    """Standard binary64 dot-product bound, including error in computing its radius."""
    v, rad = x
    eps = np.finfo(float).eps
    y = A @ v
    magnitude = abs(A) @ (abs(v) + rad)
    out = (abs(A) @ rad + (4 * A.shape[1] * eps) * magnitude) * (
        1 + 4 * A.shape[1] * eps
    ) + 1e-290
    return y, out


def plus(a, b):
    return a[0] + b[0], (
        a[1] + b[1] + 1e-15 * (abs(a[0]) + abs(b[0]) + a[1] + b[1])
    ) * (1 + 1e-15) + 1e-290


def scale(a, g):
    return a[0] * g, (a[1] * abs(g) + 1e-15 * (abs(a[0]) + a[1]) * abs(g)) * (
        1 + 1e-15
    ) + 1e-290


def finite_balance(model, audit_tree, paper, values, rhs, q, rw, joined=None):
    """Residual including recovery of nodal values, against the stored finite law."""

    def zero(v):
        return v, np.zeros_like(v)

    def block(row, b):
        if hasattr(row, "diag"):
            return certified_product(row.diag, b)
        pieces = [(b[0][i], b[1][i]) for i in row.idx]
        terms = [certified_product(u.T, v) for u, v in zip(row.uv, pieces)]
        out = [np.empty_like(b[0]), np.empty_like(b[1])]
        for i, node, x, u, t in zip(
            row.idx, row.children, pieces, row.uv, reversed(terms)
        ):
            result = plus(block(node, x), certified_product(u, t))
            out[0][i], out[1][i] = result
        return out

    def law(x):
        if audit_tree is not None:
            return block(audit_tree, x)
        return certified_product(
            model.U, scale(certified_product(model.U.T, x), model.s)
        )

    bounds = []
    for c, g in enumerate(q):
        old = certified_product(paper.LT, zero(values[..., c].ravel()))
        action = law(old)
        if joined:
            patch, jfield, inc, gain, cross, bare = joined
            new = certified_product(patch.LT, zero(jfield[..., c].ravel()))
            action = plus(action, certified_product(cross, new))
            jaction = plus(
                certified_product(cross.T, old), certified_product(bare, new)
            )
            jr = plus(new, scale(plus(zero(inc[:, c]), scale(jaction, rw[c])), -gain))
        residual = plus(plus(old, scale(zero(rhs[:, c]), -1)), scale(action, -g))
        bounds.append(
            [
                float(np.max(abs(a) + b) * (1 + 1e-14))
                for a, b in ([residual, jr] if joined else [residual])
            ]
        )
    return bounds
