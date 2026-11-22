"""Project the two-lobe hidden wall field over convex polygons on its active chart."""

from dataclasses import dataclass
from itertools import pairwise
from time import perf_counter

import mpmath as mp
import sympy as sp

from .disk_return_moments import val
from .paired_wall_orbits import Orbit, area, inside
from .region_optics import _area2, _clip
from .studio_lamp_certificate import scene
from .surface_geometry import x, y
from .two_continuous_axes import Response


def clip_box(poly, box):
    for line in (x - box[0][0], box[0][1] - x, y - box[1][0], box[1][1] - y):
        poly = _clip(poly, line)
    return poly


def solid_angle(old, poly):
    if not poly:
        return 0
    # Oriented fan triangles at the point lamp. Positive H preserves chart orientation.
    rays = [
        tuple(map(val, (a - old.light[0], b - old.light[1], old.H))) for a, b in poly
    ]

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    def triangle(u, v, w):
        l, m, n = (mp.sqrt(dot(z, z)) for z in (u, v, w))
        det = sum(
            u[i] * (v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3])
            for i in range(3)
        )
        return 2 * mp.atan2(
            det, l * m * n + n * dot(u, v) + l * dot(v, w) + m * dot(w, u)
        )

    return sum(triangle(rays[0], a, b) for a, b in pairwise(rays[1:]))


def direct_area(response, poly):
    src = response.first
    if src.box:
        poly = clip_box(poly, src.box)
    if not poly:
        return 0
    if src.kind == "lamp":
        p = _clip(poly, src.geometry.line)
        shadow = solid_angle(src.geometry, clip_box(p, src.shadow)) if src.shadow else 0
        return (
            src.geometry.rw
            * src.geometry.power
            * (solid_angle(src.geometry, p) - shadow)
        )
    if src.kind == "unit":
        return val(_area2(poly) / 2)
    # Affine source: its triangle mean is the mean of its three vertex values.
    a = poly[0]
    return sum(
        val(_area2((a, b, c)) / 2)
        * (
            1
            + sum(val(v[0]) for v in (a, b, c)) / 24
            + sum(val(v[1]) for v in (a, b, c)) / 48
        )
        for b, c in pairwise(poly[1:])
    )


def slices(poly):
    # The integral of 1+s between the two affine transverse edges is quadratic.
    # Work exactly in the unit chart, including repeated coordinates and vertical edges.
    edges = []
    for (a, c), (b, d) in zip(poly, poly[1:] + poly[:1]):
        if a != b:
            m = (d - c) / (b - a)
            edges.append((min(a, b), max(a, b), m, c - m * a))
    cuts = sorted({p[0] for p in poly})
    result = []
    for a, b in pairwise(cuts):
        pair = [(m, n) for lo, hi, m, n in edges if lo <= a < b <= hi]
        bottom, top = sorted(pair, key=lambda mn: mn[0] * (a + b) / 2 + mn[1])

        def coeff(edge):
            m, n = edge
            return (n + n * n / 2, m * (1 + n), m * m / 2)

        coeffs = tuple(val(v - u) for v, u in zip(coeff(top), coeff(bottom)))
        result.append((val(a), val(b), coeffs))
    return tuple(result)


def axial_read(moments, intervals, cross):
    # Integrate q(t) (G0 F + P c) in closed form, using H''=q.
    C = moments.total[0] - moments.total[1]
    result = 0
    for l, r, q in intervals:

        def endpoint(t, q=q):
            M = moments.at(t)
            u = M[1] + t * (C - M[0])
            v = C - M[0]
            return sum(
                co
                * (
                    (t ** (i + 1) * u) / (i + 1)
                    - (t ** (i + 2) * v + M[i + 2]) / ((i + 1) * (i + 2))
                    + cross
                    * (
                        2 * t ** (i + 2) / (3 * (i + 2))
                        - t ** (i + 3) / (2 * (i + 3))
                        - t ** (i + 4) / (6 * (i + 4))
                    )
                )
                for i, co in enumerate(q)
            )

        result += endpoint(r) - endpoint(l)
    return result


@dataclass(frozen=True)
class Region:
    physical: tuple
    horizontal: tuple
    vertical: tuple

    @classmethod
    def compile(cls, U, poly):
        if len(poly) < 3 or not all(inside(p, U) for p in poly):
            raise ValueError(
                "Expected a positive-area convex region inside the active aperture"
            )
        if _area2(poly) < 0:
            poly = poly[::-1]
        if any(
            _area2((poly[i - 2], poly[i - 1], poly[i])) < 0 for i in range(len(poly))
        ) or not _area2(poly):
            raise ValueError(
                "Expected a positive-area convex polygon in boundary order"
            )
        norm = tuple(tuple((v - a) / (b - a) for v, (a, b) in zip(p, U)) for p in poly)
        return cls(poly, slices(norm), slices(tuple((s, t) for t, s in norm)))

    def read(self, response):
        old = response.geometry
        return direct_area(response, self.physical) + val(area(old.U)) * (
            response.first.lam
            * axial_read(response.first.axial, self.horizontal, response.cy)
            + response.ly * axial_read(response.second, self.vertical, response.cx)
        )


def verify():
    old = Orbit(scene())
    U = old.U
    R = sp.Rational

    def points(*rows):
        return tuple(
            tuple(a + (b - a) * v for v, (a, b) in zip(row, U)) for row in rows
        )

    quad = points((0, 0), (1, 0), (1, 1), (0, 1))
    diamond = points(
        (R(1, 13), R(3, 7)),
        (R(4, 9), R(1, 12)),
        (R(12, 13), R(4, 9)),
        (R(3, 7), R(10, 11)),
    )
    quadrants = [
        Region.compile(U, quad[:3]),
        Region.compile(U, (quad[0], quad[2], quad[3])),
    ]
    region = Region.compile(U, diamond)
    oldbase = Response.prepare(old, "unit", box=U)
    V = ((R(-603, 1000), R(-594, 1000)), (R(1959, 1000), R(1968, 1000)))
    D = ((R(-633, 1000), R(-622, 1000)), (R(1975, 1000), R(1984, 1000)))
    newbase = Response.prepare(old, "unit", box=V)
    h = old.cavity.gap
    shadow = tuple(
        tuple(l + old.H / (old.H - h) * (z - l) for z in row)
        for l, row in zip(old.light, D)
    )
    gamma = val(h * h) / (
        2
        * mp.pi
        * val(
            h * h + sum(max((a - b) ** 2 for a in d for b in v) for d, v in zip(D, V))
        )
        ** 2
    )
    indices = (oldbase, newbase)
    G = mp.matrix([[f.integral(box) for f in indices] for box in (U, V)])
    norm = val(area(U))
    for kind in ("unit", "ramp", "lamp"):
        drive = Response.prepare(old, kind, shadow)
        profiles = (drive, *indices)
        assert all(
            abs(sum(tri.read(f) for tri in quadrants) - f.integral(U)) < mp.mpf("1e-36")
            for f in profiles
        )
        start = perf_counter()
        reads = [region.read(f) for f in profiles]
        elapsed = (perf_counter() - start) * 1000
        # Independent verification integrates the already settled axial field on each
        # sloping slice with fixed Gaussian nodes; it is outside the region primitive.
        import numpy as np
        from scipy.integrate import fixed_quad

        for f, read in zip(profiles, reads):
            ref = direct_area(f, region.physical)
            for axis, rows, coef, cross in (
                (f.first.axial, region.horizontal, f.first.lam, f.cy),
                (f.second, region.vertical, f.ly, f.cx),
            ):
                for lo, hi, q in rows:
                    cuts = sorted(
                        {
                            lo,
                            hi,
                            *(
                                (b - axis.left) / axis.width
                                for b, _, _ in axis.segments
                                if lo < (b - axis.left) / axis.width < hi
                            ),
                        }
                    )

                    def field(z, q=q, axis=axis, cross=cross):
                        return float(
                            sum(c * z**i for i, c in enumerate(q))
                            * (
                                axis.field(z)
                                + cross * (2 * z / 3 - z * z / 2 - z**3 / 6)
                            )
                        )

                    for a, b in pairwise(cuts):
                        val_ref = fixed_quad(
                            np.vectorize(field), float(a), float(b), n=8
                        )[0]
                        ref += norm * coef * val_ref
            assert abs(ref - read) < mp.mpf("1e-21")
        source = mp.matrix([drive.integral(box) for box in (U, V)])
        for gain in (mp.mpf(".70"), mp.mpf(".35")):
            coeffs = (old.kappa, gain * old.rw * gamma**2 * val(area(D)))
            moments = mp.lu_solve(mp.eye(2) - G * mp.diag(coeffs), source)
            total = reads[0] + sum(
                k * m * v for k, m, v in zip(coeffs, moments, reads[1:])
            )
            print(
                kind,
                gain,
                "hidden wall diamond integral",
                mp.nstr(total, 16),
                "three projection profiles ms",
                round(elapsed, 4),
                flush=True,
            )


if __name__ == "__main__":
    with mp.workdps(65):
        verify()
