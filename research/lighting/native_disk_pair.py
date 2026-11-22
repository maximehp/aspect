"""Two native extended-area crossings through concentric circular apertures, free receiver."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise
from math import atan2, cos, floor, hypot, pi, sin, sqrt
from time import perf_counter_ns

from scipy.special import elliprd, elliprf

from .native_wall_quadratic import Pair
from .studio_lamp_certificate import scene


def disk(r, R, h):
    u = h * h + r * r - R * R
    q = hypot(u, 2 * h * R)
    if u > 0:
        return 2 * (R * h) ** 2 / (q * (q + u))
    return (1 - u / q) / 2


def twice(r, R, S, h, *, dipole=False):
    """View of a uniformly bright R disk after a native reflection on an S disk.

    Native albedos multiply this geometric result separately. Coordinates of the
    free receiver enter only via distance to the common disk axis. With dipole
    enabled, return the radial amplitude for source x/R on the positive x axis.
    """
    if min(h, R, S) <= 0 or r < 0:
        raise ValueError(
            "Expected positive radii and gap, and nonnegative receiver radius"
        )
    a = R * R - h * h
    b = 2 * h * R
    delta = R * R - r * r
    d = 2 * h * r
    # Whole-area angular integration reduces the remaining rational differential
    # to a quadratic form on (cos theta, sin theta).
    m00, m01, m11 = delta * delta + d * d, delta * b, b * b
    split = hypot(m00 - m11, 2 * m01)
    lam = (m00 + m11 + split) / 2
    phi = atan2(2 * m01, m00 - m11) / 2
    C, T = cos(phi), sin(phi)
    n00 = 2 * (h * R) ** 2 if dipole else 0
    off = b * (R * R if dipole else R * R + r * r) / 2
    nc = n00 * C * C + 2 * off * C * T + b * b * T * T
    ns = n00 * T * T - 2 * off * C * T + b * b * C * C
    nx = off * (C * C - T * T) + (b * b - n00) * C * T
    l = atan2(-a, b) - phi
    u = atan2(S * S - a, b) - phi
    comp = (b * d / lam) ** 2

    def endpoint(t):
        n = floor((t + pi / 2) / pi)
        reduced = t - n * pi
        st, ct = sin(reduced), cos(reduced)
        D = ct * ct + comp * st * st
        f = st * elliprf(1, ct * ct, D)
        Is = st**3 * elliprd(1, ct * ct, D) / 3
        return n, f, Is, sqrt(D), st * st

    nl, fl, sl, dl, xl = endpoint(l)
    nu, fu, su, du, xu = endpoint(u)
    Fint, Is = fu - fl, su - sl
    periods = 2 * (nu - nl)
    if periods:
        Fint += periods * elliprf(1, 0, comp)
        Is += periods * elliprd(1, 0, comp) / 3
    Ic = Fint - comp * Is
    Ix = (xu - xl) / (du * dl * (du + dl))
    correction = (nc * Ic + ns * Is + 2 * nx * Ix) / (lam * sqrt(lam))
    if dipole:

        def elementary(u):
            t = u + h * h - r * r
            return (t / (4 * h * h) - 1) / hypot(t, d)

        return h * h * r / R * (elementary(S * S) - elementary(0) - correction)
    return (disk(r, S, h) - h * h * correction) / 2


def first_affine(x, y, R, h):
    """Disk action on the normalized affine source (3x+4y)/(5R)."""
    u = x * x + y * y + h * h - R * R
    b = 2 * R * R / (u + 2 * R * R + hypot(u, 2 * h * R))
    return disk(hypot(x, y), R, h) * b * (3 * x + 4 * y) / (5 * R)


def second_affine(x, y, R, S, h):
    r = hypot(x, y)
    if r == 0:
        return 0.0
    return (3 * x + 4 * y) / (5 * r) * twice(r, R, S, h, dipole=True)


@dataclass(frozen=True)
class Disks:
    paper: float
    wall: float
    h: float
    rp: float
    rw: float

    def actual_fields(self, r, I, J, wall):
        # Two independent wall-only sources, both nonnegative. The second adds
        # a physically bounded bright inner disk to its settled wall texture.
        if r > (self.wall if wall else self.paper):
            return 0.0
        inner = self.wall / 3
        if wall:
            return I + J * (1 + 0.1 * (r <= inner))
        return self.rp * (
            (I + J) * disk(r, self.wall, self.h) + 0.1 * J * disk(r, inner, self.h)
        )

    def source(self, r, I, J):
        if r > self.wall:
            return 0.0
        return self.actual_fields(r, I, J, True) - self.rp * self.rw * (
            (I + J) * twice(r, self.wall, self.paper, self.h)
            + 0.1 * J * twice(r, self.wall / 3, self.paper, self.h)
        )

    def calibrated(self, r):
        # Only this alternative fixture changes the paper scalar albedo. Its wall
        # receives exactly unit uniform drive, with no direct paper illumination.
        # Convolution of nonnegative radial decreasing functions is radial
        # decreasing. Both terms in the denominator attain their minimum at the rim.
        smin = disk(self.paper, self.wall, self.h)
        tmin = twice(self.paper, self.paper, self.wall, self.h)
        c = self.rp * smin / (1 - self.rp * self.rw * tmin)
        return c, c / (
            disk(r, self.wall, self.h)
            + self.rw * c * twice(r, self.paper, self.wall, self.h)
        )

    def affine_control(self, x, y, tilt):
        """Unit wall-only supply on active disks. Return both fields and paper albedo."""
        R, S, h = self.paper, self.wall, self.h
        if abs(tilt) >= 1:
            raise ValueError("Expected an affine tilt of magnitude less than one")
        q = self.rp * self.rw
        rim = twice(R, R, S, h)
        c = self.rp * disk(R, S, h) / (1 + abs(tilt) - q * (1 - abs(tilt)) * rim)
        r = hypot(x, y)
        wall = 1 + self.rw * c * (disk(r, R, h) + tilt * first_affine(x, y, R, h))
        if r > R:
            return 0.0, wall if r <= S else 0.0, 0.0
        paper = c * (1 + tilt * (3 * x + 4 * y) / (5 * R))
        incidence = disk(r, S, h) + self.rw * c * (
            twice(r, R, S, h) + tilt * second_affine(x, y, R, S, h)
        )
        return paper, wall, paper / incidence


def verify():
    import tracemalloc
    from statistics import median

    from scipy.integrate import quad

    g = Pair.compile(scene())
    h = float(g.gap)
    R, S = 0.84, 1.72
    o = tuple((a + b) / 2 for a, b in g.P)
    assert all(a <= c - F(21, 25) < c + F(21, 25) <= b for c, (a, b) in zip(o, g.P))
    assert all(a <= c - F(43, 25) < c + F(43, 25) <= b for c, (a, b) in zip(o, g.W))

    def reference(r, origin, mid):
        def row(u):
            A = u + h * h + r * r
            d = hypot(u + h * h - r * r, 2 * h * r)
            return h * h * A * disk(sqrt(u), origin, h) / d**3

        return quad(
            row,
            0,
            mid * mid,
            points=[r * r] if 0 < r < mid else None,
            epsabs=1e-13,
            epsrel=2e-13,
        )[0]

    for origin, mid in ((S, R), (R, S), (S / 3, R)):
        for r in (
            0,
            1e-14,
            0.026,
            0.417,
            R,
            origin,
            origin * (1 + 1e-12),
            origin * (1 - 1e-12),
            1.21,
            S,
            2.4,
        ):
            v = twice(r, origin, mid, h)
            ref = reference(r, origin, mid)
            assert abs(v - ref) < 2e-9, (origin, mid, r, v, ref)
    a = Disks(R, S, h, float(g.paper_rgb[0]), float(g.wall_rgb[0]))
    for r in (0, 0.417, R):
        c, material = a.calibrated(r)
        inv = material * (disk(r, S, h) + a.rw * c * twice(r, R, S, h))
        assert 0 < material <= a.rp * (1 + 2e-15) and abs(c - inv) < 2e-15
        print(
            "r / native W-to-P-to-W / uniform-control paper scalar and native fraction",
            r,
            twice(r, S, R, h),
            material,
            material / a.rp,
            flush=True,
        )
    for I, J in ((1, 0), (0, 1), (0.2, 0.7)):
        for r in (0, 0.417, R, S):
            assert a.source(r, I, J) >= 0
            expected = a.source(r, I, J) + a.rp * a.rw * (
                (I + J) * reference(r, S, R) + 0.1 * J * reference(r, S / 3, R)
            )
            assert abs(expected - a.actual_fields(r, I, J, True)) < 2e-9
        print(
            "two actual native disk loads / wall supply at 0 and 1.3 / paper at rim",
            I,
            J,
            a.source(0, I, J),
            a.source(1.3, I, J),
            a.actual_fields(R, I, J, False),
        )

    # Independent original area balance for both orientations. The only
    # previous result used by the quadrature is the first native disk action.
    from scipy.integrate import dblquad

    def original(x, y, R, S, affine):
        def integrand(theta, radius):
            xx, yy = radius * cos(theta), radius * sin(theta)
            first = first_affine(xx, yy, R, h) if affine else disk(radius, R, h)
            den = h * h + (x - xx) ** 2 + (y - yy) ** 2
            return first * h * h * radius / (pi * den**2)

        return dblquad(integrand, 0, S, -pi, pi, epsabs=3e-10, epsrel=3e-10)[0]

    for x, y in ((0.0, 0.0), (0.24, -0.18), (-0.24, 0.32), (R, 0.0), (0.93, 0.43)):
        rotation = (3 * x + 4 * y) / (5 * hypot(x, y)) if x or y else 0
        expected = original(x, y, R, S, True)
        assert (
            abs(expected - rotation * twice(hypot(x, y), R, S, h, dipole=True)) < 2e-9
        )
        P, W, material = a.affine_control(x, y, 0.1)
        if hypot(x, y) <= R:
            c = a.affine_control(0, 0, 0.1)[0]
            fresh = material * (
                disk(hypot(x, y), S, h)
                + a.rw * c * (original(x, y, R, S, False) + 0.1 * expected)
            )
            assert abs(P - fresh) < 2e-9 and 0 < material <= a.rp
        print("affine unit drive P / W / paper fraction", x, y, P, W, material / a.rp)

    # A normal pinhole camera inside the gap, unit chart magnification.
    bounds = (-0.2, 0.4, 0.1, 0.3)
    xl, xr, yl, yr = bounds
    Pmid = a.affine_control((xl + xr) / 2, (yl + yr) / 2, 0.1)[0]
    clip = (xr - xl) * (yr - yl) * Pmid
    ref = dblquad(lambda y, x: a.affine_control(x, y, 0.1)[0], xl, xr, yl, yr)[0]
    assert abs(ref - clip) < 1e-14
    print("affine hidden paper clip", clip)

    # Compare only this named two-flight sub-contribution with the original
    # rectangular pair. The reference integrates the actual wall view at each
    # paper point. Neither calculation represents the remaining equilibrium.
    for w0 in (o, (o[0] + F(3, 4), o[1]), (g.P[0][0], g.P[1][0])):
        wx, wy = map(float, w0)
        xs = sorted({*map(float, g.P[0]), wx})
        ys = sorted({*map(float, g.P[1]), wy})

        def row(y, x, wx=wx, wy=wy):
            return (
                g.wall_to_paper(x, y)
                * h
                * h
                / (pi * (h * h + (x - wx) ** 2 + (y - wy) ** 2) ** 2)
            )

        full = sum(
            dblquad(row, xl, xr, yl, yr, epsabs=2e-11)[0]
            for xl, xr in pairwise(xs)
            for yl, yr in pairwise(ys)
        )
        exact = twice(hypot(wx - float(o[0]), wy - float(o[1])), S, R, h)
        print(
            "true rectangular two-flight reference / circular contribution / ratio",
            full,
            exact,
            exact / full,
            flush=True,
        )

    def call():
        return twice(0.417, R, S, h)

    times = []
    for _ in range(501):
        start = perf_counter_ns()
        call()
        times.append(perf_counter_ns() - start)
    tracemalloc.start()
    call()
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("two-flight median us / traced B", median(times) / 1000, peak)
    print(
        "true rectangular scene two-flight sub-contribution at paper-axis projection",
        a.rp * a.rw * twice(0, S, R, h),
        flush=True,
    )


if __name__ == "__main__":
    verify()
