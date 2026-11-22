"""Native transverse dipole return from a disk through an arbitrary simple polygon."""

from itertools import pairwise

import mpmath as mp

from .disk_return_moments import val
from .rectangle_lamp_program import rectangle


def log_difference(lo, hi, pole):
    return mp.log((hi - pole) / (lo - pole))


class Quartic:
    """Real edge integral on sqrt((t²+A)²+b²), one origin at tangent zero."""

    def __init__(self, A, b):
        self.A, self.b = A, b
        self.C = mp.hypot(A, b)
        self.alpha = 1 / mp.mpc(A, b)
        self.origin = self.radial_parameter(0)

    def radial_parameter(self, t):
        v = t * t + self.A
        root = mp.hypot(v, self.b)
        return self.b / (root - v) if v < 0 else (v + root) / self.b

    def endpoint(self, t, poles):
        if not t:
            return 0, 0, [0] * len(poles)
        l = 1 / t**2
        args = (l, l + self.alpha, l + self.alpha.conjugate())
        even = mp.sign(t) * mp.elliprf(*args).real / self.C
        s = self.radial_parameter(t)
        odd = mp.log(s / self.origin) / 2
        pole_values = []
        for z in poles:
            # Split 1/(t-z) into even and odd parts. On the odd part use
            # du/Delta = ds/s. On the even part invert t² for Carlson R_J.
            k = -1 / (z * z)
            ez = k * (even - mp.sign(t) * k * mp.elliprj(*args, l + k) / (3 * self.C))
            C0 = self.A + z * z
            root = mp.sqrt(C0**2 + self.b**2)
            s1, s2 = (C0 + root) / self.b, (C0 - root) / self.b
            oz = (
                log_difference(self.origin, s, s1) - log_difference(self.origin, s, s2)
            ) / (2 * root)
            pole_values.append(z * ez + oz)
        return even, odd, pole_values


def edge(lo, hi, d, parallel, normal, R, h):
    a, b = R * R - h * h, 2 * R * h
    e = mp.hypot(h, d - normal)
    # Generic simple poles. If the source axis lies on an edge or two pole
    # pairs coincide, the decomposed terms require a confluent primitive.
    if not d or (parallel == 0 and e == abs(d)):
        raise ValueError("Edge-axis or confluent geometry needs its limiting primitive")
    poles = (1j * abs(d), mp.mpc(parallel, e))
    all_poles = (poles[0], poles[0].conjugate(), poles[1], poles[1].conjugate())
    q = Quartic(d * d - a, b)
    e0, o0, p0 = q.endpoint(lo, poles)
    e1, o1, p1 = q.endpoint(hi, poles)
    # Polynomial part of t P(u)/(u D) equals t + 2*parallel.
    algebraic = (o1 - o0) + 2 * parallel * (e1 - e0)
    rational = 0
    for i, z in enumerate(poles):
        u = z * z + d * d
        P = (u - a) ** 2 + R * R * (u - a) + 2 * (h * R) ** 2
        weight = z / mp.fprod(z - p for p in all_poles if p != z)
        rational += 2 * (weight * (u + h * h) * log_difference(lo, hi, z)).real
        algebraic += 2 * (weight * P * (p1[i] - p0[i])).real
    return (rational - algebraic) / 2


def transverse(vertices, axis, receiver, radius, gap):
    """Geometric returned component for a unit disk ramp orthogonal to receiver displacement.

    Vertices are counterclockwise; a clockwise inner loop contributes with the
    opposite sign. All coordinates and the radius use the common plane chart.
    """
    R, h = val(radius), val(gap)
    o = mp.mpc(*map(val, axis))
    points = tuple(mp.mpc(*map(val, x)) - o for x in vertices)
    p = mp.mpc(*map(val, receiver)) - o
    if not p:
        raise ValueError(
            "The coincident receiver does not select a transverse direction"
        )
    total = 0
    for start, end in pairwise((*points, points[0])):
        direction = (end - start) / abs(end - start)
        tangent = start * direction.conjugate()
        # Outward normal is -i times the positive tangent.
        source = p * direction.conjugate()
        total += edge(
            tangent.real,
            tangent.real + abs(end - start),
            -tangent.imag,
            source.real,
            -source.imag,
            R,
            h,
        )
    return h * h * total / (2 * mp.pi * abs(p) * R)


def verify():
    import tracemalloc
    from fractions import Fraction as F
    from math import hypot, pi
    from statistics import median
    from time import perf_counter_ns

    from scipy.integrate import dblquad

    from .native_disk_pair import disk
    from .native_wall_quadratic import Pair
    from .studio_lamp_certificate import scene

    g = Pair.compile(scene())
    bounds = g.P
    pg = rectangle(bounds)
    axis, R = (F(-1, 4), F(137, 50)), F(3, 5)
    assert all(a <= v - R < v + R <= b for (a, b), v in zip(g.W, axis))
    positions = ((F(-3, 10), F(13, 5)), (F(1, 2), F(2)), (F(-3, 4), F(1)))
    h, rad = float(g.gap), float(R)
    ox, oy = map(float, axis)
    mp.mp.dps = 35
    for pos in positions:
        result = transverse(pg, axis, pos, R, g.gap)
        px, py = map(float, pos)
        rx, ry = px - ox, py - oy
        norm = hypot(rx, ry)

        def integrand(y, x, px=px, py=py, rx=rx, ry=ry, norm=norm):
            xx, yy = x - ox, y - oy
            u = xx * xx + yy * yy
            v = disk(hypot(xx, yy), rad, h)
            b = (
                2
                * rad**2
                / (u + rad**2 + h * h + hypot(u + h * h - rad**2, 2 * h * rad))
            )
            return (
                h
                * h
                * v
                * b
                * (rx * yy - ry * xx)
                / (pi * norm * rad * (h * h + (x - px) ** 2 + (y - py) ** 2) ** 2)
            )

        ref = dblquad(
            integrand,
            *map(float, bounds[0]),
            *map(float, bounds[1]),
            epsabs=2e-12,
            epsrel=2e-12,
        )[0]
        print(
            "native transverse disk contrast / physical area check",
            pos,
            mp.nstr(result, 17),
            ref,
            flush=True,
        )
        assert abs(float(result) - ref) < 2e-12

    times = []
    for _ in range(3):
        start = perf_counter_ns()
        transverse(pg, axis, positions[0], R, g.gap)
        times.append(perf_counter_ns() - start)
    tracemalloc.start()
    transverse(pg, axis, positions[0], R, g.gap)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("polygon endpoints median ms / peak traced bytes", median(times) / 1e6, peak)


if __name__ == "__main__":
    verify()
