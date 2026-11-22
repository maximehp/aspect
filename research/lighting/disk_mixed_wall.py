"""A reciprocal wall accepting either selected direction, driven by the actual lamp."""

from fractions import Fraction as Fr
from functools import cache
from itertools import product
from time import perf_counter

import mpmath as mp
import sympy as sp

from .disk_return_moments import (
    centre,
    flux,
    footprint,
    lamp_angle,
    moments,
    radius,
    val,
)
from .native_lamp_edges import height, lamp
from .shuttered_artwork import P, W, h, rho_p, rho_w
from .studio_lamp_certificate import PlateInputs
from .window_weighted_exchange import t, tent_segments

nominal = PlateInputs(centre, radius, P, W, h, rho_p, rho_w, lamp, height, Fr(30))


@cache
def shape(scene):
    bounds = tuple(
        tuple(sp.Rational(q) - sp.Rational(o) for q in ends)
        for o, ends in zip(scene.center, scene.paper)
    )
    level = 1
    while max(abs(q) for axis in bounds for q in axis) > 2 ** (level - 1) * scene.gap:
        level += 1
    return bounds, tuple(sp.Rational(scene.gap) * 2**j for j in range(level + 1))


def patches(scene=nominal):
    bounds, radii = shape(scene)
    for j, R in enumerate(radii):
        for seg1, seg2 in product(*(tent_segments(0, R, e) for e in bounds)):
            segments = (seg1, seg2)
            yield (
                tuple((lo, hi) for lo, hi, _ in segments),
                tuple(
                    (sp.Rational(poly.subs(t, 0)), poly.diff(t))
                    for _, _, poly in segments
                ),
                sp.Rational(1, 16**j),
            )


def profile(x, y, scene=nominal):
    _, radii = shape(scene)
    return sum(
        mp.mpf(16) ** (-j) * max(0, 1 - abs(x) / val(R)) * max(0, 1 - abs(y) / val(R))
        for j, R in enumerate(radii)
    )


def norm_sq(scene=nominal):
    bounds, radii = shape(scene)

    def pair(a, b, interval):
        value = 0
        for l, u, f in tent_segments(0, a, interval):
            for lo, hi, g in tent_segments(0, b, interval):
                start, end = max(lo, l), min(hi, u)
                if start < end:
                    anti = sp.Poly(f * g, t).integrate().as_expr()
                    value += anti.subs(t, end) - anti.subs(t, start)
        return value

    return sum(
        sp.prod(pair(a, b, interval) for interval in bounds) / 16 ** (i + j)
        for i, a in enumerate(radii)
        for j, b in enumerate(radii)
    )


def passivity(scene=nominal):
    _, radii = shape(scene)
    # Prove the transmission lies between zero and one on every dyadic square annulus.
    rr = sp.Rational(scene.radius) / scene.gap
    beta_cap = (
        scene.paper_gain
        * scene.wall_gain
        * sp.Rational(1, 48)
        * (sp.Rational(16, 21)) ** 2
    )
    for j in range(len(radii) - 1):
        lo = 0 if j == 0 else sp.Integer(2) ** (j - 1)
        hi = sp.Integer(2) ** j
        g_lower = sp.Rational(1, 64 * 16**j)
        g_upper = sp.Rational(16, 15 * 16**j)
        z_upper = rr**2 / (1 + max(0, lo - rr) ** 2) ** 2
        assert beta_cap * z_upper < g_lower
        assert g_upper * (1 + (sp.Rational(71, 50) * hi + rr) ** 2) ** 2 <= 16
    mag = scene.height / (scene.height - scene.gap)
    assert scene.center[0] + scene.radius < scene.light[0] + mag * (
        scene.paper[0][0] - scene.light[0]
    )


def disk_weighted(pieces, scene=nominal):
    H, R = val(scene.gap), val(scene.radius)
    A, B = H * H - R * R, 2 * H * R

    @cache
    def straight(d, t):
        if not t:
            return mp.mpf(0)
        if t < 0:
            return -straight(d, -t)
        c = mp.mpc(d * d + A, B)
        b = 1 / c
        T = 1 / t**2
        Y = mp.sqrt(T) * abs(T + b)
        args = (T, T + b, T + b.conjugate())
        i0 = 2 * mp.elliprf(*args)
        i1 = 2 * mp.elliprj(*args, T) / 3
        delta = abs(c) * (2 * i0 + 2 * b.real * i1 + 2 * Y / T**2).real / 6
        return (d * d * t + t**3 / 3 - delta) / 4

    @cache
    def scalar_flux(d, t):
        return flux(d, t, scene.gap, scene.radius)[0]

    @cache
    def cross(d, t):
        u = d * d + t * t
        z = u + A
        return (u * u - z * mp.hypot(z, B) - B * B * mp.asinh(z / B)) / 16

    total = 0
    for box, factors, weight in pieces:
        (a, b), (e, f) = [tuple(map(val, row)) for row in factors]
        xb, yb = [tuple(map(val, row)) for row in box]
        s0 = sx = sy = sxy = 0
        for i, j in product(range(2), repeat=2):
            X, Y = xb[i], yb[j]
            sign = (-1) ** (i + j)
            s0 += sign * (scalar_flux(X, Y) + scalar_flux(Y, X))
            sx += sign * straight(X, Y)
            sy += sign * straight(Y, X)
            sxy += sign * cross(X, Y)
        total += val(weight) * (a * e * s0 + b * e * sx + a * f * sy + b * f * sxy)
    return total


def native_crossing(X, Y, pieces, scene=nominal):
    """Ordinary wall irradiation from the entire finite paper carrying g."""
    H = val(scene.gap)
    total = 0
    for box, factors, weight in pieces:
        (a, b), (c, d) = [tuple(map(val, row)) for row in factors]
        a, c = a + b * X, c + d * Y
        for i, j in product(range(2), repeat=2):
            U, V = val(box[0][i]) - X, val(box[1][j]) - Y
            ru, rv = mp.hypot(H, U), mp.hypot(H, V)
            Av, Au = mp.atan(V / ru) / ru, mp.atan(U / rv) / rv
            total += (
                val(weight)
                * (-1) ** (i + j)
                * (
                    a * c * (U * Av + V * Au)
                    - H**2
                    * (b * c * Av + a * d * Au + b * d * mp.log(H**2 + U**2 + V**2) / 2)
                )
            )
    return total / (2 * mp.pi)


def prepare(scene=nominal):
    passivity(scene)
    pieces = tuple(patches(scene))
    norm = val(norm_sq(scene))
    zg = disk_weighted(pieces, scene)
    q = val(scene.paper_gain * scene.wall_gain)
    rate = 1 / (16 * mp.pi * val(scene.gap) ** 2)
    beta = q * rate * norm / (1 + q * rate * zg)
    ag = norm - beta * zg
    B = mp.pi * val(scene.radius) ** 2
    response = q * rate / (1 - q * rate * (zg - rate * B * ag))
    return pieces, norm, zg, rate, beta, ag, response


def resolved(
    prepared,
    paper_point,
    wall_point,
    intercept,
    strength=30,
    scene=nominal,
    source_angle=None,
    visible=True,
    amplitude=None,
    added_wall=0,
):
    pieces, _, _, rate, beta, ag, response = prepared
    strength = val(strength)
    if amplitude is None:
        omega = (
            lamp_angle(scene.center, scene.radius, scene.light, scene.height)
            if source_angle is None
            else source_angle
        )
        amplitude = response * strength * omega
    A = amplitude
    H = val(scene.gap)
    X, Y = (val(v) - val(o) for v, o in zip(paper_point, scene.center))
    W = tuple(val(v) - val(o) for v, o in zip(wall_point, scene.center))
    p = tuple(val(v) - val(o) for v, o in zip(intercept, scene.center))
    if sum(z * z for z in W) > val(scene.radius) ** 2:
        return A * profile(X, Y, scene), mp.mpf(0)
    in_paper = all(
        val(l) <= val(z) <= val(u) for z, (l, u) in zip(intercept, scene.paper)
    )
    lobe = 0
    if in_paper:
        a = profile(*p, scene) - beta * footprint(
            intercept, scene.center, scene.gap, scene.radius
        )
        K = H**2 / (mp.pi * (H**2 + sum((i - j) ** 2 for i, j in zip(W, p))) ** 2)
        lobe = rate * a / K
    lum = (
        strength
        * val(scene.height)
        / (
            val(scene.height) ** 2
            + sum((val(v) - val(l)) ** 2 for v, l in zip(wall_point, scene.light))
        )
        ** mp.mpf("1.5")
    )
    wall = val(scene.wall_gain) * (
        lobe
        * (int(visible) * lum + A * native_crossing(*W, pieces, scene) + added_wall)
        + (1 - lobe) * rate * A * ag
    )
    return A * profile(X, Y, scene), wall


def verify():
    with mp.workdps(40):
        t0 = perf_counter()
        prepared = prepare()
        pieces, norm, zg, rate, beta, _ag, response = prepared
        t1 = perf_counter()
        q = val(rho_p * rho_w)
        _, z2 = moments(P)
        B = mp.pi * val(radius) ** 2
        gram = mp.matrix(
            [
                [norm - 2 * beta * zg + beta**2 * z2, zg - beta * z2],
                [zg - beta * z2, z2],
            ]
        )
        C = q * mp.matrix([[-(rate**2) * B, rate], [rate, 0]])
        fresh = mp.lu_solve(
            mp.eye(2) - C * gram, mp.matrix([q * rate * 30 * lamp_angle(), 0])
        )
        amplitude = 30 * lamp_angle() * response
        assert max(
            abs(fresh[0] - amplitude), abs(fresh[1] - beta * amplitude)
        ) < mp.mpf("1e-35")
        print(
            "geometry and all-order response sec",
            t1 - t0,
            "individual bilinear regions",
            len(pieces),
            "beta",
            mp.nstr(beta, 12),
            "driven amplitude",
            mp.nstr(amplitude, 15),
            "weighted disk moment",
            mp.nstr(zg, 17),
            flush=True,
        )
        for p in (centre, (sp.Rational(1, 4), sp.Rational(97, 50))):
            paper, wall = resolved(prepared, p, centre, p)
            print(
                "paper point and wall toward point",
                p,
                mp.nstr(paper, 16),
                mp.nstr(wall, 16),
            )
        print(
            "scattered wall when the outgoing direction misses the paper",
            mp.nstr(resolved(prepared, centre, centre, (3, 3))[1], 16),
            flush=True,
        )
        # Independent solver derives two coefficients for any supplied moments.
        N, Z, Qb, R, V = sp.symbols("N Z q r V", positive=True)
        b = Qb * R * N / (1 + Qb * R * Z)
        mass = N - b * Z
        gain = Qb * R / (1 - Qb * R * (Z - R * V * mass))
        assert sp.cancel(b - Qb * R * mass) == 0
        assert sp.cancel(gain - Qb * R * (1 + gain * (Z - R * V * mass))) == 0
    return prepared


if __name__ == "__main__":
    verify()
