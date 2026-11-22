"""Direct return of a finite ordinary annulus illuminated by the mixed-wall disk."""

from fractions import Fraction as Fr

import mpmath as mp

from .disk_mixed_wall import (
    centre,
    footprint,
    lamp_angle,
    native_crossing,
    prepare,
    profile,
)
from .disk_return_moments import radius, val
from .shuttered_artwork import P, W, h, rho_w


def z(t, R, H):
    a = t + H * H - R * R
    d = mp.hypot(a, 2 * H * R)
    return 2 * H**2 * R**2 / (d * (d + a))


def primitive(t, R, H, power):
    A, B = H * H - R * R, 2 * H * R
    value = (t - mp.hypot(t + A, B)) / 2
    if power == 2:
        value -= B * mp.atan((t + A) / B) / 4
    return value


def two_double_poles(num, deriv, r, s, lo, hi):
    total = 0
    for p, q in ((r, s), (s, r)):
        double = num(p) / (p - q) ** 2
        simple = deriv(p) / (p - q) ** 2 - 2 * num(p) / (p - q) ** 3
        total += double * (1 / (lo - p) - 1 / (hi - p)) + simple * (
            mp.log(hi - p) - mp.log(lo - p)
        )
    return total.real


def return_field(w, R, H, lo, hi, angular_dot=0):
    """Area integral of z(|p|^2)K_H(p-w) over lo<=|p|^2<=hi, for 0<=w<=R."""
    A, B = H * H - R * R, 2 * H * R
    if w == 0:

        def rational_coord(t):
            return (t + A + mp.hypot(t + A, B)) / B

        root = mp.sqrt(R**4 + B * B)
        return (
            2
            * H
            * H
            / B
            * two_double_poles(
                lambda _: 1,
                lambda _: 0,
                (-R * R + root) / B,
                (-R * R - root) / B,
                rational_coord(lo),
                rational_coord(hi),
            )
        )
    linear = 1 + 2 * angular_dot
    constant = H * H + w * w
    direct = z(w * w, mp.sqrt(hi), H) - z(w * w, mp.sqrt(lo), H)
    if angular_dot:
        base = H * H - w * w
        b2 = 4 * H**2 * w * w

        def harmonic(t):
            return -(1 + base * (t + base) / b2) / mp.sqrt((t + base) ** 2 + b2)

        direct += H * H * 2 * angular_dot * (harmonic(hi) - harmonic(lo))
    if w == R:
        r = mp.mpc(-A, B)
        correction = two_double_poles(
            lambda t: (t + A) * (linear * t + constant),
            lambda t: 2 * linear * t + constant + linear * A,
            r,
            r.conjugate(),
            lo,
            hi,
        )
    else:
        d = mp.mpc(-A, B)
        v = mp.mpc(w * w - H * H, 2 * H * w)
        points = (d.conjugate(), v, v.conjugate())
        shifts = tuple(1 / (d - r) for r in points)
        scale = mp.fprod(mp.sqrt(d - r) for r in points)
        residue = (v + A) * (linear * v + constant) / (v - v.conjugate())
        nums = (residue, residue.conjugate())
        const = linear + sum(a * p for a, p in zip(nums, shifts[1:]))

        def elliptic(t):
            u = 1 / (t - d)
            args = tuple(u + p for p in shifts)
            third = sum(
                a * p**2 * mp.elliprj(*args, u + p) for a, p in zip(nums, shifts[1:])
            )
            return 2 / scale * (const * mp.elliprf(*args) - third / 3)

        correction = (elliptic(hi) - elliptic(lo)).real
    return (direct - H * H * correction) / 2


def affine_sector_radial(y, R, H):
    # Integral of r^2 z(r^2) over [0,y].
    if not y:
        return mp.mpf(0)
    A = H * H - R * R
    c = mp.mpc(A, 2 * H * R)
    b = 1 / c
    T = 1 / y**2
    args = (T, T + b, T + b.conjugate())
    Y = mp.sqrt(T) * abs(T + b)
    i0 = 2 * mp.elliprf(*args)
    i1 = 2 * mp.elliprj(*args, T) / 3
    i2 = (2 * Y / T**2 - i0 - 4 * b.real * i1) / (3 * abs(b) ** 2)
    return (y**3 / 6 - (i2 + A * i1) / (4 * abs(c))).real


def verify():
    with mp.workdps(45):
        old = prepare()
        # Freeze the old optical law and its driven scalar before selecting any dimensions below.
        pieces, _, _, rate, beta, ag, response = old
        H, R = val(Fr(1, 100)), val(radius)
        inner, outer = val(Fr(11, 20)), val(Fr(7, 10))
        lo, hi = inner**2, outer**2
        f = H / val(h)
        bound = mp.sqrt(
            sum(
                max(abs(val(z) - val(o)) for z in ends) ** 2
                for o, ends in zip(centre, P)
            )
        )
        assert inner > (1 - f) * R + f * bound
        assert all(
            val(a) < val(o) - outer < val(o) + outer < val(b)
            for o, (a, b) in zip(centre, W)
        )
        # The actual point-lamp ray at the annulus plane still lies in its central hole.
        from .native_lamp_edges import height, lamp

        near_lamp = H / val(height)
        assert (1 - near_lamp) * R + near_lamp * mp.sqrt(
            sum((val(i) - val(j)) ** 2 for i, j in zip(lamp, centre))
        ) < inner
        G = mp.pi * (primitive(hi, R, H, 2) - primitive(lo, R, H, 2))
        probe = (lo + hi) / 2
        # A radial/angular clip on the annulus, evaluated using the same continuous field.
        sector = (mp.pi / 3, mp.pi * 3 / 4)
        region = (
            (sector[1] - sector[0])
            * (primitive(probe, R, H, 1) - primitive(lo, R, H, 1))
            / 2
        )
        original = response * 30 * lamp_angle()
        # Independently prescribe an affine material in both chart coordinates.
        dx, dy = 3 / (14 * outer), 4 / (14 * outer)
        assert mp.mpf("0.7") * (1 + outer * mp.hypot(dx, dy)) < 1
        angular = dx * (mp.sin(sector[1]) - mp.sin(sector[0])) + dy * (
            mp.cos(sector[0]) - mp.cos(sector[1])
        )
        textured_clip = region + angular * (
            affine_sector_radial(mp.sqrt(probe), R, H)
            - affine_sector_radial(inner, R, H)
        )
        ref_clip = mp.quad(
            lambda r: z(r * r, R, H) * r * ((sector[1] - sector[0]) + r * angular),
            [inner, mp.sqrt(probe)],
        )
        assert abs(textured_clip - ref_clip) < mp.mpf("1e-36")
        # The full circular moment has zero contribution from either linear term.
        # Its amplitude and old paper therefore survive this independent edit.

        for k in (mp.mpf("0.70"), mp.mpf("0.35")):
            gain = response * k * val(rho_w) * rate * ag * G
            settled = original / (1 - gain)
            out = k * val(rho_w) * rate * ag * settled
            # Solve the independent simultaneous response for old and new amplitudes.
            ref = mp.lu_solve(
                mp.matrix([[1, -response * G], [-k * val(rho_w) * rate * ag, 1]]),
                mp.matrix([original, 0]),
            )
            assert max(abs(ref[0] - settled), abs(ref[1] - out)) < mp.mpf("1e-40")
            print(
                "gain",
                k,
                "returned fraction",
                mp.nstr(gain, 13),
                "hidden paper centre change",
                mp.nstr((settled - original) * profile(0, 0), 15),
                "new field/sector",
                mp.nstr(out * z(probe, R, H), 15),
                mp.nstr(out * region, 15),
                flush=True,
            )
            print(
                "textured sector integral", mp.nstr(out * textured_clip, 17), flush=True
            )
            for w in (mp.mpf(0), R / 2, R):
                Y = return_field(w, R, H, lo, hi)
                physical = mp.quad(
                    lambda t, w=w: (
                        z(t, R, H)
                        * H**2
                        * (t + H**2 + w**2)
                        / ((t + H**2 - w**2) ** 2 + 4 * H**2 * w**2) ** mp.mpf("1.5")
                    ),
                    [lo, hi],
                )
                assert abs(Y - physical) < mp.mpf("1e-37")
                modulated = return_field(w, R, H, lo, hi, dx * w)
                reverse = return_field(w, R, H, lo, hi, -dx * w)
                fresh = mp.quad(
                    lambda t, w=w: (
                        z(t, R, H)
                        * H**2
                        * (t + H**2 + w**2 + 2 * dx * w * t)
                        / ((t + H**2 - w**2) ** 2 + 4 * H**2 * w**2) ** mp.mpf("1.5")
                    ),
                    [lo, hi],
                )
                assert max(
                    abs(modulated - fresh), abs((reverse + modulated) / 2 - Y)
                ) < mp.mpf("1e-36")
                if w:
                    assert modulated > Y > reverse
                    print(
                        "old wall incoming change from the angular texture",
                        mp.nstr(out * (modulated - Y), 14),
                    )

                # Direction at the physical wall toward the paper centre.
                disk_c = footprint(centre)
                bare = val(h) ** 2 / (mp.pi * (val(h) ** 2 + w**2) ** 2)
                l = rate * (profile(0, 0) - beta * disk_c) / bare
                wp = (val(centre[0]) + w, val(centre[1]))
                lamp_drive = (
                    30
                    * val(height)
                    / (
                        val(height) ** 2
                        + sum((v - val(a)) ** 2 for v, a in zip(wp, lamp))
                    )
                    ** mp.mpf("1.5")
                )
                radiance = val(rho_w) * (
                    l * (lamp_drive + settled * native_crossing(w, 0, pieces) + out * Y)
                    + (1 - l) * rate * settled * ag
                )
                print(
                    "wall radius, annulus irradiance and full old wall",
                    mp.nstr(w, 6),
                    mp.nstr(out * Y, 13),
                    mp.nstr(radiance, 16),
                    flush=True,
                )


if __name__ == "__main__":
    verify()
