"""A finite native plane with continuous two-dimensional nonlocal return and a polynomial resolvent."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from functools import cache
from math import comb, factorial, pi

import mpmath as mp
import numpy as np

from .disk_return_moments import val
from .native_paper_umbra import area, inside
from .ordinary_bulb_wall_patch import density
from .polynomial_native_projection import polynomial_area
from .polynomial_wall_carrier import Native, State, distance_boxes
from .quadratic_polygon_exchange import RING, rational
from .radial_hidden_paper import meet


@cache
def shifted(m, j):
    return Fr((2 * j + 1) * factorial(m) ** 2, factorial(m - j) * factorial(m + j + 1))


def legendre(z, n):
    pol = [1]
    if n:
        pol.append(z)
    for i in range(2, n + 1):
        pol.append(((2 * i - 1) * z * pol[-1] - (i - 1) * pol[-2]) / i)
    return pol


def coefficients(poly):
    result = {}
    for (i, j), a in poly.to_dict().items():
        i, j = int(i), int(j)
        for k in range(i + 1):
            for l in range(j + 1):
                key = k, l
                result[key] = result.get(key, 0) + a * rational(
                    shifted(i, k) * shifted(j, l) * (-1) ** (j + l)
                )
    return {k: a for k, a in result.items() if a}


def reconstruct(modes):
    if not modes:
        return RING.constant(0)
    x, y = RING.gens()
    X = legendre(2 * x - 1, max(k for k, l in modes))
    Y = legendre(2 * y + 1, max(l for k, l in modes))
    return sum((a * X[k] * Y[l] for (k, l), a in modes.items()), RING.constant(0))


def recovered_modes(modes, c, gain):
    values = legendre(c, max((max(k) for k in modes), default=0))
    return {
        key: a / rational(1 - gain * values[key[0]] * values[key[1]])
        for key, a in modes.items()
    }


def resolve(poly, c, gain):
    return reconstruct(recovered_modes(coefficients(poly), c, gain))


def global_port(region):
    """The reserved lamp footprint now illuminates the full paper and the future matte face."""
    c = region.pair.coatings[1]
    P = c.geom.P
    h = c.geom.gap
    Q = max(distance_boxes(region.U, v, h, True) for v in (P, region.D))
    far = sum(max(l - x, 0, x - r) ** 2 for (l, r), x in zip(region.U, c.bulb.position))
    # Upper and lower physical kernel bounds have the same factor 1/pi.
    C = float(
        Fr(7, 8)
        * (h * h / Q**2)
        * h
        * h
        * (1 + far / region.H**2) ** 2
        / (area(P) + area(region.D))
    )
    weights = region.weights.copy()
    weights[2] *= C / region.C
    return replace(region, R=P, C=C, weights=weights)


def axis_moments(bounds, origin, scale, p, w, h, c, degree):
    """Clipped arcsine moments of the separable physical wall profile by rational primitives."""
    mid = (bounds[0] + bounds[1]) / 2
    half = (bounds[1] - bounds[0]) / 2
    m = mid + c * (p - mid)
    b2 = (1 - c * c) * (half**2 - (p - mid) ** 2)
    lo, hi = 2 * w - p - 6 * h, 2 * w - p + 6 * h
    if b2 < 0:
        raise ValueError("Native position is outside the physical chart")
    if not b2:
        if not lo <= m <= hi:
            return [0] * (degree + 1)
        s = val((m - origin) / scale)
        weight = 1 / (1 + val((w - (p + m) / 2) / h) ** 2) ** 2
        return [weight * s**i for i in range(degree + 1)]
    if (lo >= m and (lo - m) ** 2 >= b2) or (hi <= m and (hi - m) ** 2 >= b2):
        return [0] * (degree + 1)
    b = mp.sqrt(val(b2))

    def endpoint(v):
        if (v - m) ** 2 >= b2:
            return (
                (mp.mpf(1), mp.mpf(0), mp.mpf(0))
                if v > m
                else (-mp.mpf(1), mp.mpf(0), mp.pi)
            )
        x = val(v - m) / b
        return x, mp.sqrt(1 - x * x), mp.acos(x)

    cl, sl, al = endpoint(hi)
    cr, sr, ar = endpoint(lo)
    plain = [ar - al, sr - sl]
    for j in range(2, degree + 1):
        plain.append(
            (sr * cr ** (j - 1) - sl * cl ** (j - 1) + (j - 1) * plain[j - 2]) / j
        )
    s0, s1 = val((m - origin) / scale), b / val(scale)
    powers = [
        sum(comb(k, j) * s0 ** (k - j) * s1**j * plain[j] for j in range(k + 1))
        for k in range(degree + 1)
    ]
    width = val(2 * h / scale)
    pole = mp.mpc(val((2 * w - p - origin) / scale), width)
    r = (pole - s0) / s1

    def part(z, a, b):
        # tan(theta/2) <= 1 on this part; the nonreal roots avoid its contour.
        q = mp.sqrt((1 - z) / (1 + z))
        l, t = mp.tan(a / 2), mp.tan(b / 2)
        return -(mp.log((t - q) / (l - q)) - mp.log((t + q) / (l + q))) / (q * (1 + z))

    L = 0
    if al < mp.pi / 2:
        L += part(r, al, min(ar, mp.pi / 2))
    if ar > mp.pi / 2:
        L -= part(-r, mp.pi - ar, min(mp.pi / 2, mp.pi - al))
    E = ((sr / (cr - r) - sl / (cl - r)) + r * L) / ((1 - r * r) * s1 * s1)
    L /= s1
    difference = pole - pole.conjugate()
    result = []
    for k in range(degree + 1):
        result.append(
            2 * width**4 * (E / difference**2 - 2 * L / difference**3).real / mp.pi
        )
        E, L = L + pole * E, powers[k] + pole * L
    return result


def encode(poly):
    return tuple(
        (int(i), int(j), Fr(int(a.numerator), int(a.denominator)))
        for (i, j), a in poly.to_dict().items()
    )


def native_response(base, recovered, third_scale):
    old = base.paper
    unit = (1, pi, 1)
    G = np.array(
        [
            [
                polynomial_area(p * q, old.poly, old.frame) / (u * v)
                for q, v in zip(recovered, unit)
            ]
            for p, u in zip(old.fields, unit)
        ]
    )
    assert np.allclose(G, G.T, rtol=8e-15, atol=0)
    paper = replace(
        old,
        G=G,
        fields=recovered,
        third_scale=third_scale,
        v=np.array(
            [
                polynomial_area(q, old.poly, old.frame) / v
                for q, v in zip(recovered, unit)
            ]
        ),
    )
    solved = np.linalg.solve(
        np.eye(3) - base.alpha[:, None] * base.rp * G,
        np.column_stack(
            (base.actions, [0, 0, -base.rw * base.region.C], np.diag(base.alpha))
        ),
    )
    return replace(
        base,
        paper=paper,
        physical_paper=old,
        baseline=solved[:, :3],
        loss=solved[:, 3],
        response=solved[:, 4:],
    )


@dataclass(frozen=True)
class Rotation:
    base: Native
    frozen: Native
    cosine: object
    eta: object
    gain: object
    encoded: tuple

    @classmethod
    def compile(cls, r, source, channel=0, eta=Fr(1, 3), black=None):
        if not 0 <= eta <= Fr(1, 3):
            raise ValueError(
                "This coating certificate supports mixing gains up to one third"
            )
        base = Native.freeze(global_port(r), source, channel, black)
        t = Fr(1, 125)
        c = (1 - t * t) / (1 + t * t)
        cert = base.cert
        h, P = cert.h, cert.P
        halves = [(u - l) / 2 for l, u in P]
        assert 2 * (1 - c) * sum(s * s for s in halves) <= (3 * h / 5) ** 2
        pad = 3 * h + 3 * h / 10
        square = tuple((l - pad, u + pad) for l, u in P)
        g = r.pair.coatings[1].geom
        assert (
            meet(square, g.W) == square
            and not meet(square, r.U)
            and not meet(square, cert.patch_box)
            and (not black or not meet(square, black))
        )
        G0 = (area(P) + area(cert.D)) * Fr(5, 4)
        # Every participating q satisfies |w-q| <= 3 sqrt(2) h + 3h/10.
        k = h * h / (8 * (h * h + ((Fr(9, 2) + Fr(3, 10)) * h) ** 2) ** 2)
        assert base.a * G0 + base.b * base.beta <= k / 16
        assert eta * Fr(22, 7) / Fr(22, 15) ** 2 * Fr(7, 6) ** 4 <= Fr(15, 16)
        gain = eta * g.paper_rgb[channel] * g.wall_rgb[channel]
        old = base.paper
        recovered = tuple(resolve(p, c, gain) for p in old.fields)
        frozen = native_response(base, recovered, float(1 / (1 - gain)))
        encoded = tuple(encode(p) for p in recovered)
        return cls(base, frozen, c, eta, gain, encoded)

    def radial(self, w, p, T, encoded=None, units=(1, mp.pi, 1)):
        encoded = self.encoded if encoded is None else encoded
        f = self.frozen
        h = f.cert.h
        with mp.workdps(max(75, mp.mp.dps)):
            moments = [
                axis_moments(
                    b,
                    o,
                    s,
                    x,
                    y,
                    h,
                    self.cosine,
                    max(k[i] for row in encoded for k in row),
                )
                for i, (b, o, s, x, y) in enumerate(zip(f.cert.P, *f.paper.frame, p, w))
            ]
            if not any(moments[0]) or not any(moments[1]):
                return 0.0
            value = sum(
                float(t)
                / unit
                * sum(val(v) * moments[0][i] * moments[1][j] for i, j, v in row)
                for t, unit, row in zip(T, units, encoded)
            )
            norm = (val(h) * (mp.atan(3) + mp.mpf(3) / 10)) ** 2
            return float(val(self.eta) * f.rw * f.rp * value / norm / density(w, p, h))

    def settle(self, mount, rates, gain, emission):
        s = mount.settle(rates, gain, emission)
        return Field(s.mount, s.rates, s.gain, s.emission, s.T, s.mass, self)


@dataclass(frozen=True)
class Field(State):
    rotation: Rotation

    def wall(self, w, p):
        v = super().wall(w, p)
        f = self.mount.native
        if p is None:
            p = tuple(
                x + (z - x) / f.region.magnify
                for x, z in zip(f.region.pair.coatings[1].bulb.position, w)
            )
        if inside(f.cert.P, p):
            v += self.rotation.radial(w, p, self.T)
        return v


def direct_polynomial(poly, c):
    """Independent conditional azimuthal average in the native coordinates."""
    x, y = RING.gens()

    def powers(v, center, var, n):
        m = rational(c) * v + rational((1 - c) * center)
        b = rational(1 - c * c) * var
        return [
            sum(
                rational(Fr(comb(i, 2 * k) * comb(2 * k, k), 4**k))
                * m ** (i - 2 * k)
                * b**k
                for k in range(i // 2 + 1)
            )
            for i in range(n + 1)
        ]

    d = poly.to_dict()
    X = powers(x, Fr(1, 2), x * (1 - x), max(int(i) for i, j in d))
    Y = powers(y, Fr(-1, 2), -y * (1 + y), max(int(j) for i, j in d))
    return sum(v * X[int(i)] * Y[int(j)] for (i, j), v in d.items())


def verify():
    import resource

    from flint import ctx
    from scipy.special import roots_legendre

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .ordinary_bulb_wall_patch import solid
    from .radial_hidden_paper import mids

    with mp.workdps(65), ctx.workprec(325):
        S, _, r, poly = fixture_geometry()
        rot, prep = timed(Rotation.compile, r, S)
        f = rot.frozen
        for phi, g in zip(f.paper.fields, rot.base.paper.fields):
            assert phi - rational(rot.gain) * direct_polynomial(phi, rot.cosine) == g
        print(
            "gain, prepare ms, coefficient counts, max rational bits",
            float(rot.gain),
            prep,
            [len(p) for p in rot.encoded],
            max(
                max(abs(c.numerator).bit_length(), c.denominator.bit_length())
                for row in rot.encoded
                for _, _, c in row
            ),
            flush=True,
        )
        mount, install = timed(f.install, poly)
        q = mids(r.R)
        c = r.pair.coatings[1]

        def at(u, v):
            return tuple(
                z + c.d * (Fr(u) * i + Fr(v) * j) for z, i, j in zip(c.o, c.u, c.v)
            )

        crop = tuple(
            at(u, v)
            for u, v in (
                ("-.6", "-.8"),
                (".6", "-.67"),
                (".3", "-.15"),
                ("-.4", "-.24"),
            )
        )
        (pv, _), pt = timed(f.paper.camera, crop)
        (nv, vn), nt = timed(mount.face.camera, crop)
        po, _ = f.paper.camera(crop, True)
        no, vo = mount.face.camera(crop, True)
        assert np.allclose(pv, po, rtol=3e-9, atol=0)
        omega = float(solid(crop, c.bulb.position, r.H))
        old = rot.base.install(poly)
        for rates, gain, e in (
            ((30.0, 9.0, 0.0), 0.73, 0.0),
            ((10.0, 0.0, 15.0), 0.42, 0.01),
            ((0.0, 0.0, 30.0), 0.6, 0.0),
        ):
            s = rot.settle(mount, rates, gain, e)
            bare = old.settle(rates, gain, e)
            force = f.actions @ rates
            force[2] -= (
                f.rw * r.C * (mount.omega * (rates[0] + rates[2])) * (f.region.C / r.C)
            )
            G = np.vstack((f.rp * f.paper.G, gain * mount.face.G))
            Y = np.hstack((np.eye(3), np.eye(3)))
            direct = np.linalg.solve(
                np.eye(6) - (G * f.alpha) @ Y,
                G @ force + np.r_[np.zeros(3), e * mount.face.v],
            )
            T = force + f.alpha * (Y @ direct)
            assert np.allclose(T, s.T, rtol=3e-14, atol=0)
            ind = f.rw * ((f.rp * pv + gain * nv) @ s.T + e * vn)
            check = f.rw * ((f.rp * po + gain * no) @ T + e * vo)
            assert np.isclose(ind, check, rtol=3e-9, atol=0)
            print(
                "rates, native before/after, native corners, macro wall, camera/indirect",
                rates,
                bare.point(q),
                s.point(q),
                [s.point(x) for x in f.paper.poly],
                s.wall(at("0", "-.5"), q),
                f.rw * (rates[0] + rates[1]) * omega + ind,
                ind,
                flush=True,
            )
        s = rot.settle(mount, (30.0, 9.0, 0.0), 0.73, 0.0)
        knots, weights = roots_legendre(40)
        fft = lambda row, xy: sum(float(a) * xy[0] ** i * xy[1] ** j for i, j, a in row)
        h = f.cert.h
        quarter = tuple((l + 3 * u) / 4 for l, u in f.cert.P)
        for p, offset in (
            (quarter, (0, 0)),
            (quarter, (Fr("3.02"), Fr("-2.98"))),
            (f.paper.poly[0], (Fr("-.1"), Fr(".2"))),
            ((f.cert.P[0][0], quarter[1]), (Fr("3.15"), Fr("-.9"))),
            (quarter, (4, 0)),
        ):
            w = tuple(x + s * h for x, s in zip(p, offset))
            angular = []
            for k, (b, o, sc, p0, w0) in enumerate(zip(f.cert.P, *f.paper.frame, p, w)):
                mid = sum(b) / 2
                m = float(mid + rot.cosine * (p0 - mid))
                radius = (
                    float(
                        (1 - rot.cosine**2)
                        * (((b[1] - b[0]) / 2) ** 2 - (p0 - mid) ** 2)
                    )
                    ** 0.5
                )
                low, high = map(float, (2 * w0 - p0 - 6 * h, 2 * w0 - p0 + 6 * h))
                ends = (0.0, np.pi) if not radius and low <= m <= high else (0.0, 0.0)
                if radius:
                    ends = tuple(
                        np.arccos(np.clip((z - m) / radius, -1, 1)) for z in (high, low)
                    )
                l, u = ends
                theta = l + (u - l) * (1 + knots) / 2
                q0 = m + radius * np.cos(theta)
                weight = (
                    weights
                    * (u - l)
                    / (2 * np.pi)
                    / (1 + ((float(w0) - (float(p0) + q0) / 2) / float(h)) ** 2) ** 2
                )
                angular.append(((q0 - float(o)) / float(sc), weight))
                exact = axis_moments(b, o, sc, p0, w0, h, rot.cosine, 12)
                ref = np.array(
                    [np.sum(weight * angular[-1][0] ** i) for i in range(13)]
                )
                assert np.allclose(list(map(float, exact)), ref, rtol=1e-11, atol=3e-16)
            (x, wx), (y, wy) = angular
            xy = (x[:, None], y[None, :])
            J = sum(
                f.rp * t / u * fft(row, xy)
                for t, u, row in zip(s.T, (1, pi, 1), rot.encoded)
            )
            normal = (float(h) * (np.arctan(3) + 0.3)) ** 2
            check = (
                float(rot.eta)
                * f.rw
                * np.sum(np.outer(wx, wy) * J)
                / (normal * density(w, p, h))
            )
            got, t = timed(rot.radial, w, p, s.T)
            assert np.isclose(got, check, rtol=2e-12, atol=1e-16), (got, check)
            assert np.isclose(
                s.wall(w, p) - State.wall(s, w, p), got, rtol=1e-12, atol=2e-16
            )
            print(
                "additional background angular returns, offsets, wall ms",
                offset,
                got,
                t,
                flush=True,
            )
        print(
            "new reflector/camera paper/camera mounted ms, RSS",
            install,
            pt,
            nt,
            resource.getrusage(0).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
