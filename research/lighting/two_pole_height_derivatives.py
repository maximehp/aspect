"""A finite height derivative of a two-centre solid-area integral on a physical rectangle."""

from dataclasses import dataclass
from itertools import pairwise

import mpmath as mp
from flint import acb, arb, ctx

from .compensated_native_patch import crossing, native
from .disk_return_moments import val
from .frozen_radial_endpoints import real
from .rectangle_lamp_program import rectangle


@dataclass(frozen=True, slots=True)
class Jet:
    """Value, two independent squared-height derivatives, and their mixed derivative."""

    v: object
    a: object = 0
    b: object = 0
    ab: object = 0

    def __add__(x, y):
        if not isinstance(y, Jet):
            return Jet(x.v + y, x.a, x.b, x.ab)
        return Jet(x.v + y.v, x.a + y.a, x.b + y.b, x.ab + y.ab)

    __radd__ = __add__

    def __neg__(x):
        return Jet(-x.v, -x.a, -x.b, -x.ab)

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return (-x) + y

    def __mul__(x, y):
        if not isinstance(y, Jet):
            return Jet(x.v * y, x.a * y, x.b * y, x.ab * y)
        return Jet(
            x.v * y.v,
            x.v * y.a + x.a * y.v,
            x.v * y.b + x.b * y.v,
            x.v * y.ab + x.ab * y.v + x.a * y.b + x.b * y.a,
        )

    __rmul__ = __mul__

    def unary(x, v, first, second):
        return Jet(v, first * x.a, first * x.b, first * x.ab + second * x.a * x.b)

    def inverse(x):
        z = 1 / x.v
        return x.unary(z, -z * z, 2 * z * z * z)

    def __truediv__(x, y):
        return x * y.inverse() if isinstance(y, Jet) else x * (1 / y)

    def __rtruediv__(x, y):
        return x.inverse() * y

    def sqrt(x):
        r = x.v.sqrt()
        return x.unary(r, 1 / (2 * r), -1 / (4 * r * x.v))

    def log(x):
        r = 1 / x.v
        return x.unary(x.v.log(), r, -r * r)

    def dilog(x):
        z = x.v
        if z.contains(0):
            return x.unary(
                z.polylog(2), z.hypgeom_2f1(1, 1, 2), z.hypgeom_2f1(2, 2, 3) / 2
            )
        l = (1 - z).log()
        f = -l / z
        return x.unary(z.polylog(2), f, (1 / (1 - z) - f) / z)

    def imag(x):
        return Jet(*(acb(v).imag for v in (x.v, x.a, x.b, x.ab)))


def paired_log(p, q, bisector=False):
    """Normalized finite logarithm integral with both Li₂ cuts avoided analytically."""
    if (q.v - p.v).contains(0):
        if not bisector:
            raise ArithmeticError("Unresolved pole ordering")
        delta = Jet(acb(0), q.a - p.a, q.b - p.b, q.ab - p.ab)
        I = ((1 - p) / (-p)).log()
        I2 = 1 / (-p) - 1 / (1 - p)
        I3 = (1 / (p * p) - 1 / ((1 - p) * (1 - p))) / 2
        return I * I / 2 - delta * (I2 + I / p) + delta * delta * (I / (p * p) - I3) / 2
    z0, z1 = -p / (q - p), (1 - p) / (q - p)
    x0, x1 = z0.v.real, z1.v.real
    knots = [0, 1]
    if (x0 < 0.5 < x1) or (x1 < 0.5 < x0):
        knots.insert(1, ((arb(1) / 2 - x0) / (x1 - x0)).mid())
    total = 0
    for l, r in pairwise(knots):
        a, b = (l - p) / (q - p), (r - p) / (q - p)
        L = (1 - l / q).log() if l else 0
        ratio = ((r - p) / (l - p)).log()
        if (a.v.real + b.v.real) < 1:
            total += (L - (1 - a).log()) * ratio + a.dilog() - b.dilog()
        else:
            U = (1 - r / q).log()
            total += L * ratio + (1 - b).dilog() - (1 - a).dilog() + b.log() * (U - L)
    return total


def gram(a, b, domain, h):
    if a == b:
        with mp.workdps(max(55, mp.mp.dps)):
            return float(crossing(a, b, domain, h))
    return polygon_gram(a, b, rectangle(domain), h)


def polygon_gram(a, b, vertices, h):
    def exceptional():
        with mp.workdps(max(55, mp.mp.dps)):

            def point(v):
                return mp.mpc(*map(val, v))

            return float(
                native["wall_eliminated"](
                    point(a), point(b), [point(v) for v in vertices], val(h)
                )
            )

    if a == b:
        return exceptional()
    d2 = sum((x - y) ** 2 for x, y in zip(a, b))
    ratio = h * h / d2
    extra = 3 * max(
        0, ratio.numerator.bit_length() - ratio.denominator.bit_length() + 1
    )
    with ctx.workprec(176 + extra):
        try:
            jet = height_jet(a, b, vertices, h, d2)
            result = acb(jet.ab).real * real(h) ** 4 / arb.pi() ** 2
            if not result.is_finite() or result.rel_accuracy_bits() < 60:
                raise ArithmeticError("Unresolved endpoint arithmetic")
            return float(result)
        except ArithmeticError:
            return exceptional()


def height_jet(a, b, polygon, h, d2):
    dd = real(d2)
    D = dd.sqrt()
    H = real(h)
    A, B = Jet(acb(H * H), 1), Jet(acb(H * H), 0, 1)
    discriminant = (dd * dd + (A + B) * (2 * dd) + (A - B) * (A - B)).sqrt()
    minus = (dd + B - A - discriminant) / (2 * D)
    plus = (dd + B - A + discriminant) / (2 * D)
    e = acb(*[real(v - u) / D for u, v in zip(a, b)])
    vertices = [
        acb(*[real(v - u) for u, v in zip(a, p)]) * e.conjugate() for p in polygon
    ]
    boundary = 0
    focus_logs = [(focus / (focus - D)).log() for focus in (plus, minus)]
    for i, (z, z1) in enumerate(zip(vertices, vertices[1:] + vertices[:1])):
        v, w = polygon[i], polygon[(i + 1) % len(polygon)]
        bisector = all(
            sum((2 * x - y - u) * (u - y) for x, y, u in zip(t, a, b)) == 0
            for t in (v, w)
        )
        dz = z1 - z
        length = abs(dz)
        norm = length**2
        logs = []
        for o, power, sg in ((0, A, 1), (D, B, -1)):
            r = (z - o) * dz.conjugate()
            projection = -r.real / norm
            width = (power + (r.imag / length) ** 2).sqrt() / length
            logs.extend(
                [
                    (projection + width * acb(0, 1), sg),
                    (projection - width * acb(0, 1), sg),
                ]
            )
        phi = ((abs(z) ** 2 + A) / (abs(z - D) ** 2 + B)).log()
        for focus, sign, lf in zip((plus, minus), (1, -1), focus_logs):
            p = (focus - z) / dz
            if p.v.imag.contains(0):
                # Locally phi(p)=phi_focus. Both logarithmic factors meet at the
                # same real point and the apparent edge singularity is removable.
                term = sum(
                    sg * ((-p / (q - p)).dilog() - ((1 - p) / (q - p)).dilog())
                    for q, sg in logs
                )
            else:
                term = (phi - lf) * ((1 - p) / (-p)).log()
                for q, sg in logs:
                    term += sg * paired_log(p, q, bisector)
            boundary += sign * term.imag()
    return -boundary / (2 * discriminant)


def verify():
    from fractions import Fraction as Fr
    from time import perf_counter_ns

    import mpmath as mp
    import numpy as np

    from .native_wall_quadratic import Pair
    from .radial_hidden_paper import box
    from .studio_lamp_certificate import scene

    d = Pair.compile(scene())
    o = (Fr("-.597"), Fr("1.86"))
    slot = box(("-.652", "-.625"), ("2.028", "2.055"))
    pairs = [
        (Fr("-.598"), Fr("1.8603")),
        (Fr("-.596"), Fr("1.861")),
        (Fr(".23"), Fr("1.84")),
        (Fr("-.59700000001"), Fr("1.86000000001")),
        (o[0], o[1] + Fr("0.001")),
        o,
    ]
    with mp.workdps(60):
        # Equal physical heights 2, separation 3 gives exact foci at -1 and 4.
        singular = box(("4", "5"), ("-2", "2"))
        p, q = (Fr(0), Fr(0)), (Fr(3), Fr(0))
        assert np.isclose(
            gram(p, q, singular, Fr(2)),
            float(crossing(p, q, singular, Fr(2))),
            rtol=1e-14,
        )
        for b in (d.P, slot):
            for p in pairs:
                start = perf_counter_ns()
                v = gram(p, o, b, d.gap)
                t = (perf_counter_ns() - start) / 1e6
                r = float(crossing(p, o, b, d.gap))
                assert np.isclose(v, r, rtol=2e-14, atol=0), (p, v, r)
                print("rectangle/query/entry/ms", b == d.P, p, v, t, flush=True)


if __name__ == "__main__":
    verify()
