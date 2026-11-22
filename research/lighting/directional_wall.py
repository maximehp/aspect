"""Bare native paper and a single reciprocal angular wall material, with a frozen port."""

from dataclasses import dataclass, replace
from functools import cache
from time import perf_counter

import sympy as sp

from .footprint_region import tent_region
from .lamp_root_moments import distance_moment
from .paired_native_windows import H, S, area, intersection, light
from .patterned_artwork import Q, center, h, paper, tent, wall
from .region_optics import rectangle_exchange, rectangle_integral, rectangle_transfer
from .shuttered_artwork import P, W, rho_p, rho_w
from .surface_geometry import x, y

delta = Q(1, 2**31)
gamma = delta / (sp.pi * h**2)
q = 1 + x / 16 + y / 16
mu = sp.Symbol("mu", positive=True)
u, v = sp.symbols("direction_x direction_y", real=True)


def caps(rect):
    max_d = sum(max(abs(t - z) for t in a for z in b) ** 2 for a, b in zip(rect, W))
    qmax = 1 + W[0][1] / 16 + W[1][1] / 16
    amax = 2 if intersection(rect, P) else 1
    return delta * qmax * amax * (h * h + max_d) ** 2 / h**4


@cache
def emission_mass(rect, tent_box=None):
    receiver = replace(paper, x_bounds=rect[0], y_bounds=rect[1])
    total = rectangle_exchange(wall, receiver)
    if tent_box:
        assert intersection(tent_box, rect) == tent_box
        centre = tuple((a + b) / 2 for a, b in tent_box)
        radius = tuple((b - a) / 2 for a, b in tent_box)
        total += tent_region(W, h, centre, radius)
    return total


def profile(box):
    return sp.prod(sp.Max(0, 1 - abs(2 * t - a - b) / (b - a)) for t, (a, b) in zip((x, y), box))


@dataclass(frozen=True)
class Response:
    gram: object
    uniform_mass: object
    wall_return: object
    lamp_mass: object
    amplification: object
    coupling: object

    def settle(self, I, J):
        m = self.amplification * (J * self.lamp_mass + self.wall_return * I * self.uniform_mass)
        return I * self.uniform_mass + self.coupling * self.gram * m, m


def prepare():
    assert caps(P) < 1
    # The incoming lamp line traverses the h-plane outside the tent precisely
    # on W minus the real paper shadow. It therefore uses directional factor one there.
    qmax = 1 + W[0][1] / 16 + W[1][1] / 16
    max_d = sum(max(abs(w - l) for w in ends) ** 2 for l, ends in zip(light, W))
    assert delta * qmax * (H**2 + max_d) ** 2 / H**4 < 1
    wall_return = rho_w * gamma * rectangle_integral(q * q, *W)
    lamp_mass = rho_w * 30 * delta * (distance_moment(W, q * q) - distance_moment(S, q * q)) / H**3
    gram = rho_p * area(P) * (1 + Q(1, 2) + Q(1, 9))
    uniform_mass = rho_p * emission_mass(P, P)
    return Response(
        gram, uniform_mass, wall_return, lamp_mass, 1 / (1 - gamma * gram * wall_return), gamma
    )


def wall_field(I, J, total_mass):
    # Direction points away from the wall; reversing an incident chord uses the same line.
    a = (1 + tent()).subs({x: x + h * u / mu, y: y + h * v / mu}, simultaneous=True)
    lobe = sp.Min(1, delta * q * a / mu**4)
    lit = sp.Not(sp.And(*(sp.And(t >= a, t <= b) for t, (a, b) in zip((x, y), S))))
    distance = sp.sqrt(H**2 + (x - light[0]) ** 2 + (y - light[1]) ** 2)
    drive = sp.Piecewise((J * 30 * delta * q * distance / H**3, lit), (0, True))
    return I + rho_w * lobe * (drive + gamma * q * total_mass)


def verify():
    start = perf_counter()
    old = prepare()
    print(
        "frozen geometry, source moments and response ms",
        round(1000 * (perf_counter() - start), 2),
        flush=True,
    )
    # Only now select an ordinary coplanar rectangle. Its projection from the
    # lamp lies beyond W, so none of the old source or transfer laws changes.
    D = ((Q(21, 10), Q(11, 5)), (sp.S(4), Q(41, 10)))
    bump = ((Q(17, 8), Q(87, 40)), (Q(161, 40), Q(163, 40)))
    clip = ((Q(211, 100), Q(219, 100)), (Q(401, 100), Q(409, 100)))
    assert caps(D) < 1 and not intersection(D, P) and D[1][0] > max(W[1][1], light[1])
    assert intersection(bump, clip) == bump and intersection(clip, D) == clip
    # Source-independent physical columns on D, including the integral over its clipped camera.
    wD = emission_mass(D, bump)
    G = area(D) + area(bump) / 4
    wclip = emission_mass(clip, bump)
    Gclip = area(clip) + area(bump) / 4
    native = rectangle_transfer(wall, paper)
    # The new rectangle is in the very same h-plane and chart, so native(x,y)
    # from frozen geometry is already its entire direct uniform-wall irradiation.
    assert rectangle_transfer(wall, replace(paper, x_bounds=D[0], y_bounds=D[1])) == native
    g0, g1, U0, U1, B, J0, I, J = sp.symbols("g0 g1 U0 U1 B L I J")
    amp = 1 / (1 - gamma * g0 * B)
    m_old = amp * (J * J0 + B * I * U0)
    new = (I * U1 + gamma * g1 * m_old) / (1 - gamma * g1 * B * amp)
    m = m_old + B * amp * new
    p = I * U0 + gamma * g0 * m
    fresh = sp.Matrix([[1, 0, -gamma * g0], [0, 1, -gamma * g1], [-B, -B, 1]])
    reference = fresh.inv() * sp.Matrix([I * U0, I * U1, J * J0])
    assert (sp.Matrix([p, new, m]) - reference).applyfunc(sp.cancel) == sp.zeros(3, 1)
    # Build the spatial DAG once. Every exact constant belongs to its own scalar node;
    # a read never expands its source recipe or recomputes an optical integral.
    total, material, weighted = sp.symbols("total material weighted", real=True)
    Pfield = rho_p * (I * native + gamma * (1 + tent()) * weighted)
    Dfield = material * (1 + profile(bump)) * (I * native + gamma * weighted) / 2
    Wfield = wall_field(I, J, total)
    point_P = {x: center[0], y: center[1]}
    point_D = {x: Q(43, 20), y: Q(81, 20)}
    base = sp.Symbol("camera_mass", real=True)
    clip_field = material * (I * base + gamma * weighted * Gclip) / 2
    field_program = (Pfield, Wfield, Dfield, clip_field)
    replacements, outputs = sp.cse(field_program, order="none")
    read = sp.lambdify(
        (I, J, total, material, weighted, base),
        (
            Pfield.xreplace(point_P),
            Wfield.xreplace({**point_P, u: 0, v: 0, mu: 1}),
            Dfield.xreplace(point_D),
            clip_field,
        ),
        "mpmath",
        cse=True,
    )
    from dataclasses import fields

    import mpmath as mp

    with mp.workdps(40):
        t = perf_counter()

        # Rounding the prepared exact scalar nodes is the only numerical step.
        def execute(z):
            return z._to_mpmath(mp.mp.prec)

        initialized = [execute(getattr(old, f.name)) for f in fields(old)]
        gd0, ud0, cl = [execute(z) for z in (G, wD, wclip)]
        gram, uniform_mass, wall_return, lamp_mass, amplification, ge = initialized
        print(
            "scalar initialization ms",
            1000 * (perf_counter() - t),
            "spatial DAG",
            len(replacements),
            sum(sp.count_ops(z) for _, z in replacements) + sum(map(sp.count_ops, outputs)),
            "original round-trip gain",
            mp.nstr(ge * gram * wall_return, 15),
            flush=True,
        )
        for intensity, lam in ((1, 0), (0, 1), (1, 1)):
            m0 = amplification * (lam * lamp_mass + wall_return * intensity * uniform_mass)
            for gain in (mp.mpf("0.7"), mp.mpf("0.35")):
                gd, ud = gain * gd0 / 2, gain * ud0 / 2
                new = (intensity * ud + ge * gd * m0) / (1 - ge * gd * wall_return * amplification)
                m = m0 + wall_return * amplification * new
                mass = intensity * uniform_mass + ge * gram * m + new
                cases = read(intensity, lam, mass, gain, m, cl)
                print(
                    "uniform, lamp, gain",
                    intensity,
                    lam,
                    gain,
                    "paper wall new clip",
                    *[mp.nstr(z, 16) for z in cases],
                    "change on hidden paper center",
                    mp.nstr(2 * execute(rho_p) * ge * wall_return * amplification * new, 12),
                    flush=True,
                )
    return old


if __name__ == "__main__":
    verify()
