"""A strongly coupled spatial lobe and an ordinary attachment which blocks the lamp."""

from functools import cache
from itertools import pairwise, product
from time import perf_counter

import mpmath as mp
import sympy as sp

from .directional_wall import Response, emission_mass, mu, profile, u, v
from .lamp_root_moments import distance_moment
from .paired_native_windows import H, S, intersection, light
from .patterned_artwork import Q, h, paper, wall
from .region_optics import rectangle_transfer
from .shuttered_artwork import P, W, rho_p, rho_w
from .surface_geometry import x, y
from .window_weighted_exchange import tent_moment, weighted_exchange

c = (P[0][0], sp.S(2))
r = (4 * h / 5,) * 2
box = tuple((a - b, a + b) for a, b in zip(c, r))
alpha = 1 / (sp.pi * h * h)
mag = H / (H - h)


def shadow_of(rect):
    return tuple(
        tuple(l + mag * (t - l) for t in interval) for l, interval in zip(light, rect)
    )


def lamp_pieces(region, center_xy=c, radii=r, source=light, gap=h, height=H):
    # c_L is the intercept of the wall-to-lamp line at the authored positive height h.
    support = tuple((a - b, a + b) for a, b in zip(center_xy, radii))
    scale = height / (height - gap)
    common = intersection(region, support)
    if not common:
        return
    coord = tuple(t + (gap / height) * (l - t) for t, l in zip((x, y), source))
    cells = []
    for center, radius, l, (lo, hi) in zip(center_xy, radii, source, common):
        direct = [center - radius, center, center + radius]
        knots = sorted(
            {
                lo,
                hi,
                *(
                    z
                    for z in (*direct, *(l + scale * (d - l) for d in direct))
                    if lo < z < hi
                ),
            }
        )
        cells.append(list(pairwise(knots)))
    for patch in product(*cells):
        wp = tuple((a + b) / 2 for a, b in patch)
        lp = tuple(z + (gap / height) * (l - z) for z, l in zip(wp, source))
        if any(abs(v - center) >= rad for v, center, rad in zip(lp, center_xy, radii)):
            continue

        def tent_branch(variables, at):
            return sp.prod(
                1 - sp.sign(v - o) * (var - o) / rad
                for var, v, o, rad in zip(variables, at, center_xy, radii)
            )

        yield patch, tent_branch((x, y), wp) ** 2 * tent_branch(coord, lp)


@cache
def lamp_mass(region):
    return (
        30
        * rho_w
        / H**3
        * sum(distance_moment(patch, weight) for patch, weight in lamp_pieces(region))
    )


def passive():
    # K >= f(p) f(w)/(pi h^2) on the whole plane, including future receivers.
    z = sp.Symbol("z", real=True)
    # For radius 4h/5 this proves (1-z)(1+2*(4/5)^2*z^2)^2 <= 1 on [0,1].
    poly = sp.Poly((1 - (1 - z) * (1 + Q(32, 25) * z * z) ** 2) / z, z)
    assert poly.count_roots(0, 1) == 0 and poly.eval(0) > 0 and poly.eval(1) > 0
    assert shadow_of(P) == S


def compile_cavity():
    passive()
    gram = rho_p * tent_moment(c, r, P, 2)
    b = rho_w * alpha * tent_moment(c, r, W, 2)
    u = rho_p * weighted_exchange(c, r, P, W, h)
    e = lamp_mass(box) - lamp_mass(intersection(box, S))
    return Response(gram, u, b, e, 1 / (1 - alpha * gram * b), alpha)


def fields(intensity, lamp_intensity, total, wall_moment, material, shadows):
    """Complete directional wall and diffuse receiver programs for the frozen coating."""
    R = profile(box)
    angular = R.xreplace({x: x + h * u / mu, y: y + h * v / mu})
    lobe = R * angular / mu**4
    lamp_dir = R.xreplace(
        {x: x + (h / H) * (light[0] - x), y: y + (h / H) * (light[1] - y)}
    )
    lit = sp.Not(
        sp.Or(
            *(
                sp.And(*(sp.And(t >= a, t <= b) for t, (a, b) in zip((x, y), domain)))
                for domain in shadows
            )
        )
    )
    distance = sp.sqrt(H**2 + (x - light[0]) ** 2 + (y - light[1]) ** 2)
    drive = sp.Piecewise(
        (lamp_intensity * 30 * R * lamp_dir * distance / H**3, lit), (0, True)
    )
    wall_radiance = intensity + rho_w * lobe * (drive + alpha * R * total)
    receiver = material * (
        intensity * rectangle_transfer(wall, paper) + alpha * R * wall_moment
    )
    return wall_radiance, receiver


def check():
    t0 = perf_counter()
    old = compile_cavity()
    t1 = perf_counter()
    # Independent ordinary reflector beside the paper; its projection intercepts *old* lamp rays.
    ext = ((-Q(79, 125), -Q(31, 50)), (Q(993, 500), Q(252, 125)))
    clip = ((-Q(63, 100), -Q(5, 8)), (Q(199, 100), Q(201, 100)))
    sd = shadow_of(ext)
    assert (
        not intersection(ext, P)
        and not intersection(S, sd)
        and intersection(ext, clip) == clip
    )
    assert intersection(box, sd) and any(lamp_pieces(sd))
    gd = tent_moment(c, r, ext, 2)
    ud = weighted_exchange(c, r, ext, W, h)
    shadow_loss = lamp_mass(sd)
    geom_clip = emission_mass(clip)
    area_clip = tent_moment(c, r, clip, 1)
    t2 = perf_counter()
    b = old.wall_return
    # Fresh physical three-balance certificate for a changed source and new material.
    M0, MD, m, I, J, B, AB, sP, sD, gP, gD, E, deltaE = sp.symbols(
        "M0 MD m I J B AB sP sD gP gD E deltaE"
    )
    gain = 1 / (1 - AB * gP * B)
    base = gain * (J * (E - deltaE) + B * I * sP)
    incoming = (I * sD + AB * gD * base) / (1 - AB * gD * B * gain)
    mnew = base + B * gain * incoming
    Mnew = I * sP + AB * gP * mnew
    system = sp.Matrix([[1, 0, -AB * gP], [0, 1, -AB * gD], [-B, -B, 1]])
    fresh = system.inv() * sp.Matrix([I * sP, I * sD, J * (E - deltaE)])
    assert (fresh - sp.Matrix([Mnew, incoming, mnew])).applyfunc(sp.cancel) == sp.zeros(
        3, 1
    )
    # Exact incidence-loss bound: remove the square root from the integrand by
    # bounding it above and below over the support. The remaining pieces are polynomials.
    from .region_optics import rectangle_integral

    def polynomial_sum(region):
        return sum(
            rectangle_integral(weight, *patch) for patch, weight in lamp_pieces(region)
        )

    far = sum(max(abs(v - l) for v in ends) ** 2 for ends, l in zip(box, light))
    loss_lower = H * polynomial_sum(sd) / (sp.sqrt(H**2 + far) * polynomial_sum(box))
    assert loss_lower > Q(1, 5) and alpha * gd * b * old.amplification < Q(1, 100)
    Wexpr, Lexpr = fields(I, J, M0 + MD, m, gD, (S, sd))
    nodes, outputs = sp.cse((Wexpr, Lexpr), order="none")
    print(
        "wall and generic diffuse field nodes, operations",
        len(nodes),
        sum(sp.count_ops(z) for _, z in nodes) + sum(map(sp.count_ops, outputs)),
        flush=True,
    )
    # At the neutral intensity the old paper is exactly unchanged at every point.
    critical = (
        J * (deltaE - B * AB * gD * gain * E) / (B * (sD + AB * gD * gain * B * sP))
    )
    assert sp.cancel((mnew - gain * (J * E + B * I * sP)).subs(I, critical)) == 0
    # Retain each exact moment once. High precision here executes scalar endpoints.
    with mp.workdps(48):

        def scalar(v):
            return v._to_mpmath(mp.mp.prec)

        U, EP, B, G, A0, aa = map(
            scalar,
            (old.uniform_mass, old.lamp_mass, b, old.gram, old.amplification, alpha),
        )
        U1, G1, drop, clip0, clip1 = map(
            scalar, (ud, gd, shadow_loss, geom_clip, area_clip)
        )
        assert 0 < drop < EP
        print(
            "symbolic old / attachment prep ms",
            1000 * (t1 - t0),
            1000 * (t2 - t1),
            "scalar initialization seconds",
            perf_counter() - t2,
            "gain",
            mp.nstr(aa * G * B, 15),
            "incident lamp moment lost",
            mp.nstr(drop / EP, 15),
            flush=True,
        )
        native = rectangle_transfer(wall, paper)
        base_field = sp.lambdify((x, y), (native, profile(box)), "mpmath", cse=True)
        probe = (scalar(c[0] + h / 4), scalar(c[1]))
        nn, ff = base_field(*probe)
        for k in (mp.mpf("0.70"), mp.mpf("0.35")):
            critical = (drop - B * aa * k * G1 * A0 * EP) / (
                B * k * (U1 + aa * G1 * A0 * B * U)
            )
            print(
                "critical uniform / real lamp ratio for whole-paper neutrality",
                k,
                mp.nstr(critical, 16),
                flush=True,
            )
        for i, j in ((1, 0), (0, 1), (1, 1)):
            m0 = A0 * (j * EP + B * i * U)
            for k in (mp.mpf("0.70"), mp.mpf("0.35")):
                mm = A0 * (j * (EP - drop) + B * i * U)
                d = (i * k * U1 + aa * k * G1 * mm) / (1 - aa * k * G1 * B * A0)
                mm += B * A0 * d
                print(
                    "I J gain",
                    i,
                    j,
                    k,
                    "hidden paper",
                    mp.nstr(scalar(rho_p) * (i * nn + aa * ff * mm), 16),
                    "absolute change",
                    mp.nstr(scalar(rho_p) * aa * ff * (mm - m0), 12),
                    "D camera",
                    mp.nstr(k * (i * clip0 + aa * mm * clip1), 16),
                    flush=True,
                )
    return old


if __name__ == "__main__":
    check()
