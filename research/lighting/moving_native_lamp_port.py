"""Re-light a frozen ordinary cavity interface under actual lamp displacement."""

from math import hypot
from time import perf_counter_ns

import mpmath as mp
from flint import ctx

from .native_lamp_continuum import Circuit, Shadow
from .native_residual_disk import Reflector
from .native_wall_outline import arrangement, compact_edges, solid_angle
from .studio_lamp_certificate import scene


def check_flux(edges, light, H):
    """Independent physical radial flux along the certified wall aperture, check only."""
    from scipy.integrate import quad

    def poly(t, c):
        v = 0
        for z in reversed(c):
            v = v * t + z
        return v

    result = 0
    for num, den in edges:
        P, Q = tuple(map(complex, num)), tuple(map(float, den))
        Pd, Qd = ([i * x for i, x in enumerate(c) if i] for c in (P, Q))

        def integrand(t, P=P, Q=Q, Pd=Pd, Qd=Qd):
            w = poly(t, P) / poly(t, Q)
            dw = (poly(t, Pd) - w * poly(t, Qd)) / poly(t, Q)
            u = w - light
            r = hypot(H, abs(u))
            return (u.conjugate() * dw).imag / (r * (r + H))

        result += quad(integrand, 0, 1, epsabs=1e-14)[0]
    return result


def verify():
    data = scene()
    base = Shadow.freeze(data)
    face = Reflector(
        0.004, -0.003, 0.125, 0, 1, ((-0.046, 0.055), (-0.027, 0.039)), 5.0
    )
    core = Circuit.prepare(base, face, 0.58, -0.012, 0.7)
    cp = ((0.14, 0.88), (0.11, 0.81))
    values = []
    ctx.prec = 175
    for shift in (0, 0.02, -0.02):
        moved = scene(shift)
        assert moved["sheets"] == data["sheets"] and moved["boxes"] == data["boxes"]
        t0 = perf_counter_ns()
        raw = arrangement["native_aperture"](shift)
        extract = perf_counter_ns()
        with mp.workdps(45):
            edges = compact_edges(raw)
            geometry = perf_counter_ns()
            H = moved["lamp"][2] - next(
                s["center"][2] for s in moved["sheets"] if s["id"] == "north-wall"
            )
            omega = float(solid_angle(edges, moved["lamp"][:2], H))
        angle = perf_counter_ns()
        lg = Shadow.illuminate(base.native, moved)
        new = Circuit(lg, core.core, core.beta)
        intensity = float(moved["rgb"][0])
        L = new.light(intensity * omega, 0, intensity)
        delivered = core.core.clip(cp, L[0])
        project = perf_counter_ns()
        # Recompile the native and external equilibrium for a fresh exact comparison.
        fresh = Circuit.prepare(Shadow.freeze(moved), face, 0.58, -0.012, 0.7)
        fresh_L = fresh.light(intensity * omega, 0, intensity)
        assert fresh.core.clip(cp, fresh_L[0]) == delivered
        assert new.old_change((0.41, 2.14), True, L) == fresh.old_change(
            (0.41, 2.14), True, fresh_L
        )
        ref = check_flux(edges, complex(*map(float, moved["lamp"][:2])), float(H))
        assert abs(omega - ref) < 2e-13
        values.append((omega, lg.mean_angle, delivered))
        print(
            "shift, edges, whole angle, independent flux, partial weighted, new field, clip, hidden increment",
            shift,
            len(edges),
            omega,
            ref,
            lg.mean_angle,
            core.core.field(0.59, 0.31, L[0]),
            delivered,
            new.old_change((0.41, 2.14), True, L),
        )
        print(
            "source export / contour / angle / local lighting and reads ms",
            (extract - t0) / 1e6,
            (geometry - extract) / 1e6,
            (angle - geometry) / 1e6,
            (project - angle) / 1e6,
            flush=True,
        )
    assert values[1][1] < values[0][1] < values[2][1]
    assert all(len({v[i] for v in values}) == 3 for i in (0, 1, 2))


if __name__ == "__main__":
    verify()
