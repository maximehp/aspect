"""Spatial Lambertian gain edits with frozen native film, lamp outline and port."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product

import mpmath as mp
import numpy as np
import sympy as sp

from .native_bulk_attachment import Port, rectangle
from .native_wall_outline import compact_edges, solid_angle
from .polygon_lamp_moments import lamp_polygon
from .studio_lamp_certificate import scene
from .surface_geometry import x, y


@dataclass(frozen=True)
class Patch:
    port: Port
    area_tensor: np.ndarray
    lamp_tensor: np.ndarray
    bulk_incident: float
    q: np.ndarray

    @classmethod
    def freeze(cls, port, data, omega, j=0):
        b = port.bridge
        rp = b.gains[1]
        aw, ap = b.alpha
        Dp = b.D[1]
        (l, r), (bot, top) = b.box
        X, Y = sp.symbols("X Y")
        S = sp.S
        basis = [S.One, X, Y, X * Y]
        f = [S.One, 1 + X * Y / 8, (X + Y) / 2]
        lamp = data["lamp"]
        H = lamp[2] - next(
            v["center"][2] for v in data["sheets"] if v["id"] == "north-wall"
        )
        intensity = data["rgb"][j]
        coords = {X: (2 * x - r - l) / (r - l), Y: (2 * y - top - bot) / (top - bot)}

        def terms(poly):
            return sp.Poly(poly, X, Y).terms()

        def mean(poly):
            return sum(
                co / ((a + 1) * (d + 1))
                for (a, d), co in terms(poly)
                if not (a % 2 or d % 2)
            )

        duty = {k for v in basis for t in f for k, _ in terms(v * t)}
        with mp.workdps(45):
            moments = {
                (a, d): float(Fr(intensity * H))
                * float(
                    lamp_polygon(
                        rectangle(b.box),
                        (X**a * Y**d).xreplace(coords),
                        lamp[:2],
                        H,
                        -3,
                    )
                )
                for a, d in duty
            }
        area_rows = np.array(
            [[[float(mean(v * t * u)) * b.area for u in f] for t in f] for v in basis]
        )
        lamp_rows = np.array(
            [
                [sum(float(c) * moments[k] for k, c in terms(v * t)) for t in f]
                for v in basis
            ]
        )
        q = np.array([b.c * ap / aw + ap * ap * Dp, rp * b.s_norm * (b.c * b.odd) ** 2])
        return cls(
            port, area_rows, lamp_rows, float(intensity) * omega - moments[(0, 0)], q
        )

    def coat(self, coeff):
        if not all(
            0 < coeff[0] + a * coeff[1] + b * coeff[2] + a * b * coeff[3] <= 1
            for a, b in product((-1, 1), repeat=2)
        ):
            raise ValueError("Bilinear wall albedo outside (0, 1] at a corner")
        h = np.einsum("p,pij->ij", coeff, self.area_tensor)
        p = coeff @ self.lamp_tensor
        # The 2 x 2 reaction takes outgoing source moments to incident coefficients.
        reaction = np.linalg.solve(np.diag(1 / self.q) - h[1:, 1:], np.eye(2))
        z = np.array([self.port.bridge.alpha[1] * self.bulk_incident, 0.0])
        c = reaction @ (p[1:] + z / self.q)
        u = [0, 2]
        hu = h[u, 1:]
        gram = h[np.ix_(u, u)] + hu @ reaction @ hu.T
        return Coating(self, np.asarray(coeff), h, p, reaction, c, p[u] + hu @ c, gram)


@dataclass(frozen=True)
class Coating:
    patch: Patch
    coeff: np.ndarray
    h: np.ndarray
    p: np.ndarray
    reaction: np.ndarray
    incident: np.ndarray
    observed: np.ndarray
    gram: np.ndarray

    def albedo(self, pos):
        X, Y = (
            2 * (v - float(l)) / float(r - l) - 1
            for v, (l, r) in zip(pos, self.patch.port.bridge.box)
        )
        return self.coeff @ [1, X, Y, X * Y]

    def wall(self, pos, light):
        b = self.patch.port.bridge
        t = b.factors(pos, False)
        if t is None:
            raise ValueError("Absolute wall query requires the active patch")
        return self.albedo(pos) * (light + t @ self.incident)

    def increments(self, previous):
        """Complete new-minus-old fields, driven only by changing the wall material."""
        if previous.patch is not self.patch:
            raise ValueError("The source, film and remaining materials must be shared")
        source = (
            self.p[1:]
            - previous.p[1:]
            + (self.h[1:, 1:] - previous.h[1:, 1:]) @ previous.incident
        )
        return (self.reaction @ source) / self.patch.q

    def field_change(self, pos, paper, m, local):
        b = self.patch.port.bridge
        aw, ap = b.alpha
        t = b.factors(pos, paper)
        if t is None:
            return ap * m[0]
        if paper:
            return b.gains[1] * (
                t[0] * (b.c + aw * b.D[0] * ap) * m[0] + t[1] * b.c * b.odd * m[1]
            )
        return local + self.albedo(pos) * (t @ (self.patch.q * m))

    def attach(self, face, gain):
        if face.port is not self.patch.port:
            raise ValueError("This geometry belongs to a different frozen port")
        lo, hi = face.box[1]
        if not all(
            0 < gain * (1 + face.slope * (y - face.port.center) / face.port.scale) <= 1
            for y in (lo, hi)
        ):
            raise ValueError("Nonpassive reflector gain")
        a, b, c = face.moments(face.box)
        Z = gain * face.port.k**2 * np.array([[a, b / 2], [b / 2, c / 4]])
        m = np.linalg.solve(np.eye(2) - self.gram @ Z, self.observed)
        v = Z @ m
        shape = self.h[[0, 2], 1:].T @ v
        return m, v, (self.reaction @ shape) / self.patch.q


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx
    from scipy.integrate import dblquad

    data = scene()
    lamp = data["lamp"]
    H = lamp[2] - next(
        s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
    )

    def J(pos):
        return (
            float(data["rgb"][0] * H)
            / (float(H) ** 2 + sum((i - float(j)) ** 2 for i, j in zip(pos, lamp)))
            ** 1.5
        )

    with mp.workdps(45), ctx.workprec(175):
        omega = float(solid_angle(compact_edges(), lamp[:2], H))
    port = Port.freeze(data, omega)
    t = perf_counter_ns()
    frozen = Patch.freeze(port, data, omega)
    print(
        "additional geometry & source tensor ms / stored area & lamp scalars",
        (perf_counter_ns() - t) / 1e6,
        frozen.area_tensor.size,
        frozen.lamp_tensor.size,
    )
    b = port.bridge
    old = frozen.coat(np.array([b.gains[0], 0, 0, 0]))
    assert np.allclose(old.observed, port.lamp, rtol=3e-12, atol=1e-21)
    assert np.allclose(
        old.gram, np.diag(port.gram) * b.gains[0], rtol=2e-14, atol=1e-24
    )
    face = port.attach(((-0.777, -0.701), (2.059, 2.121)), 0.38)
    cp = ((-0.762, -0.725), (2.07, 2.102))
    wpos = (-0.601, 1.854)
    ppos = (-0.595, 1.864)
    remote = (-0.4, 2.2)

    def pos(a, t):
        return tuple(float(l) + float(r - l) * v for (l, r), v in zip(b.box, (a, t)))

    def fresh(fun):
        return (
            b.area * dblquad(lambda t, a: fun(pos(a, t)), 0, 1, 0, 1, epsabs=2e-14)[0]
        )

    for coeff in [
        np.array([0.66, 0.09, 0.09, 0.06]),
        np.array([0.48, -0.16, 0.07, -0.09]),
    ]:
        new = frozen.coat(coeff)
        assert new.gram[0, 1] != 0
        m = new.increments(old)

        # Independent physical integration of changed active outgoing radiance.
        def direct(v, new=new):
            return (new.albedo(v) - old.albedo(v)) * (
                J(v) + b.factors(v, False) @ old.incident
            )

        def delta(v, new=new):
            return new.wall(v, J(v)) - old.wall(v, J(v))

        assert np.isclose(
            delta(wpos), new.field_change(wpos, False, m, direct(wpos)), rtol=3e-14
        )
        for i in (0, 1):
            assert np.isclose(
                m[i],
                fresh(lambda v, i=i, delta=delta: b.factors(v, False)[i] * delta(v)),
                rtol=4e-12,
            )
        # Fresh unseparated active-square kernel, film and the native bulk integral.
        for p in (ppos, remote):
            active = b.factors(p, True)
            part = fresh(
                lambda w, p=p, delta=delta: (
                    b.bare(w, p) * b.transmission(w, p) * delta(w)
                )
            )
            rest = (
                b.alpha[1]
                * m[0]
                * (
                    active[0] * b.alpha[0] * b.D[0]
                    if active
                    else b.g.wall_to_paper(*p) - b.view(*p)
                )
            )
            assert np.isclose(
                b.gains[1] * (part + rest),
                new.field_change(p, True, m, 0),
                rtol=2e-12,
                atol=1e-28,
            )
        # All prior bulk lamp contributions to the local absolute field also enter this check.
        fresh_obs = np.array(
            [
                fresh(
                    lambda w, i=i, new=new: (
                        (1, b.factors(w, False)[1])[i] * new.wall(w, J(w))
                    )
                )
                for i in (0, 1)
            ]
        )
        assert np.allclose(new.observed, fresh_obs, rtol=4e-12)
        for gain in (0.32, 0.67):
            obs, v, dm = new.attach(face, gain)

            def coupled(w, new=new, dm=dm, v=v):
                return new.wall(w, J(w)) + new.field_change(
                    w, False, dm, new.albedo(w) * (v[0] + v[1] * b.factors(w, False)[1])
                )

            physical = np.array(
                [
                    fresh(
                        lambda w, i=i, coupled=coupled: (
                            (1, b.factors(w, False)[1])[i] * coupled(w)
                        )
                    )
                    for i in (0, 1)
                ]
            )
            assert np.allclose(obs, physical, rtol=4e-12)
            assert np.isclose(
                face.clip(cp, obs, gain),
                dblquad(
                    lambda y, x, obs=obs, gain=gain: face.field(y, obs, gain),
                    *cp[0],
                    *cp[1],
                )[0],
                rtol=5e-15,
            )
        print(
            "coeff, absolute local wall, both port moments, material paper/bulk changes, G01, attached clip",
            coeff,
            new.wall(wpos, J(wpos)),
            new.observed,
            new.field_change(ppos, True, m, 0),
            new.field_change(remote, True, m, 0),
            new.gram[0, 1],
            face.clip(cp, obs, gain),
        )
    times = []
    for _ in range(201):
        t = perf_counter_ns()
        new = frozen.coat(coeff)
        new.increments(old)
        times.append((perf_counter_ns() - t) / 1000)
    tracemalloc.start()
    new = frozen.coat(coeff)
    new.increments(old)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "material + source + full change preparation us / traced bytes",
        median(times),
        peak,
    )


if __name__ == "__main__":
    verify()
