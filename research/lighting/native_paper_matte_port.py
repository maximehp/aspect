"""Freeze the complete directional-wall cavity before selecting a coplanar ordinary matte reflector."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from itertools import product

import numpy as np

from .clipped_lamp_moments import LampMoments
from .native_paper_redistribution import Mixing, Opening
from .native_paper_umbra import area, inside
from .native_wall_outline import aperture, compact_edges
from .ordinary_paper_angular_wall import AngularWall
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, meet, mids
from .studio_lamp_certificate import rectangles, scene


@dataclass(frozen=True)
class Color:
    rw: float
    sigma: float
    rp: float
    scales: np.ndarray
    tau: np.ndarray
    a: float
    local: np.ndarray
    source_response: np.ndarray
    baseline: np.ndarray
    column: np.ndarray


@dataclass(frozen=True)
class Frozen:
    core: Mixing
    slot: tuple
    measures: np.ndarray
    colors: tuple

    @classmethod
    def compile(cls, data, geom, prepared, source, *, slopes=(8,)):
        slot = box(("-.655", "-.613"), ("2.025", "2.065"))
        old = AngularWall.compile(
            data, geom, prepared, source, reservations=(slot,), slopes=slopes
        )
        assert not meet(slot, old.g.P)
        H = old.bulb.position[2] - old.bulb.wall_z
        m = H / (H - old.g.gap)
        shadow = tuple(
            tuple(l + m * (p - l) for p in band)
            for band, l in zip(slot, old.bulb.position)
        )
        assert rectangles(data, shadow)["window-above"] == "blocked"
        native = Opening.select(
            old,
            box(("-.584", "-.552"), ("2.013", "2.045")),
            box(("-.607", "-.571"), ("2.018", "2.050")),
        )
        aperture_wall = box(("-.641", "-.598"), ("2.006", "2.048"))
        old_half = Opening.select(
            old, aperture_wall, box(("-.603", "-.575"), ("2.024", "2.055"))
        )
        empty_half = Opening.select(old, aperture_wall, slot)
        bridge = Opening(old_half.wall, old_half.paper, min(old_half.k, empty_half.k))
        holes = (native, bridge)
        core = Mixing.install(old, holes, old.projected(old.g.P))
        measures = np.array(
            [float(area(native.paper)), float(area(old_half.paper) + area(slot))]
        )
        colors = []
        for rp, rw in zip(old.g.paper_rgb, old.g.wall_rgb):
            rp, rw = map(float, (rp, rw))
            scales = rw * float(1 - old.budget) * np.array([0.9, 0.82])
            tau = scales * np.array([h.k * float(area(h.wall)) for h in holes])
            sigma = rw * float(1 - old.budget) * old.cap**2 / (1 + old.cap**2)
            a = rp / (1 - rp * sigma)
            local = rp / (1 - rp * (sigma - core.active @ tau))
            gram = core.active.T @ ((local * core.areas)[:, None] * core.active)
            D = np.diag(measures) - gram * tau[None, :]
            response = np.linalg.solve(
                D, np.column_stack((core.active.T * local, [0, 1]))
            )
            source_response = response[:, :-1]
            colors.append(
                Color(
                    rw,
                    sigma,
                    rp,
                    scales,
                    tau,
                    a,
                    local,
                    source_response,
                    source_response @ core.supplies,
                    response[:, -1],
                )
            )
        return cls(core, slot, measures, tuple(colors))

    def recoat_source(self, slopes):
        old = self.core.old.with_slopes(slopes)
        previous = dict(self.core.old.bands)
        current = dict(old.bands)
        delta = tuple(
            (w, current.get(w, 0) - previous.get(w, 0))
            for w in sorted(current.keys() | previous.keys())
            if current.get(w, 0) != previous.get(w, 0)
        )

        def edited(box, known):
            read = known.copy()
            read[:2] += old.band_projection(box, delta)
            return read

        supplies = np.array(
            [edited(b, v) for b, v in zip(self.core.cells, self.core.supplies)]
        )
        core = replace(
            self.core,
            old=old,
            whole=edited(old.g.P, self.core.whole),
            supplies=supplies,
        )
        colors = tuple(
            replace(c, baseline=c.source_response @ supplies) for c in self.colors
        )
        return replace(self, core=core, colors=colors)


@dataclass(frozen=True)
class State:
    j: int
    rates: np.ndarray
    source: np.ndarray
    means: np.ndarray
    extra: np.ndarray
    emitted: np.ndarray
    local: np.ndarray
    mass: float


@dataclass(frozen=True)
class Matte:
    frozen: Frozen
    cells: tuple
    materials: np.ndarray
    areas: np.ndarray
    drives: np.ndarray

    @classmethod
    def attach(cls, frozen, cells):
        if not cells or not all(
            meet(frozen.slot, b) == b and 0 < a <= 1 for b, a in cells
        ):
            raise ValueError(
                "Matte faces must lie in the certified supporting-plane aperture"
            )
        if any(meet(b, c) for i, (b, _) in enumerate(cells) for c, _ in cells[:i]):
            raise ValueError("Overlapping materials")
        return cls(
            frozen,
            tuple(b for b, _ in cells),
            np.array([a for _, a in cells], float),
            np.array([float(area(b)) for b, _ in cells]),
            np.array([frozen.core.old.projected(b) for b, _ in cells]),
        )

    def settle(self, j, rates, gain, emission):
        if (
            not 0 <= gain <= 1
            or len(emission) != len(self.cells)
            or any(e < 0 for e in emission)
        ):
            raise ValueError("Invalid matte gain or emission")
        c = self.frozen.colors[j]
        rho = gain * self.materials
        source = np.array(rates) * [c.rw, c.rw, 1, 1]
        before = c.baseline @ source
        denom = 1 - rho * (c.sigma - c.tau[-1])
        local = rho / denom
        emitted = np.array(emission) / denom
        base = sum(self.areas * emitted + local * (self.drives @ source))
        coupling = c.tau[-1] * (self.areas @ local)
        mass = (base + coupling * before[-1]) / (1 - coupling * c.column[-1])
        extra = c.column * mass
        return State(
            j, np.array(rates), source, before + extra, extra, emitted, local, mass
        )

    def old_point(self, p, s, change=False):
        core = self.frozen.core
        c = self.frozen.colors[s.j]
        flags = np.array([inside(h.paper, p) for h in core.holes], int)
        a = c.rp / (1 - c.rp * (c.sigma - flags @ c.tau))
        return (
            a * (flags @ (c.tau * s.extra))
            if change
            else a * (core.old.receive(p) @ s.source + flags @ (c.tau * s.means))
        )

    def new_point(self, p, s):
        i = next((i for i, b in enumerate(self.cells) if inside(b, p)), None)
        if i is None:
            return 0.0
        c = self.frozen.colors[s.j]
        return s.emitted[i] + s.local[i] * (
            self.frozen.core.old.receive(p) @ s.source + c.tau[-1] * s.means[-1]
        )

    def old_region(self, clip, s, change=False):
        core = self.frozen.core
        c = self.frozen.colors[s.j]
        b = core.old.g.P if clip is None else meet(clip, core.old.g.P)
        if b is None:
            return 0.0
        value = (
            0.0
            if change
            else c.a
            * ((core.whole if b == core.old.g.P else core.old.projected(b)) @ s.source)
        )
        for i, cell in enumerate(core.cells):
            v = meet(cell, b)
            if v:
                if not change:
                    read = core.supplies[i] if v == cell else core.old.projected(v)
                    value += (c.local[i] - c.a) * (read @ s.source)
                bias = s.extra if change else s.means
                value += c.local[i] * float(area(v)) * (core.active[i] @ (c.tau * bias))
        return value

    def new_region(self, clip, s):
        if clip is None:
            return s.mass
        total = 0
        c = self.frozen.colors[s.j]
        for i, cell in enumerate(self.cells):
            v = meet(cell, clip)
            if v:
                read = (
                    self.drives[i] if v == cell else self.frozen.core.old.projected(v)
                )
                total += s.local[i] * (read @ s.source) + float(area(v)) * (
                    s.emitted[i] + s.local[i] * c.tau[-1] * s.means[-1]
                )
        return total

    def wall(self, w, q, s, change=False):
        f = self.frozen
        old = f.core.old
        c = f.colors[s.j]

        def at(p):
            return (
                self.old_point(p, s, change)
                if inside(old.g.P, p)
                else self.new_point(p, s)
            )

        def integral(clip):
            return self.old_region(clip, s, change) + self.new_region(clip, s)

        def mix(w, p, K):
            total = 0
            for i, h in enumerate(f.core.holes):
                if inside(h.wall, w) and (
                    inside(h.paper, p) or (i == 1 and inside(f.slot, p))
                ):
                    v = s.extra if change else s.means
                    total += c.scales[i] * h.k / K * (v[i] - at(p))
            return total

        return old.wall_ray(
            w, q, np.zeros(4) if change else s.rates, s.j, at, integral, mix
        )


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from flint import ctx

    data = scene()
    geom = arrangement["native_aperture"]()
    prep = aperture(geom)
    with ctx.workprec(270), mp.workdps(55):
        source = LampMoments.compile(compact_edges(prepared=prep), data)
        t = perf_counter_ns()
        f = Frozen.compile(data, geom, prep, source)
        cold = (perf_counter_ns() - t) / 1e6
        assert np.linalg.matrix_rank(f.core.active) == 2
        choices = (
            ((box(("-.652", "-.625"), ("2.028", "2.055")), 0.87),),
            (
                (box(("-.650", "-.636"), ("2.030", "2.061")), 0.88),
                (box(("-.636", "-.616"), ("2.030", "2.045")), 0.65),
            ),
        )
        oldp = (Fr("-.590"), Fr("2.037"))
        oldclip = box(("-.599", "-.58"), ("2.03", "2.04"))
        for i, cells in enumerate(choices):
            t = perf_counter_ns()
            face = Matte.attach(f, cells)
            newtime = (perf_counter_ns() - t) / 1e6
            p = mids(face.cells[0])
            x = tuple(((a + t) / 2, (b + t) / 2) for t, (a, b) in zip(p, face.cells[0]))
            cap = mids(f.core.holes[1].wall)
            wq = (*[u - v for u, v in zip(p, cap)], f.core.old.g.gap)
            for j, gain, drive in product(range(3), (0.35, 0.73), (0, 1)):
                c = f.colors[j]
                rates = (
                    [float(data["rgb"][j]), 0, 0, 0]
                    if not drive
                    else [13.0, 8.0, 0.12, 0.07]
                )
                emission = np.full(len(cells), 0.0 if not drive else 0.03)
                s = face.settle(j, rates, gain, emission)
                # Fresh simultaneous old and new per-cell unknowns, plus no precomputed port response.
                E = np.vstack((f.core.active, np.tile([0, 1], (len(cells), 1))))
                ars = np.r_[f.core.areas, face.areas]
                rho = np.r_[np.full(len(f.core.cells), c.rp), gain * face.materials]
                K = E @ np.diag(c.tau / f.measures) @ E.T
                mat = (
                    np.diag(1 - rho * (c.sigma - E @ c.tau)) - (rho * ars)[:, None] * K
                )
                rhs = (
                    rho * (np.vstack((f.core.supplies, face.drives)) @ s.source)
                    + ars * np.r_[np.zeros(len(f.core.cells)), emission]
                )
                direct = np.linalg.solve(mat, rhs)
                assert np.allclose(
                    E.T @ direct / f.measures, s.means, rtol=2e-14, atol=0
                )
                assert np.isclose(
                    sum(direct[-len(cells) :]), s.mass, rtol=2e-14, atol=0
                )
                assert np.isclose(
                    face.new_region(face.frozen.slot, s), s.mass, rtol=2e-14, atol=0
                )
                if j == 0 and gain == 0.73 and not drive:
                    baseline = face.settle(j, rates, 0.0, np.zeros(len(cells)))
                    oldwall = face.wall(cap, wq, baseline)
                    assert np.isclose(
                        face.wall(cap, wq, s) - oldwall,
                        face.wall(cap, wq, s, True),
                        rtol=2e-13,
                        atol=0,
                    )
                    ray = tuple(
                        a - b
                        for a, b in zip(
                            f.core.old.bulb.position, (*cap, f.core.old.bulb.wall_z)
                        )
                    )
                    old_escape = face.wall(cap, ray, baseline)
                    assert np.isclose(
                        face.wall(cap, ray, s) - old_escape,
                        face.wall(cap, ray, s, True),
                        rtol=2e-12,
                        atol=0,
                    )
                if j == 0 and gain == 0.73 and not drive:
                    m = face.old_point(oldp, s, True)
                    assert 0 < m < face.old_point(oldp, s)
                    print(
                        "shape, install ms, true new point/clip, hidden old point/change/clip change, native wall/change",
                        i,
                        newtime,
                        face.new_point(p, s),
                        face.new_region(x, s),
                        face.old_point(oldp, s),
                        m,
                        face.old_region(oldclip, s, True),
                        face.wall(cap, wq, s),
                        face.wall(cap, wq, s, True),
                    )
            ts = []
            for _ in range(251):
                start = perf_counter_ns()
                face.settle(0, [18, 3, 0.2, 0.1], 0.6, np.zeros(len(cells)))
                ts.append((perf_counter_ns() - start) / 1e3)
            tracemalloc.start()
            face.settle(0, [18, 3, 0.2, 0.1], 0.6, np.zeros(len(cells)))
            _, pk = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            print("frozen 2x2 core ms, scalar gain update us/B", cold, median(ts), pk)


if __name__ == "__main__":
    verify()
