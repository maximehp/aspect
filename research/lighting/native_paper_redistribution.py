"""Give part of the native wall's retraced power a nonlocal, reciprocal matte return."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import pairwise, product
from math import pi

import numpy as np

from .clipped_lamp_moments import LampMoments
from .native_paper_umbra import area, inside
from .native_wall_outline import aperture, compact_edges
from .ordinary_paper_angular_wall import AngularWall, square
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, meet, mids
from .studio_lamp_certificate import scene


@dataclass(frozen=True)
class Opening:
    wall: tuple
    paper: tuple
    k: float

    @classmethod
    def select(cls, old, W, P):
        h = old.g.gap
        assert meet(old.g.W, W) == W and any(
            meet(support, P) == P for support in (old.g.P, *old.reservations)
        )
        d = sum(max((x - y) ** 2 for x, y in product(a, b)) for a, b in zip(W, P))
        assert d <= (old.cap * h) ** 2
        return cls(W, P, float(h * h / (h * h + d) ** 2) / pi)


@dataclass(frozen=True)
class Response:
    side: int
    gain: float
    rates: np.ndarray
    weights: np.ndarray
    a: float
    local: np.ndarray
    coupling: np.ndarray
    means: np.ndarray
    offsets: np.ndarray
    reference: float
    loss: np.ndarray


@dataclass(frozen=True)
class Mixing:
    old: AngularWall
    holes: tuple
    cells: tuple
    areas: np.ndarray
    active: np.ndarray
    supplies: np.ndarray
    whole: np.ndarray

    @classmethod
    def install(cls, old, holes, whole):
        if any(meet(a.wall, b.wall) for i, a in enumerate(holes) for b in holes[:i]):
            raise ValueError("Selected wall coatings overlap")
        bounds = [sorted({u for h in holes for u in h.paper[k]}) for k in range(2)]
        cells = []
        membership = []
        supplies = []
        for a, b in product(pairwise(bounds[0]), pairwise(bounds[1])):
            cell = (a, b)
            state = [inside(h.paper, mids(cell)) for h in holes]
            if any(state):
                cells.append(cell)
                membership.append(state)
                supplies.append(old.projected(cell))
        return cls(
            old,
            holes,
            tuple(cells),
            np.array([float(area(c)) for c in cells]),
            np.array(membership, int),
            np.array(supplies),
            whole,
        )

    def settle(self, rates, j, gain, shares):
        if (
            any(not 0 <= a <= 1 for a in shares)
            or not 0 <= gain <= 1
            or len(shares) != len(self.holes)
        ):
            raise ValueError("One passive mixing weight is required for each opening")
        rw = float(self.old.g.wall_rgb[j])
        rp = gain * float(self.old.g.paper_rgb[j])
        scales = rw * float(1 - self.old.budget) * np.array(shares)
        tau = scales * np.array([p.k * float(area(p.wall)) for p in self.holes])
        sigma = (
            rw * float(1 - self.old.budget) * self.old.cap**2 / (1 + self.old.cap**2)
        )
        a = rp / (1 - rp * sigma)
        local = rp / (1 - rp * (sigma - self.active @ tau))
        weights = np.array(rates) * np.array([rw, rw, 1, 1])
        supplies = self.supplies @ weights
        reference = sum(supplies) / sum(self.areas)
        centered = supplies - self.areas * reference
        m0 = self.active.T @ (local * centered)
        gram = self.active.T @ ((local * self.areas)[:, None] * self.active)
        measures = np.array([float(area(p.paper)) for p in self.holes])
        shift = np.linalg.solve(np.diag(measures) - gram * tau[None, :], m0)
        means = shift + a * reference
        offsets = local * (self.active @ (tau * shift))
        return Response(
            j,
            gain,
            np.array(rates),
            weights,
            a,
            local,
            scales,
            means,
            offsets,
            reference,
            self.active @ tau,
        )

    def point(self, p, state):
        drive = self.old.receive(p) @ state.weights
        hit = [inside(h.paper, p) for h in self.holes]
        if not any(hit):
            return state.a * drive
        i = next(i for i, row in enumerate(self.active) if all(row == hit))
        return (
            state.a * state.reference
            + state.local[i] * (drive - state.reference)
            + state.offsets[i]
        )

    def region_change(self, clip, s):
        if all(meet(clip, h.paper) == h.paper for h in self.holes):
            return 0.0
        total = 0
        for i, c in enumerate(self.cells):
            b = meet(c, clip)
            if b:
                read = self.supplies[i] if b == c else self.old.projected(b)
                measure = float(area(b))
                total += s.offsets[i] * measure - s.local[i] * s.a * s.loss[i] * (
                    read @ s.weights - s.reference * measure
                )
        return total

    def region(self, clip, s):
        base = self.whole if clip == self.old.g.P else self.old.projected(clip)
        return s.a * (base @ s.weights) + self.region_change(clip, s)

    def wall(self, w, q, s):
        old = self.old
        g = old.g
        result = old.wall(w, q, s.rates, s.side, self.whole, s.gain)
        slopes = tuple(v / q[2] for v in q[:2])
        p = tuple(a + g.gap * b for a, b in zip(w, slopes))
        rw = float(g.wall_rgb[s.side])
        ss = sum(v * v for v in slopes)
        if inside(g.P, p):
            if ss <= old.cap**2:
                new = self.point(p, s)
                result += (
                    rw
                    * float(1 - old.budget)
                    * (new - s.a * (old.receive(p) @ s.weights))
                )
                K = 1 / (pi * float(g.gap) ** 2 * float(1 + ss) ** 2)
                for i, h in enumerate(self.holes):
                    if inside(h.wall, w) and inside(h.paper, p):
                        result += s.coupling[i] * h.k / K * (s.means[i] - new)
        else:
            H = old.bulb.position[2] - old.bulb.wall_z
            lamp = tuple((v - x) / H for v, x in zip(old.bulb.position, w))
            if sum((a - b) ** 2 for a, b in zip(slopes, lamp)) <= old.budget:
                change = self.region_change(g.P, s) * old.base
                for width, weight in old.bands:
                    b = meet(g.P, square(w, width))
                    if b:
                        change += weight * self.region_change(b, s)
                result += rw * change
        return result


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from flint import ctx

    data = scene()
    geom = arrangement["native_aperture"]()
    with ctx.workprec(265), mp.workdps(55):
        prep = aperture(geom)
        edges = compact_edges(prepared=prep)
        old = AngularWall.compile(data, geom, prep, LampMoments.compile(edges, data))
        whole = old.projected(old.g.P)
        windows = (
            (
                box(("-.61", "-.57"), ("1.855", "1.895")),
                box(("-.607", "-.578"), ("1.86", "1.91")),
            ),
            (
                box(("-.568", "-.528"), ("1.875", "1.915")),
                box(("-.593", "-.54"), ("1.88", "1.916")),
            ),
        )
        holes = tuple(Opening.select(old, *s) for s in windows)
        tick = perf_counter_ns()
        owner = Mixing.install(old, holes, whole)
        cold = (perf_counter_ns() - tick) / 1e6
        assert np.linalg.matrix_rank(owner.active) == 2
        pts = [
            (Fr(a), Fr(b))
            for a, b in (("-.604", "1.87"), ("-.583", "1.90"), ("-.544", "1.91"))
        ]
        clip = box(("-.60", "-.57"), ("1.875", "1.904"))
        ratesets = [[30, 0, 0, 0], [0, 0, 1, 0], [11, 7, 0.2, 0.17]]
        for j, gain, rates in product(range(3), (0.45, 1.0), ratesets):
            s = owner.settle(rates, j, gain, [0.9, 0.72])
            off = owner.settle(rates, j, gain, [0, 0])
            # Reassemble without the two spatial-mean elimination. Keep a separate
            # unknown for the integrated radiance on every physical intersection cell.
            rw = float(old.g.wall_rgb[j])
            rp = float(old.g.paper_rgb[j]) * gain
            sigma = rw * float(1 - old.budget) * old.cap**2 / (1 + old.cap**2)
            tau = s.coupling * np.array([p.k * float(area(p.wall)) for p in holes])
            cross = (
                owner.active
                @ np.diag(tau / np.array([float(area(p.paper)) for p in holes]))
                @ owner.active.T
            )
            eq = (
                np.diag(1 - rp * (sigma - owner.active @ tau))
                - rp * owner.areas[:, None] * cross
            )
            mass = np.linalg.solve(eq, rp * (owner.supplies @ s.weights))
            assert np.allclose(
                owner.active.T @ mass,
                s.means * [float(area(h.paper)) for h in holes],
                atol=0,
                rtol=3e-14,
            )
            # Replacing a conservative redistribution preserves the integral on the union.
            delta = s.offsets * owner.areas - s.local * s.a * s.loss * (
                (owner.supplies @ s.weights) - s.reference * owner.areas
            )
            assert abs(sum(delta)) <= 2e-13 * sum(abs(delta)), (rates, j, gain, delta)
            if j == 0 and gain == 1:
                before = [owner.point(p, off) for p in pts]
                after = [owner.point(p, s) for p in pts]
                if rates == ratesets[0]:
                    print(
                        "red native local-to-mixed, clip change, both mean returns",
                        before,
                        after,
                        owner.region_change(clip, s),
                        s.means,
                    )
                    p = pts[1]
                    w = mids(holes[0].wall)
                    q = (*[u - v for u, v in zip(p, w)], old.g.gap)
                    ray = tuple(
                        a - b for a, b in zip(old.bulb.position, (*w, old.bulb.wall_z))
                    )
                    print(
                        "native wall A and source-direction absolute",
                        owner.wall(w, q, s),
                        owner.wall(w, ray, s),
                    )
                else:
                    print(
                        "different drive native fractional changes",
                        [(b - a) / a for a, b in zip(before, after)],
                    )
        print(
            "patch k, affected area & original integrated retro fraction removed at a point",
            [p.k for p in holes],
            [float(area(p.paper)) for p in holes],
            tau,
        )
        times = []

        def update():
            return owner.settle([15, 5, 0.1, 0.12], 0, 0.8, [0.5, 0.9])

        for _ in range(151):
            start = perf_counter_ns()
            update()
            times.append((perf_counter_ns() - start) / 1e3)
        tracemalloc.start()
        update()
        _, pk = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(
            "cells, geometry ms, edit us / traced B",
            len(owner.cells),
            cold,
            median(times),
            pk,
        )


if __name__ == "__main__":
    verify()
