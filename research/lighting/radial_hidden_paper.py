"""Two shared matte-region reads returned by independently chosen hidden-paper patches."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import pairwise, product
from math import pi

import mpmath as mp
import numpy as np
from flint import ctx

from .bare_radial_receiver import direction, domain
from .native_paper_umbra import area
from .native_wall_outline import compact_edges
from .native_wall_quadratic import Pair
from .planar_native_umbra import arrangement
from .radial_region_feedback import RegionWall
from .studio_lamp_certificate import scene


def box(x, y):
    return tuple(tuple(Fr(q) for q in t) for t in (x, y))


def inside(p, b):
    return all(l <= v <= h for v, (l, h) in zip(p, b))


def mids(b):
    return tuple((l + h) / 2 for l, h in b)


def meet(*regions):
    b = tuple(
        (max(s[0] for s in axis), min(s[1] for s in axis)) for axis in zip(*regions)
    )
    return b if all(l < h for l, h in b) else None


def area_of(*regions):
    b = meet(*regions)
    return area(b) if b else Fr(0)


@dataclass(frozen=True)
class Patch:
    native: tuple
    footprint: tuple
    coefficient: float
    gap: Fr
    lamp: tuple

    @classmethod
    def select(cls, wall, g, Q, R):
        assert meet(Q, g.P) == Q and meet(R, domain) == R
        low_eta = min(-wall.geometry(p)[1] for p in product(*Q))
        distmax = Fr(0)
        for p, (r, z) in product(product(*Q), product(*R)):
            tx, ty = (l + k * r for l, k in zip(wall.old.lamp, direction))
            dx, dy = tx - p[0], ty - p[1]
            dz = g.gap - z
            assert dx > 0 and dy > 0 and dz > 0
            # A clockwise quarter turn maps these slopes entirely below the native wall.
            assert p[1] - g.gap * dx / dz < g.W[1][0]
            distmax = max(distmax, dx * dx + dy * dy + dz * dz)
        assert low_eta > 0
        k = float((g.gap - R[1][1]) * low_eta / distmax**2) / pi
        return cls(Q, R, k, g.gap, wall.old.lamp)

    def physical(self, p, t):
        r, z = t
        delta = tuple(l + k * r - u for l, k, u in zip(self.lamp, direction, p))
        eta = direction[0] * (p[1] - self.lamp[1]) - direction[1] * (
            p[0] - self.lamp[0]
        )
        gap = self.gap - z
        return float(gap * (-eta) / (sum(d * d for d in delta) + gap**2) ** 2) / pi

    def hidden(self, p, t, mean, point, reflectance):
        if not inside(p, self.native) or not inside(t, self.footprint):
            raise ValueError("The selected ray must lie in the certified paper port")
        g = self.coefficient / self.physical(p, t)
        return reflectance * g * mean / 2, reflectance * point / 2


@dataclass(frozen=True)
class PaperFeedback:
    wall: RegionWall
    patches: tuple
    records: tuple
    cells: tuple
    membership: np.ndarray
    areas: np.ndarray
    drive: np.ndarray
    paint: np.ndarray
    index: np.ndarray

    @classmethod
    def install(cls, wall, patches, materials):
        records = tuple(dict.fromkeys(p.footprint for p in patches))
        # Only true physical material and acceptance boundaries create a cell.
        boxes = [*records, *(b for b, _ in materials)]
        axes = [sorted({a for b in boxes for a in b[k]}) for k in range(2)]
        cells = []
        paint = []
        membership = []
        drives = []
        for u, v in product(pairwise(axes[0]), pairwise(axes[1])):
            b = (u, v)
            x = mids(b)
            material = [a for shape, a in materials if inside(x, shape)]
            if not material:
                continue
            if len(material) != 1:
                raise ValueError("Overlapping matte materials")
            cells.append(b)
            paint.append(material[0])
            membership.append([int(inside(x, R)) for R in records])
            drives.append(wall.rectangle_drives(b))
        return cls(
            wall,
            patches,
            records,
            tuple(cells),
            np.array(membership),
            np.array([float(area(b)) for b in cells]),
            np.array(drives),
            np.array(paint, float),
            np.array([records.index(p.footprint) for p in patches]),
        )

    def settle(self, rates, gain, paper_gains, j):
        rw = float(self.wall.old.rgb[j])
        sigma = rw * self.wall.old.mass
        a = gain * self.paint
        local = a / (1 - a * sigma)
        supply = local * (self.drive @ rates) * rw
        weights = np.zeros(len(self.records))
        for i, p, rp in zip(self.index, self.patches, paper_gains):
            weights[i] += (
                rp * p.coefficient * float(area(p.native) / area(p.footprint)) / 2
            )
        A = self.membership
        gram = A.T @ ((self.areas * local)[:, None] * A)
        mass = np.linalg.solve(
            np.eye(len(weights)) - gram * weights[None, :], A.T @ supply
        )
        delta = local * (A @ (weights * mass))
        return mass, delta, supply, local, weights

    def view(self, clip, rates, j, local, delta):
        value = 0.0
        for b, a, y in zip(self.cells, local, delta):
            clipped = meet(b, clip)
            if clipped is not None:
                value += (
                    a
                    * float(self.wall.old.rgb[j])
                    * (self.wall.rectangle_drives(clipped) @ rates)
                    + float(area(clipped)) * y
                )
        return value


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from sympy import Matrix

    data = scene()
    g = Pair.compile(data)
    geom = arrangement["native_aperture"]()
    with ctx.workprec(285), mp.workdps(60):
        w = RegionWall.freeze(data, geom, compact_edges(geom))
        r1 = box(("8.34", "8.416"), (".016", ".024"))
        r2 = box(("8.38", "8.46"), (".016", ".024"))
        captures = (r1, r2, r1)
        pigments = (
            box((".75", "1.08"), (".98", "1.35")),
            box((".35", ".72"), ("1.20", "1.65")),
            box(("-.54", ".12"), ("1.10", "1.62")),
        )
        mattes = (
            (box(("8.34", "8.4"), (".016", ".024")), 0.91),
            (box(("8.4", "8.46"), (".016", ".024")), 0.62),
        )
        clip = box(("8.355", "8.445"), (".017", ".023"))
        rates = np.array([30.0, 19.5])
        with ctx.workprec(160):
            patches = []
            costs = []
            for q, b in zip(pigments, captures):
                start = perf_counter_ns()
                patches.append(Patch.select(w, g, q, b))
                costs.append((perf_counter_ns() - start) / 1e3)
            start = perf_counter_ns()
            S = PaperFeedback.install(w, tuple(patches), mattes)
            cold = (perf_counter_ns() - start) / 1e6
            raw = Matrix(S.membership[:, S.index].tolist())
            assert raw.rank() == 2 and raw[:, 0] == raw[:, 2]
            p = (Fr("8.393"), Fr(".02"))
            cell = next(i for i, b in enumerate(S.cells) if inside(p, b))
            f = w.point_drives(p)
            out = []
            for j in range(3):
                for gain in (0.46, 1):
                    rp = np.array([float(g.paper_rgb[j]) * a for a in (0.8, 1.0, 0.9)])
                    m, d, supply, local, _ = S.settle(rates, gain, rp, j)
                    # Fresh cell equations retain all three individual optical returns.
                    lookup = S.membership[:, S.index]
                    B = np.zeros((len(S.cells), len(S.cells)))
                    for h, (P, R, a) in enumerate(zip(patches, captures, rp)):
                        read = lookup[:, h]
                        B += (
                            a
                            * P.coefficient
                            * float(area(P.native) / area(R))
                            / 2
                            * np.outer(read, read)
                        )
                    res = np.linalg.solve(
                        np.eye(len(S.cells)) - (local * S.areas)[:, None] * B, supply
                    )
                    assert np.allclose(res, supply + d * S.areas, atol=0, rtol=2e-14)
                    assert np.allclose(m, S.membership.T @ res, rtol=2e-14, atol=0)
                    val = local[cell] * float(w.old.rgb[j]) * (f @ rates) + d[cell]
                    view = S.view(clip, rates, j, local, d)
                    off = S.view(clip, rates, j, local, np.zeros_like(d))
                    diff = sum(float(area_of(b, clip)) * x for b, x in zip(S.cells, d))
                    assert abs((view - off) / diff - 1) < 2e-9 and min(d) > 0
                    pa, pb = patches[0].hidden(
                        mids(pigments[0]), p, m[0] / float(area(r1)), val, rp[0]
                    )
                    assert pa > 0 and pb > 0
                    # Every lit-wall escape direction has the same increment from the changed cells.
                    point = (Fr(1), Fr(1, 4))
                    reverse = float(w.old.rgb[j]) * sum(
                        w.reverse_constant(point, b) * y for b, y in zip(S.cells, d)
                    )
                    assert reverse > 0
                    if j == 0 and gain == 1:
                        out = [val, d[cell], view, diff, pa, pb, reverse]

            # Independently reconstruct the projected measure of the smooth
            # paper-to-slot return from actual world normals and area elements.
            gx, gw = np.polynomial.legendre.leggauss(8)
            for patch in patches:

                def axis(span):
                    a, b = map(float, span)
                    return zip((a + b + (b - a) * gx) / 2, (b - a) * gw / 2)

                t = mids(patch.footprint)
                r, z = t
                target = np.array(
                    [float(l + e * r) for l, e in zip(w.old.lamp, direction)]
                    + [float(z)]
                )
                normal = np.array([float(direction[1]), -float(direction[0]), 0])
                measured = 0.0
                for (x, wx), (y, wy) in product(
                    axis(patch.native[0]), axis(patch.native[1])
                ):
                    d = np.array([x, y, float(g.gap)]) - target
                    k = (-np.array([0, 0, -1]) @ d) * (normal @ d) / (pi * (d @ d) ** 2)
                    gp = patch.coefficient / patch.physical((x, y), t)
                    assert 0 < gp <= 1 and k > 0
                    measured += wx * wy * k * gp
                assert np.isclose(
                    measured,
                    patch.coefficient * float(area(patch.native)),
                    rtol=3e-15,
                    atol=0,
                )

            def update():
                return S.settle(rates, 0.82, np.array([0.70, 0.85, 0.77]), 0)

            ts = []
            for _ in range(301):
                start = perf_counter_ns()
                update()
                ts.append((perf_counter_ns() - start) / 1e3)
            tracemalloc.start()
            update()
            _, pk = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            print(
                "three patch bounds, geometric selection us, new region compilation ms",
                [p.coefficient for p in patches],
                costs,
                cold,
            )
            print(
                "physical regions / paper patches / independent exchanged region functions",
                len(S.cells),
                len(patches),
                raw.rank(),
            )
            print(
                "red paper-coupled point, increment, clip, increment, hidden diffuse, hidden diverted image, wall escape increment",
                out,
            )
            print(
                "point return fraction, edit us / traced B",
                out[1] / out[0],
                median(ts),
                pk,
            )


if __name__ == "__main__":
    verify()
