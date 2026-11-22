"""Throughput of continuous localized recovery at the existing physical transmitting disk."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import prod

import mpmath as mp

from .native_residual_disk import Front, Reflector
from .studio_lamp_certificate import scene
from .tent_rectangle_endpoints import precise_coupling, tent_field
from .uniform_wall_exitance import mass


@dataclass(frozen=True)
class Local:
    parent: Front
    half: object
    c: float
    strength: float
    D: tuple
    wall_to_paper: object
    limiting: str

    @property
    def radius(self):
        return self.parent.radius

    @classmethod
    def freeze(cls, old, half):
        g = old.g
        ctr = old.center[:2]
        assert all(a < z - half < z + half < b for (a, b), z in zip(g.W, ctr))
        # E fits in the already certified projected mount x/y rectangle. Window
        # visibility at the wall endpoint is checked separately from the sleeve.
        assert half <= F(1, 10)
        gap = g.gap
        clearance = ctr[0] - half - g.P[0][1]
        assert clearance > 0
        area = half**2
        upper = area * gap**2 / (3 * (gap**2 + clearance**2) ** 2)
        c = F(6, 5) * upper / (1 / max(g.paper_rgb) - 1)

        def view(x, y):
            with mp.workdps(43):
                return float(tent_field(ctr, (half, half), gap, (x, y)))

        AP, AW = (prod(b - a for a, b in box) for box in (g.P, g.W))
        full = mass(
            tuple(tuple(map(float, l)) for l in g.P),
            tuple(tuple(map(float, l)) for l in g.W),
            float(gap),
        )
        with mp.workdps(43):
            overlap = float(precise_coupling(ctr, (half, half), g.P, gap))
        D = tuple(
            float(c**2 * (AW / rw + AP / rp) + 2 * c * area / rw + 4 * area / (9 * rw))
            - 2 * float(c**2) * full
            - 2 * float(c) * overlap
            for rp, rw in zip(g.paper_rgb, g.wall_rgb)
        )
        # Bound directional density separately where the tent can emit a large
        # change. Everything outside its true support uses the global certificate.
        zmin = gap / 2 - old.radius * old.nx
        s = min(
            old.nx * (ctr[0] - x) + old.nz * (old.center[2] - z)
            for box, z in ((g.W, 0), (g.P, gap))
            for x in box[0]
        )
        global_k = zmin * s / (4 * 8**4)
        local_k = (
            zmin
            * (old.nz * gap / 2 - old.nx * half)
            / (4 * (old.radius + 2 * half + gap / 2) ** 4)
        )
        bounds = {
            "remote": global_k * min(*g.paper_rgb, *g.wall_rgb) / (8 * c),
            "local": local_k * min(g.wall_rgb) / (8 * (1 + c)),
            "back": 1
            / (
                81
                * (
                    c * (AP / min(g.paper_rgb) + AW / min(g.wall_rgb))
                    + area / min(g.wall_rgb)
                )
            ),
        }
        limit = min(bounds, key=bounds.get)
        return cls(old, half, float(c), float(bounds[limit] / 2), D, view, limit)

    def shape(self, p):
        return prod(
            max(0.0, 1 - abs(x - float(v)) / float(self.half))
            for x, v in zip(p, self.parent.center)
        )

    def trial(self, p, paper=True):
        return self.c + (0.0 if paper else self.shape(p))

    def residual(self, p, paper, j):
        g = self.parent.g
        if paper:
            return self.c * (
                1 / float(g.paper_rgb[j]) - g.wall_to_paper(*p)
            ) - self.wall_to_paper(*p)
        return self.trial(p, False) / float(g.wall_rgb[j]) - self.c * g.paper_to_wall(
            *p
        )

    def front_lobe(self, t, p, paper, j):
        return self.residual(p, paper, j) / self.parent.kernel(t, p, paper)

    def uniform(self, j):
        return self.c * self.parent.uniform(j) + float(
            self.half**2 / self.parent.g.wall_rgb[j]
        )


def verify():
    from itertools import pairwise

    from scipy.integrate import dblquad

    from .studio_lamp_certificate import rectangles

    data = scene()
    old = Front.freeze(data)
    face = Reflector(
        0.012, -0.008, 0.11, 5 / 13, 12 / 13, ((-0.026, 0.021), (-0.014, 0.024)), 4.0
    )
    original = face.prepare(old)
    b = 0.0960636367784660607 * float(data["rgb"][0])
    _, m0 = original.settle(b, 0.7, 0)
    AW = float(prod(y - x for x, y in old.g.W))
    for width in (F(2, 25), F(1, 50), F(1, 200), F(1, 400), F(1, 1000), F(1, 2000)):
        L = Local.freeze(old, width)
        box = tuple((x - width, x + width) for x in old.center[:2])
        assert rectangles(data, box)["window-above"] == "blocked"
        A = face.prepare(L)
        E = tuple(map(float, old.center[:2]))
        C, m = A.settle(L.c * b, 0.7, 0)
        _, um = A.settle(L.uniform(0), 0.7, 0)
        # Evaluate input and output separately so a faint extended effect is
        # not confused with the peak on a millimetre-sized face region.
        print(
            "halfwidth / limiter / strength / c / lamp peak, paper, wall integral / peak ratio / uniform peak",
            float(width),
            L.limiting,
            L.strength,
            L.c,
            m * L.trial(E, False),
            m * L.c,
            m * (AW * L.c + float(width**2)),
            m * L.trial(E, False) / m0,
            um * L.trial(E, False),
            flush=True,
        )
        assert L.residual(E, False, 0) > 0
        for p in ((1.1, 2.0), (-0.45, 1.17)):
            h = float(old.g.gap)

            def row(v, u, p=p, h=h, width=float(width), E=E):
                from math import pi

                dx, dy = (E[0] - p[0]) + width * u, (E[1] - p[1]) + width * v
                return (
                    width**2
                    * (1 - abs(u))
                    * (1 - abs(v))
                    * h
                    * h
                    / (pi * (h * h + dx * dx + dy * dy) ** 2)
                )

            ref = sum(
                dblquad(row, l, r, b, t, epsabs=1e-20)[0]
                for l, r in pairwise((-1, 0, 1))
                for b, t in pairwise((-1, 0, 1))
            )
            assert abs(ref - L.wall_to_paper(*p)) < 2e-13 * ref + 1e-24
            assert (
                L.c * (1 / float(old.g.paper_rgb[0]) - old.g.wall_to_paper(*p)) - ref
                > 0
            )
        assert C >= L.c * b


if __name__ == "__main__":
    verify()
