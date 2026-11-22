"""A continuum of reciprocal hidden responses on both native finite rectangles."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import product
from math import prod

from .native_continuous_shutter import Closed, G, Square, Z
from .native_residual_disk import Reflector
from .native_wall_quadratic import rectangle_field
from .studio_lamp_certificate import rectangles, scene


@dataclass(frozen=True)
class Patch:
    starts: tuple
    spans: tuple
    sign: int
    swap: bool

    def box(self, s, t):
        axes = (t, s) if self.swap else (s, t)
        return tuple(
            tuple(sorted((a, a + b * z)))
            for a, b, z in zip(self.starts, self.spans, axes)
        )

    def coords(self, x):
        c = tuple(
            (v - float(a)) / float(b) for v, a, b in zip(x, self.starts, self.spans)
        )
        return c[::-1] if self.swap else c

    def clip(self, box):
        low = self.coords(tuple(a for a, _ in box))
        high = self.coords(tuple(b for _, b in box))
        return tuple(
            (max(0.0, min(a, b)), min(1.0, max(a, b))) for a, b in zip(low, high)
        )


@dataclass(frozen=True)
class Paired(Square):
    wall_patches: tuple
    paper_patches: tuple

    @classmethod
    def freeze(cls, data):
        base = Square.freeze(data)
        g = base.pose.g
        cx = base.center[0]
        cy = sum(g.W[1]) / 2
        paper = ((Fr(19, 50), Fr(1, 2)), (Fr(52, 25), Fr(217, 100)))

        def patch(box, sx, sy, sign, swap):
            starts = tuple(
                a if s == 1 else 2 * c - a
                for (a, b), s, c in zip(box, (sx, sy), (cx, cy))
            )
            return Patch(
                starts,
                tuple(s * (b - a) for (a, b), s in zip(box, (sx, sy))),
                sign,
                swap,
            )

        walls = tuple(patch(base.patch, sx, 1, sx, False) for sx in (-1, 1))
        papers = tuple(
            patch(paper, sx, sy, sy, True) for sx, sy in product((-1, 1), repeat=2)
        )
        from itertools import combinations

        for copies, bounds in ((walls, g.W), (papers, g.P)):
            boxes = [p.box(1, 1) for p in copies]
            assert all(
                all(a < l < r < b for (l, r), (a, b) in zip(box, bounds))
                for box in boxes
            )
            assert all(
                any(r < bot or top < l for (l, r), (bot, top) in zip(A, B))
                for A, B in combinations(boxes, 2)
            )
        assert all(
            rectangles(data, p.box(1, 1))["print-paper"] == "blocked" for p in walls
        )
        eps = Fr(1, 50)
        assert (1 - eps) > max(g.paper_rgb) * (1 + Fr(1, 20))
        assert (1 - Fr(1, 20)) > max(g.wall_rgb) * (1 + eps)
        ap = prod(b - a for a, b in paper)
        beta = tuple(
            old + float(4 * eps**2 * ap / rp) for old, rp in zip(base.beta, g.paper_rgb)
        )
        return cls(
            base.pose,
            base.width,
            base.patch,
            base.center,
            base.patch_area,
            base.D0,
            beta,
            base.strength,
            walls,
            papers,
        )

    def pieces(self, paper):
        return (0.02, self.paper_patches) if paper else (0.05, self.wall_patches)

    def window_label(self, x, paper):
        eps, copies = self.pieces(paper)
        for p in copies:
            s, t = p.coords(x)
            if 0 <= s <= 1 and 0 <= t <= 1:
                return eps * p.sign, s, t
        return 0.0, 0.0, 0.0

    def residual(self, label, x, paper, ch):
        g = self.pose.g
        w, u, v = self.window_label(x, paper)
        val = (1 + w * (u <= label[0] and v <= label[1])) / float(
            (g.paper_rgb if paper else g.wall_rgb)[ch]
        )
        base = (g.wall_to_paper if paper else g.paper_to_wall)(*x)
        if not all(label):
            return val - base
        eps, copies = self.pieces(not paper)
        return (
            val
            - base
            - eps
            * sum(p.sign * rectangle_field(p.box(*label), g.gap)(*x) for p in copies)
        )

    def region(self, a, box, paper, drive):
        area = prod(r - l for l, r in box)
        total = area * (a.states[-1] @ drive)[Z]
        eps, copies = self.pieces(paper)
        for p in copies:
            (l, r), (b, t) = p.clip(box)
            if r <= l or t <= b:
                continue
            # (G f)'=Z(1)-Z(s). This reads the same field that lights the next face.
            difference = a.state(r, drive)[G] - a.state(l, drive)[G]
            total += (
                eps
                * p.sign
                * abs(float(prod(p.spans)))
                * (t - b)
                * (1 - (b + t) / 2)
                * difference
            )
        return a.gamma * total


def verify():
    from itertools import pairwise
    from time import perf_counter_ns

    from scipy.integrate import dblquad

    g = Paired.freeze(scene())
    A = Closed.prepare(
        g,
        Reflector(0.004, -0.003, 0.125, 0, 1, ((-0.046, 0.055), (-0.027, 0.039)), 5.0),
        0.58,
        -0.012,
        0.7,
    )
    drive = (30 * 0.0960636367784660607, 0.0)
    Pbox = ((0.355, 0.427), (2.071, 2.155))
    Wbox = ((-0.12, -0.021), (1.73, 1.82))
    for paper, B in ((True, Pbox), (False, Wbox)):
        copies = g.pieces(paper)[1]
        grid = []
        for j, (l, r) in enumerate(B):
            grid.append(
                sorted(
                    {
                        l,
                        r,
                        *(
                            float(v)
                            for p in copies
                            for v in p.box(1, 1)[j]
                            if l < v < r
                        ),
                    }
                )
            )
        ref = sum(
            dblquad(
                lambda y, x, paper=paper: A.old_change((x, y), paper, drive),
                l,
                r,
                b,
                t,
                epsabs=1e-36,
            )[0]
            for (l, r), (b, t) in product(pairwise(grid[0]), pairwise(grid[1]))
        )
        ts = perf_counter_ns()
        clipped = g.region(A, B, paper, drive)
        assert abs(clipped / ref - 1) < 3e-10
        print(
            "hidden clip P/W / red change / endpoint us",
            paper,
            clipped,
            (perf_counter_ns() - ts) / 1000,
        )
        vals = [
            A.old_change(
                tuple(
                    float(z) + float(k) * v
                    for z, k, v in zip(p.starts, p.spans, (0.31, 0.57))
                ),
                paper,
                drive,
            )
            for p in copies
        ]
        assert max(vals) > min(vals)
        print("mirror-related hidden reads", vals)
    # Kernel identity from independent integration over the actual native faces.
    label = (0.34, 0.76)
    label2 = (0.81, 0.49)
    geo = g.pose.g
    total = 0.0
    for paper, box in ((True, geo.P), (False, geo.W)):
        _eps, copies = g.pieces(paper)
        rev, others = g.pieces(not paper)
        views = [(p.sign, rectangle_field(p.box(*label), geo.gap)) for p in others]
        polygons = [p.box(*u) for u in (label, label2) for p in copies]
        cuts = [
            sorted(
                {
                    float(b),
                    float(t),
                    *(float(v) for pg in polygons for v in pg[j] if b < v < t),
                }
            )
            for j, (b, t) in enumerate(box)
        ]

        def density(y, x, paper=paper, views=views, rev=rev):
            w, s, t = g.window_label((x, y), paper)
            v1 = 1 + w * (s <= label[0] and t <= label[1])
            v2 = 1 + w * (s <= label2[0] and t <= label2[1])
            base = (geo.wall_to_paper if paper else geo.paper_to_wall)(x, y)
            return v2 * (
                v1 / float((geo.paper_rgb if paper else geo.wall_rgb)[0])
                - base
                - rev * sum(k * fn(x, y) for k, fn in views)
            )

        total += sum(
            dblquad(density, l, r, b, t, epsabs=2e-8, epsrel=2e-8)[0]
            for (l, r), (b, t) in product(pairwise(cuts[0]), pairwise(cuts[1]))
        )
    predicted = g.D0[0] + g.beta[0] * prod(map(min, zip(label, label2)))
    print("both native area balances, shared Gram", total, predicted)
    assert abs(predicted - total) < 4e-8


if __name__ == "__main__":
    verify()
