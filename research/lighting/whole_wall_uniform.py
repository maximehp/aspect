"""An everywhere scattering directional wall and native paper under whole-wall emission."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import pairwise, product
from math import pi, sqrt
from statistics import median
from time import perf_counter_ns

from .prepared_bilinear_crossing import CornerField
from .studio_lamp_certificate import ranges, scene


def overlap(x, p, r):
    return max(0, min(p[1], x + r) - max(p[0], x - r))


def spans(p, w, r):
    edges = sorted({*w, *(t for v in p for t in (v - r, v + r) if w[0] < t < w[1])})
    for a, b in pairwise(edges):
        f, g = overlap(a, p, r), overlap(b, p, r)
        if f or g:
            m = (g - f) / (b - a)
            yield (a, b), (f - a * m, m)


@dataclass(frozen=True)
class Wall:
    paper: tuple
    wall: tuple
    gap: object
    radii: tuple
    pieces: tuple
    direct: object
    returned: object
    incoming: object
    fraction: object
    p_gain: tuple
    w_gain: tuple

    @classmethod
    def compile(cls, data):
        rows = {s["id"]: s for s in data["sheets"]}
        P, W = (ranges(rows[k])[:2] for k in ("print-paper", "north-wall"))
        h = rows["print-paper"]["center"][2] - rows["north-wall"]["center"][2]
        distance = max(abs(a - b) for pe, we in zip(P, W) for a, b in product(pe, we))
        rs = [h]
        while rs[-1] < distance:
            rs.append(2 * rs[-1])
        pieces = []
        for j, r in enumerate(rs):
            for first, second in product(*(spans(p, w, r) for p, w in zip(P, W))):
                pieces.append(
                    (
                        tuple(s[0] for s in (first, second)),
                        tuple(s[1] for s in (first, second)),
                        Fr(1, 16**j),
                    )
                )

        def rect(box):
            return CornerField.compile(((box, ((1, 0), (1, 0)), 1),), h)

        p_gain, w_gain = (
            tuple(rows[k]["color"]) for k in ("print-paper", "north-wall")
        )
        return cls(
            P,
            W,
            h,
            tuple(rs),
            tuple(pieces),
            rect(W),
            CornerField.compile(pieces, h),
            rect(P),
            Fr(1, 32),
            p_gain,
            w_gain,
        )

    def weight(self, w):
        return (
            float(self.fraction)
            / (pi * float(self.gap) ** 2)
            * sum(
                float(overlap(w[0], self.paper[0], r) * overlap(w[1], self.paper[1], r))
                / 16**j
                for j, r in enumerate(self.radii)
            )
        )

    def profiles(self, p):
        s = self.direct(*map(float, p))
        t = (
            self.returned(*map(float, p))
            * float(self.fraction)
            / (pi * float(self.gap) ** 2)
        )
        return tuple(
            (float(rp) * s + sqrt((float(rp) * s) ** 2 + 4 * float(rp * rw) * t)) / 2
            for rp, rw in zip(self.p_gain, self.w_gain)
        )

    def angular(self, p):
        return (
            tuple(1 / g for g in self.profiles(p))
            if all(l <= v <= r for v, (l, r) in zip(p, self.paper))
            else (1, 1, 1)
        )

    def fields(self, p, w, intercept, intensity):
        shape = self.profiles(p)
        weight = self.weight(w)
        return tuple(intensity * g for g in shape), tuple(
            intensity * (1 + float(rw) * weight * ao)
            for rw, ao in zip(self.w_gain, self.angular(intercept))
        )

    def brdf_fraction(self, w, incident, outgoing):
        factor = self.weight(w) / self.incoming(*map(float, w))
        return tuple(
            factor * a * b
            for a, b in zip(self.angular(incident), self.angular(outgoing))
        )

    def aperture(self, clip, intensity):
        # Orthographic wall view in directions clear of the paper.
        def axis(bounds, factors):
            a, b = bounds
            m, n = factors
            return (b - a) * (m + n * (a + b) / 2)

        area = (clip[0][1] - clip[0][0]) * (clip[1][1] - clip[1][0])
        mass = 0
        for box, co, wt in self.pieces:
            overlap_rect = tuple(
                (max(a, c), min(b, d)) for (a, b), (c, d) in zip(box, clip)
            )
            if all(a < b for a, b in overlap_rect):
                mass += wt * axis(overlap_rect[0], co[0]) * axis(overlap_rect[1], co[1])
        return tuple(
            intensity
            * (
                float(area)
                + float(rw * self.fraction * mass) / (pi * float(self.gap) ** 2)
            )
            for rw in self.w_gain
        )


def verify():
    import tracemalloc

    import mpmath as mp

    from .disk_mixed_wall import native_crossing
    from .disk_return_moments import val
    from .studio_lamp_certificate import read

    data = scene()
    start = perf_counter_ns()
    compiled = Wall.compile(data)
    elapsed = (perf_counter_ns() - start) / 1e6
    tracemalloc.start()
    Wall.compile(data)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    w = compiled
    # For every p in P the inscribed disk of this radius about p is contained in W.
    edge = min(min(a - c, d - b) for (a, b), (c, d) in zip(w.paper, w.wall))
    lower = edge**2 / (edge**2 + w.gap**2) * min(w.p_gain)
    upper = Fr(6, 5)
    assert upper**2 - max(w.p_gain) * upper > max(w.p_gain) * max(
        w.w_gain
    ) * w.fraction * Fr(48, 5)
    assert w.fraction * Fr(48, 5) / lower**2 < 1
    floor = w.fraction / 16 / upper**2
    print(
        "guaranteed fraction of native BRDF",
        float(floor),
        "upper",
        float(w.fraction * Fr(48, 5) / lower**2),
        "levels / source rectangles / corner nodes",
        len(w.radii),
        len(w.pieces),
        len(w.returned.corners),
        "compiled ms / peak bytes",
        elapsed,
        peak,
        flush=True,
    )
    g, _, _ = read(data=data)
    with mp.workdps(44):
        for p in ((Fr(1, 4), Fr(97, 50)), (Fr(-3, 5), Fr(1)), (Fr(1), Fr(14, 5))):
            # Physical returning field from independent unmerged bilinear rectangles.
            direct = native_crossing(
                *(val(v) for v in p), ((w.wall, ((1, 0), (1, 0)), 1),), g
            )
            returned = (
                val(w.fraction)
                / (mp.pi * val(w.gap) ** 2)
                * native_crossing(*(val(v) for v in p), w.pieces, g)
            )
            result = w.profiles(p)
            for i, S in enumerate(result):
                rp, rw = val(w.p_gain[i]), val(w.w_gain[i])
                assert abs(S - rp * (direct + rw * returned / S)) < mp.mpf("4e-11")
            print("native paper RGB at", tuple(map(float, p)), *result, flush=True)
    for wpoint in ((Fr(1, 4), Fr(97, 50)), (Fr(3), Fr(7, 2)), (Fr(-3), Fr(1, 2))):
        p = (Fr(1, 4), Fr(97, 50))
        _, out = w.fields(p, wpoint, p, 1)
        print(
            "wall toward paper and native-law fraction",
            *out,
            w.brdf_fraction(wpoint, p, p),
            flush=True,
        )
    clip = ((Fr(2), Fr(3)), (Fr(1), Fr(2)))
    aa = w.aperture(clip, 1)
    assert all(z > 1 for z in aa)
    times = []
    for _ in range(101):
        t = perf_counter_ns()
        w.profiles((0.25, 1.94))
        times.append(perf_counter_ns() - t)
    print("wall clip RGB", aa, "paper RGB median us", median(times) / 1000, flush=True)
    return w


if __name__ == "__main__":
    verify()
