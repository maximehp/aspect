"""A physical infinite-rank native-cavity port and continuous ordinary reflector feedback."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import pairwise
from math import pi, prod

import numpy as np
from scipy.linalg import expm

from .native_residual_disk import Front, Reflector
from .native_wall_quadratic import rectangle_field
from .studio_lamp_certificate import rectangles, scene
from .uniform_wall_exitance import mass


@dataclass(frozen=True)
class Square:
    pose: Front
    width: float
    patch: tuple
    center: tuple
    patch_area: float
    D0: tuple
    beta: tuple
    strength: float

    @classmethod
    def freeze(cls, data):
        pose = Front.freeze(data)
        g = pose.g
        patch = ((Fr(-1, 10), Fr(1, 20)), (Fr(17, 10), Fr(9, 5)))
        m = tuple((a + b) / 2 for a, b in g.P)
        mirror = tuple((2 * c - b, 2 * c - a) for (a, b), c in zip(patch, m))
        assert patch[0][1] < mirror[0][0]
        for box in (patch, mirror):
            assert all(a < l < r < b for (a, b), (l, r) in zip(g.W, box))
            assert rectangles(data, box)["print-paper"] == "blocked"
        width = 0.10
        assert width**2 / 2 < float(pose.radius) ** 2
        A = tuple(prod(b - a for a, b in box) for box in (g.P, g.W))
        F = mass(
            tuple(tuple(map(float, l)) for l in g.P),
            tuple(tuple(map(float, l)) for l in g.W),
            float(g.gap),
        )
        area = float(prod(b - a for a, b in patch))
        D0 = tuple(
            float(A[0] / rp + A[1] / rw) - 2 * F
            for rp, rw in zip(g.paper_rgb, g.wall_rgb)
        )
        beta = tuple(2 * 0.05**2 * area / float(rw) for rw in g.wall_rgb)
        assert (
            1 - Fr(1, 20) > max(g.wall_rgb) and max(g.paper_rgb) * (1 + Fr(1, 20)) < 1
        )
        return cls(pose, width, patch, m, area, D0, beta, pose.strength / 2)

    def label(self, x):
        for sign in (1, -1):
            p = (
                x
                if sign == 1
                else tuple(2 * float(a) - b for a, b in zip(self.center, x))
            )
            coord = tuple(
                (v - float(l)) / float(r - l) for v, (l, r) in zip(p, self.patch)
            )
            if all(0 <= v <= 1 for v in coord):
                return sign, *coord
        return 0, 0.0, 0.0

    def window_label(self, x, paper):
        if paper:
            return 0.0, 0.0, 0.0
        sign, s, t = self.label(x)
        return 0.05 * sign, s, t

    def residual(self, label, x, paper, ch):
        s, t = label
        g = self.pose.g
        if not paper:
            sign, u, v = self.label(x)
            return (1 + 0.05 * sign * (u <= s and v <= t)) / float(
                g.wall_rgb[ch]
            ) - g.paper_to_wall(*x)
        box = tuple(
            (float(l), float(l) + (float(r) - float(l)) * z)
            for (l, r), z in zip(self.patch, label)
        )
        mirror = tuple(
            (2 * float(c) - r, 2 * float(c) - l) for (l, r), c in zip(box, self.center)
        )
        split = 0
        if s and t:
            split = rectangle_field(box, g.gap)(*x) - rectangle_field(mirror, g.gap)(*x)
        return 1 / float(g.paper_rgb[ch]) - g.wall_to_paper(*x) - 0.05 * split

    def lobe(self, label, x, paper, ch):
        coords = tuple(self.width * (z - 0.5) for z in label)
        return self.residual(label, x, paper, ch) / self.pose.kernel(coords, x, paper)


# f, Gf, (Gf)', q, cumulative f, constant returning mean, forcing, forcing slope.
F, G, GP, Q, Z, Y, U, V = range(8)


@dataclass(frozen=True)
class Closed:
    gate: Square
    face: Reflector
    channel: int
    gain: float
    fraction: float
    edge: float
    offset: float
    slope: float
    k: float
    gamma: float
    intervals: tuple
    states: tuple
    boundary_columns: tuple
    complement: bool = False

    @classmethod
    def prepare(cls, gate, face, fraction, edge, gain, ch=0):
        if not 0 < fraction < 1 or face.cos != 1 or face.sin != 0:
            raise ValueError("This blade closure uses a parallel outside plane")
        face.prepare(gate.pose)
        assert 0 < gain and all(
            0 < gain * (1 + face.slope * v) <= 1 for v in face.box[1]
        )
        (xl, xr), (yl, yr) = face.box
        mean = 1 + face.slope * (yl + yr) / 2
        area = (xr - xl) * (yr - yl)
        off = (edge - fraction * (face.x + xr)) / ((1 - fraction) * gate.width) + 0.5
        slope = fraction * (xr - xl) / ((1 - fraction) * gate.width)
        k = 1 / (pi * face.z**2)
        gamma = (gate.strength * k * gate.width**2) ** 2 * area * gain * mean
        cuts = sorted({0.0, 1.0, *(x for x in (off, off + slope) if 0 < x < 1)})
        T = np.eye(8)
        mats = []
        starts = [T]
        for a, b in pairwise(cuts):
            A = np.zeros((8, 8))
            if off < (a + b) / 2 < off + slope:
                A[F, Q] = -1 / slope
            A[G, GP] = 1
            A[GP, F] = -1
            A[Q, G] = gamma * gate.beta[ch] / 3
            A[Q, Y] = A[Q, U] = A[Z, F] = A[U, V] = 1
            T = expm(A * (b - a)) @ T
            mats.append((a, b, A))
            starts.append(T)
        boundary = np.zeros((3, 8))
        boundary[0, F] = 1
        boundary[0, Q] = -max(0.0, off + slope - max(off, 1.0)) / slope
        boundary[1, GP] = boundary[2, Y] = 1
        boundary[2, Z] = -gamma * gate.D0[ch]
        M = boundary @ T
        unknown = [F, GP, Y]
        # Besides the two optical drives, freeze responses to independent
        # changes in q(0) and the f(1) boundary condition.
        src = np.zeros((8, 4))
        src[[U, V], :2] = np.eye(2)
        src[Q, 2] = 1
        rhs = -M @ src
        rhs[0, 3] += 1
        src[unknown, :] = np.linalg.solve(M[:, unknown], rhs)
        columns = tuple(t @ src for t in starts)
        return cls(
            gate,
            face,
            ch,
            gain,
            fraction,
            edge,
            off,
            slope,
            k,
            gamma,
            tuple(mats),
            tuple(c[:, :2] for c in columns),
            tuple(c[:, 2:] for c in columns),
        )

    def state(self, s, drive):
        if not 0 <= s <= 1:
            raise ValueError("Panel coordinate outside the square")
        if s == 1:
            return self.states[-1] @ drive
        for i, (a, b, A) in enumerate(self.intervals):
            if s < b:
                start = self.states[i] @ drive
                return start if a == s else expm(A * (s - a)) @ start
        raise ValueError("Invalid panel coordinate")

    def field(self, u, v, drive):
        # u runs toward decreasing exterior x; material y runs in increasing v.
        s = max(0.0, min(1.0, self.offset + self.slope * u))
        (l, r) = self.face.box[1]
        rho = self.gain * (1 + self.face.slope * (l + (r - l) * v))
        return (
            rho
            * self.gate.strength
            * self.k
            * self.gate.width**2
            * self.state(s, drive)[Q]
            * (-1 if self.complement else 1)
        )

    def old_change(self, x, paper, drive):
        end = self.states[-1] @ drive
        weight, s, t = self.gate.window_label(x, paper)
        extra = weight * (1 - t) * (end[Z] - self.state(s, drive)[Z]) if weight else 0.0
        return self.gamma * (end[Z] + extra)

    def disk(self, s, t, drive, x=None, paper=True, mu=1):
        state = self.state(s, drive)
        if x is not None:
            return (
                self.gate.lobe((s, t), x, paper, self.channel)
                * self.gamma
                * state[F]
                / self.gate.width**2
            )
        base = drive[0] + 2 * drive[1] * s * t
        C = (
            base
            + state[Y]
            + self.gate.beta[self.channel] * self.gamma * (t - t * t / 2) * state[G]
        )
        return self.gate.strength * C / mu**4 if mu >= 1 / 3 else 0.0

    def clip(self, box, drive):
        (u0, u1), (v0, v1) = box
        assert 0 <= u0 < u1 <= 1 and 0 <= v0 < v1 <= 1
        lo, hi = (self.offset + self.slope * u for u in (u0, u1))
        a, b = max(0.0, lo), min(1.0, hi)
        partial = self.state(a, drive)[F] - self.state(b, drive)[F] if a < b else 0.0
        whole = max(0.0, hi - max(1.0, lo)) / self.slope * (self.states[-1] @ drive)[Q]
        if self.complement:
            partial = -partial
            whole = (
                -max(0.0, min(0.0, hi) - lo) / self.slope * (self.states[0] @ drive)[Q]
            )
        (l, r), (bot, top) = self.face.box
        ymid = bot + (top - bot) * (v0 + v1) / 2
        weight = (
            (r - l) * (top - bot) * (v1 - v0) * self.gain * (1 + self.face.slope * ymid)
        )
        return (
            self.gate.strength
            * self.k
            * self.gate.width**2
            * (partial + whole)
            * weight
        )


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from scipy.integrate import quad

    data = scene()
    gate = Square.freeze(data)
    face = Reflector(
        0.004, -0.003, 0.125, 0, 1, ((-0.046, 0.055), (-0.027, 0.039)), 5.0
    )
    # The true lamp illuminates neither reflected rectangle. Source amplitudes
    # are also exercised with an independent positive lamp over the + rectangle.
    reference_omega = 0.0960636367784660607
    b0 = reference_omega * float(data["rgb"][0])
    power = gate.patch_area / float(gate.pose.g.wall_rgb[0])
    patch = (power, 0.05 * power / 2)

    # Recover the native continuum Gram directly on the original two faces.
    from itertools import product

    from scipy.integrate import dblquad

    labels = ((0.38, 0.65), (0.84, 0.27))

    def windows(label):
        box = tuple(
            (float(l), float(l) + v * float(r - l))
            for (l, r), v in zip(gate.patch, label)
        )
        return box, tuple(
            (2 * float(c) - r, 2 * float(c) - l) for (l, r), c in zip(box, gate.center)
        )

    one, two = map(windows, labels)
    g = gate.pose.g
    rows = tuple(rectangle_field(box, g.gap) for box in one)
    ref = 0.0
    for paper, box in ((True, g.P), (False, g.W)):
        cuts = [
            sorted(
                {
                    float(l),
                    float(r),
                    *(
                        z
                        for win in (*one, *two)
                        for z in win[j]
                        if not paper and l < z < r
                    ),
                }
            )
            for j, (l, r) in enumerate(box)
        ]

        def integrand(y, x, paper=paper):
            if paper:
                return (
                    1 / float(g.paper_rgb[0])
                    - g.wall_to_paper(x, y)
                    - 0.05 * (rows[0](x, y) - rows[1](x, y))
                )

            def contrast(boxes):
                return sum(
                    sign * int(l <= x <= r and b <= y <= t)
                    for sign, ((l, r), (b, t)) in zip((1, -1), boxes)
                )

            return (
                (1 + 0.05 * contrast(one)) / float(g.wall_rgb[0])
                - g.paper_to_wall(x, y)
            ) * (1 + 0.05 * contrast(two))

        ref += sum(
            dblquad(integrand, l, r, b, t, epsabs=1e-8, epsrel=1e-8)[0]
            for (l, r), (b, t) in product(pairwise(cuts[0]), pairwise(cuts[1]))
        )
    H = gate.D0[0] + gate.beta[0] * prod(min(x, y) for x, y in zip(*labels))
    assert abs(ref - H) < 2e-8
    print(
        "original area integrated native continuum Gram / endpoint", ref, H, flush=True
    )

    def check(edge):
        start = perf_counter_ns()
        a = Closed.prepare(gate, face, 0.58, edge, 0.7)
        print(
            "blade mm, physical intervals, prep us",
            edge * 1000,
            len(a.intervals),
            (perf_counter_ns() - start) / 1000,
        )
        for drive in ((b0, 0.0), patch, (b0 + patch[0], patch[1])):
            # Fresh native continuum equations on a whole interval. Quad is only
            # a check of the already constructed finite exponential functions.
            def state(s, drive=drive):
                return a.state(s, drive)

            pts = [q for q, _, _ in a.intervals[1:]]

            def integrate(fn, l=0.0, r=1.0, more=(), pts=pts):
                return quad(
                    fn,
                    l,
                    r,
                    points=sorted({k for k in (*pts, *more) if l < k < r}),
                    epsabs=2e-11,
                )[0]

            mean = integrate(lambda s: state(s)[F])
            for s in (0.13, 0.54, 0.89):
                v = state(s)
                gt = integrate(lambda x, s=s: min(x, s) * state(x)[F], more=(s,))
                assert abs(gt - v[G]) < 8e-13
                assert abs(v[Y] - a.gamma * gate.D0[0] * mean) < 1e-32
                if a.offset + a.slope > s:
                    left = max(0.0, (s - a.offset) / a.slope)
                    ends = [
                        v
                        for v in ((-a.offset) / a.slope, (1 - a.offset) / a.slope)
                        if left < v < 1
                    ]
                    ref = quad(
                        lambda u: state(min(1.0, max(0.0, a.offset + a.slope * u)))[Q],
                        left,
                        1,
                        points=ends,
                    )[0]
                else:
                    ref = 0.0
                assert abs(v[F] - ref) < 1e-12
                # Independent angular density on the two sides of the local material.
                t = 0.36
                front = a.disk(s, t, drive, (-0.23, 1.74), True)
                assert (
                    abs(
                        front
                        - gate.lobe((s, t), (-0.23, 1.74), True, 0)
                        * a.gamma
                        * ref
                        / gate.width**2
                    )
                    < 1e-24
                )
            clip = ((0.14, 0.88), (0.11, 0.81))
            physical_area = prod(r - l for l, r in face.box)
            cuts = [(q - a.offset) / a.slope for q in (0.0, 1.0)]
            ref = (
                physical_area
                * (0.81 - 0.11)
                * quad(
                    lambda u, drive=drive: a.field(u, 0.46, drive),
                    0.14,
                    0.88,
                    points=[q for q in cuts if 0.14 < q < 0.88],
                )[0]
            )
            assert abs(ref - a.clip(clip, drive)) < 2e-24
            m = a.old_change((-0.04, 1.75), False, drive)
            base = a.old_change((0.2, 2.0), True, drive)
            assert m >= base
            print(
                "drive / new / paper change / wall witness / clip",
                drive,
                a.field(0.59, 0.31, drive),
                base,
                m,
                ref,
                flush=True,
            )
        return a

    poses = [check(p) for p in (-0.11, -0.012, 0.009, 0.11)]
    assert poses[0].field(0.9, 0.3, (b0, 0)) == 0
    assert len(poses[1].intervals) > 1
    a = poses[1]
    # Resolve the effect of the continuously distributed native term above the
    # exactly matched scalar-only control. Both evaluate finite matrix functions.
    import mpmath as mp

    with mp.workdps(75):

        def project(beta):
            T = mp.eye(8)
            for lo, hi, gen in a.intervals:
                K = mp.matrix(gen.tolist())
                K[Q, G] = mp.mpf(a.gamma) * beta / 3
                T = mp.expm((hi - lo) * K) * T
            H = mp.matrix(3, 8)
            H[0, F] = 1
            H[0, Q] = -max(0.0, a.offset + a.slope - max(a.offset, 1.0)) / a.slope
            H[1, GP] = H[2, Y] = 1
            H[2, Z] = -mp.mpf(a.gamma) * gate.D0[0]
            B = H * T
            src = mp.matrix(8, 1)
            src[U] = b0
            columns = (F, GP, Y)
            M = mp.matrix([[B[i, j] for j in columns] for i in range(3)])
            v = mp.lu_solve(M, -B * src)
            for i, j in enumerate(columns):
                src[j] = v[i]
            return mp.mpf(a.gamma) * (T * src)[Z]

        increment = project(gate.beta[0]) - project(0)
        assert increment > 0
        print(
            "extra hidden paper above constant native connector", mp.nstr(increment, 14)
        )
    timings = []
    for _ in range(101):
        start = perf_counter_ns()
        drive = np.array([0.8 * b0 + 0.3 * patch[0], 0.3 * patch[1]])
        a.old_change((-0.04, 1.75), False, drive)
        a.field(0.59, 0.31, drive)
        a.clip(((0.14, 0.88), (0.11, 0.81)), drive)
        timings.append(perf_counter_ns() - start)
    tracemalloc.start()
    a.field(0.59, 0.31, drive)
    a.clip(((0.14, 0.88), (0.11, 0.81)), drive)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(
        "mixed-drive update and three reads us / new+clip traced B",
        median(timings) / 1000,
        peak,
    )


if __name__ == "__main__":
    verify()
