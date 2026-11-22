"""An ordinary matte attachment distinguishes two frozen native recovery profiles."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import comb, pi, prod

import numpy as np

from .native_residual_disk import Front, Reflector
from .native_wall_quadratic import rectangle_field
from .studio_lamp_certificate import ranges, scene
from .tent_rectangle_endpoints import coupling
from .uniform_wall_exitance import mass


def moment(power, degree, box, face):
    """Integral of u^degree (1+slope*v)/z(u)^power, including parallel planes."""
    (l, r), (b, t) = box
    z, s = face.z, face.sin
    # The projective map w=(u-l)/z(u) leaves an ordinary polynomial.
    end = (r - l) / (z + s * r)
    poly = sum(
        comb(degree, i)
        * l ** (degree - i)
        * z**i
        * comb(power - degree - 2, j)
        * (-s) ** j
        * end ** (1 + i + j)
        / (1 + i + j)
        for i in range(degree + 1)
        for j in range(power - degree - 1)
    )
    return (t - b) * (1 + face.slope * (b + t) / 2) * (z + s * l) ** (1 - power) * poly


def in_box(p, box):
    return all(a <= x <= b for x, (a, b) in zip(p, box))


@dataclass(frozen=True)
class DoublePort:
    old: Front
    dark: tuple
    nearby: object
    D: tuple
    lam: float

    @classmethod
    def freeze(cls, data):
        old = Front.freeze(data)
        g = old.g
        dark = ((F(7, 10), F(33, 10)), (F(31, 20), F(57, 20)))
        # The second recovery includes a region dark under the complete native
        # bulb, yet driven by a uniform wall source of the same total power.
        shade = ranges(next(s for s in data["sheets"] if s["id"] == "window-above"))
        Z = next(s["center"][2] for s in data["sheets"] if s["id"] == "north-wall")
        lamp = data["lamp"]
        from itertools import product

        for x, y in product(*dark):
            f = (shade[0][0] - lamp[0]) / (x - lamp[0])
            assert 0 < f < 1 and all(
                a < lamp[k] + f * (v - lamp[k]) < b
                for k, v, (a, b) in ((1, y, shade[1]), (2, Z, shade[2]))
            )

        def area(box):
            return prod(b - a for a, b in box)

        def quadrilateral(A, B):
            return mass(
                tuple(tuple(map(float, v)) for v in A),
                tuple(tuple(map(float, v)) for v in B),
                float(g.gap),
            )

        c, r, eps = old.tent
        k = F(1, 20)
        AW, AP, AD = map(area, (g.W, g.P, dark))
        X, Y = quadrilateral(g.P, g.W), quadrilateral(g.P, dark)
        HW, HD = (coupling(c, r, box, g.gap) for box in (g.W, dark))
        out = []
        for j, (rp, rw) in enumerate(zip(g.paper_rgb, g.wall_rgb)):
            assert rp * (1 + k) < 1 and rw * (1 + k) < 1
            cross = (
                float((AW + k * AD) / rw)
                + float((float(AP) + eps * float(prod(r))) / float(rp))
                - 2 * X
                - eps * HW
                - float(k) * Y
                - eps * float(k) * HD
            )
            diag = float((AW + (2 * k + k * k) * AD) / rw + AP / rp) - 2 * (
                X + float(k) * Y
            )
            matrix = np.array([[old.D[j], cross], [cross, diag]])
            assert np.linalg.det(matrix) > 0
            out.append(matrix)
        return cls(
            old, dark, rectangle_field(dark, g.gap), tuple(out), old.strength / 4
        )

    def profiles(self, p, paper):
        return (
            self.old.trial(p, paper),
            1 if paper else 1 + 0.05 * in_box(p, self.dark),
        )

    def residual(self, p, paper, channel):
        g = self.old.g
        binary = (
            1 / float(g.paper_rgb[channel])
            - g.wall_to_paper(*p)
            - 0.05 * self.nearby(*p)
            if paper
            else (1 + 0.05 * in_box(p, self.dark)) / float(g.wall_rgb[channel])
            - g.paper_to_wall(*p)
        )
        return self.old.residual(p, paper, channel), binary

    def supply(self, power, unit_wall, channel):
        if not unit_wall:
            return np.array([power, power])
        fraction = float(
            prod(b - a for a, b in self.dark) / prod(b - a for a, b in self.old.g.W)
        )
        return power * np.array([1, 1 + 0.05 * fraction])

    def attach(self, face):
        base = face.prepare(self.old)
        # The second directional multiplier is 1+tan(theta)_x/4 on the same cone.
        # Both modes are represented as linear numerators over z^4.
        d = face.cos * face.z - face.sin * face.x
        factor = base.bar / pi
        q2 = face.x - face.sin * float(self.old.radius) ** 2 / (4 * d)
        P = factor * np.array(
            [[face.z, face.sin], [face.z + q2 / 4, face.sin + face.cos / 4]]
        )
        K = np.array(
            [[moment(8, i + j, face.box, face) for j in range(2)] for i in range(2)]
        )
        J = P @ K @ P.T
        assert np.linalg.det(J) > 0
        return TwoAttachment(self, face, P, J)


@dataclass(frozen=True)
class TwoAttachment:
    old: DoublePort
    face: Reflector
    P: object
    J: object

    def solve(self, b, gain, j=0):
        assert 0 <= gain and all(
            gain * (1 + self.face.slope * y) <= 1 for y in self.face.box[1]
        )
        E = gain * self.old.lam**2 * self.J
        # Solve for the increment directly; C-b can be below binary64 resolution.
        m = np.linalg.solve(np.eye(2) - E @ self.old.D[j], E @ b)
        return m, b + self.old.D[j] @ m

    def new(self, p, c, gain):
        u, v = p
        a = self.face
        return (
            self.old.lam
            * gain
            * (1 + a.slope * v)
            * ((self.P[:, 0] + u * self.P[:, 1]) @ c)
            / (a.z + a.sin * u) ** 4
        )

    def clip(self, B, c, gain):
        if not all(a <= l < r <= b for (a, b), (l, r) in zip(self.face.box, B)):
            raise ValueError("Clip extends beyond reflector")
        mu = np.array([moment(4, i, B, self.face) for i in range(2)])
        return self.old.lam * gain * (c @ self.P @ mu)

    def disk_return(self, t, c, gain):
        """Both back incident moments at a FREE disk position; no optical integration."""
        a = self.face
        d = a.cos * a.z - a.sin * a.x + a.sin * t[0]
        L = c @ self.P

        def read(n, extra):
            return sum(
                co * other * moment(n, i + j, a.box, a)
                for i, co in enumerate(L)
                for j, other in enumerate(extra)
            )

        one = read(7, [1])
        two = one + read(8, [a.x - t[0], a.cos]) / 4
        return gain * self.old.lam * d / pi * np.array([one, two])

    def disk_front(self, t, p, paper, c, gain, j):
        f = self.old
        kernel = f.old.kernel(t, p, paper)
        return f.lam * (self.disk_return(t, c, gain) @ f.residual(p, paper, j)) / kernel

    def disk_back(self, mu, tan_x, c):
        return (
            self.old.lam * (c[0] + (1 + tan_x / 4) * c[1]) / mu**4
            if mu >= 1 / 3
            else 0.0
        )


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from scipy.integrate import dblquad

    data = scene()
    start = perf_counter_ns()
    port = DoublePort.freeze(data)
    print(
        "two-lobe freeze ms, red Gram",
        (perf_counter_ns() - start) / 1e6,
        port.D[0],
        flush=True,
    )
    P = port.old.g.P
    W = port.old.g.W
    # Second area-metric row verified from original residuals on each face.
    for i in (0, 1):
        val = 0
        for paper, box in ((True, P), (False, W)):
            from itertools import pairwise

            ctr, rad, _ = port.old.tent
            splits = []
            for j, (lo, hi) in enumerate(box):
                cuts = (
                    (ctr[j] - rad[j], ctr[j], ctr[j] + rad[j])
                    if paper
                    else port.dark[j]
                )
                splits.append(
                    sorted(
                        {float(lo), float(hi), *(float(x) for x in cuts if lo < x < hi)}
                    )
                )
            for l, r in pairwise(splits[0]):
                for b, t in pairwise(splits[1]):
                    val += dblquad(
                        lambda y, x, paper=paper, i=i: (
                            port.residual((x, y), paper, 0)[1]
                            * port.profiles((x, y), paper)[i]
                        ),
                        l,
                        r,
                        b,
                        t,
                        epsabs=2e-8,
                        epsrel=2e-8,
                    )[0]
        assert abs(val - port.D[0][i, 1]) < 4e-8
    # Equal first readout, different second. The scalar is the actual direct lamp
    # contour value, verified separately by native_residual_disk; linear scaling is arbitrary here.
    Power = 30 * 0.0960636367784660607
    b0, b1 = (port.supply(Power, uniform, 0) for uniform in (False, True))
    assert b0[0] == b1[0] and b1[1] > b0[1]
    print("equal-power red lamp / uniform readouts", b0, b1)
    faces = (
        Reflector(
            0.012,
            -0.008,
            0.11,
            5 / 13,
            12 / 13,
            ((-0.026, 0.021), (-0.014, 0.024)),
            4.0,
        ),
        Reflector(
            -0.009,
            0.010,
            0.13,
            -7 / 25,
            24 / 25,
            ((-0.018, 0.029), (-0.021, 0.012)),
            -3.0,
        ),
    )

    def check(face):
        start = perf_counter_ns()
        a = port.attach(face)
        print(
            "attach us / external eigenvalues",
            (perf_counter_ns() - start) / 1e3,
            np.linalg.eigvalsh(a.J),
        )
        gain = 0.7

        def native_pair(t, u, v):
            x, y = t
            z = face.z + face.sin * u
            dx = face.x + face.cos * u - x
            dy = face.y + v - y
            r2 = dx * dx + dy * dy + z * z
            mu = z / r2**0.5
            K = (
                z
                * (face.cos * face.z - face.sin * face.x + face.sin * x)
                / (pi * r2 * r2)
            )
            return K / mu**4 * np.array([1, 1 + dx / (4 * z)])

        def fresh(b):
            # Fresh two area norms and two back incident moments from native
            # angle and distance factors are independent of the polynomial endpoints.
            R = float(port.old.radius)
            uv = (0.007, 0.008)
            from math import cos, sin

            from scipy.integrate import quad_vec

            value = quad_vec(
                lambda r: quad_vec(
                    lambda theta: (
                        native_pair((r * cos(theta), r * sin(theta)), *uv) * r
                    ),
                    0,
                    2 * pi,
                )[0],
                0,
                R,
            )[0]
            expected = (a.P[:, 0] + uv[0] * a.P[:, 1]) / (
                face.z + face.sin * uv[0]
            ) ** 4
            assert np.max(abs(value - expected)) < 2e-13
            m, c = a.solve(b, gain)
            for k in (0, 1):
                back = quad_vec(
                    lambda u: quad_vec(
                        lambda v: (
                            native_pair((0.033, -0.014), u, v) * a.new((u, v), c, gain)
                        ),
                        *face.box[1],
                    )[0],
                    *face.box[0],
                )[0]
                assert (
                    abs(back[k] / a.disk_return((0.033, -0.014), c, gain)[k] - 1)
                    < 5e-13
                )
            clip = ((-0.01, 0.01), (-0.009, 0.01))
            ref = dblquad(lambda v, u: a.new((u, v), c, gain), *clip[0], *clip[1])[0]
            assert abs(a.clip(clip, c, gain) / ref - 1) < 5e-13
            return m, a.new(uv, c, gain), ref

        M, L, C = fresh(b0)
        N, R, S = fresh(b1)
        print(
            "lamp increments / equal-power uniform increments / new / respective clips",
            M,
            N,
            L,
            R,
            C,
            S,
        )
        assert R > L and S > C and np.all(N > M)
        with mp.workdps(65):
            H = mp.matrix((port.lam**2 * gain * a.J).tolist())
            D = mp.matrix(port.D[0].tolist())
            B = mp.matrix(b0.tolist())
            mm = mp.lu_solve(mp.eye(2) - H * D, H * B)
            extra = mm - H * B
            assert all(x > 0 for x in extra)
            print(
                "repeated red increments beyond first", *(mp.nstr(x, 9) for x in extra)
            )

        def queries():
            m, c = a.solve(b0, gain)
            return (
                m @ port.profiles((-0.2, 2.2), True),
                a.new((0.007, 0.008), c, gain),
                a.clip(((-0.01, 0.01), (-0.009, 0.01)), c, gain),
            )

        times = []
        for _ in range(301):
            t0 = perf_counter_ns()
            queries()
            times.append(perf_counter_ns() - t0)
        tracemalloc.start()
        queries()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print("new solve + hidden, new and clip us/B", median(times) / 1000, peak)

    for face in faces:
        check(face)


if __name__ == "__main__":
    verify()
