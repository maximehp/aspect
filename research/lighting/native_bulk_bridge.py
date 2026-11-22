"""A positive, reusable patch-to-bulk match on the real, finite Lambertian plates."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import pi, prod

from .native_wall_quadratic import Pair, rectangle_field
from .studio_lamp_certificate import rectangles, scene
from .uniform_wall_exitance import mass


@dataclass(frozen=True)
class Bridge:
    g: Pair
    box: tuple
    view: object
    area: float
    c: float
    odd: float
    gains: tuple
    alpha: tuple
    D: tuple
    norm: tuple
    s_norm: float
    retain: float
    paper_s_norm: float | None = None

    @classmethod
    def compile(cls, data, j=0, odd=Fr(1, 4)):
        g = Pair.compile(data)
        width = Fr(1, 50)
        area = width**2
        A = ((Fr(-607, 1000), Fr(-587, 1000)), (Fr(37, 20), Fr(187, 100)))
        assert all(
            l < a < b < r for box in (g.W, g.P) for (a, b), (l, r) in zip(A, box)
        )
        assert {k: v for k, v in rectangles(data, A).items() if v != "clear"} == {
            "north-wall": "receiving endpoint"
        }
        h = g.gap
        rw, rp = g.wall_rgb[j], g.paper_rgb[j]
        assert 0 <= odd <= Fr(1, 4)
        # Use the same positive base strength when adding the independent odd lobe.
        c = h * h / (4 * (h * h + 2 * width**2) ** 2 * (Fr(9, 8) ** 2 + Fr(1, 4)))
        n = tuple(area * (1 + v * v / 9) for v in (Fr(1, 8), Fr(1, 10)))
        ns = area / 6

        def F(x, y):
            return mass(
                tuple(tuple(map(float, b)) for b in x),
                tuple(tuple(map(float, b)) for b in y),
                float(h),
            )

        K = F(g.W, g.P) - F(A, g.P) - F(g.W, A) + F(A, A)
        W0, P0 = (prod(b - a for a, b in box) - area for box in (g.W, g.P))
        Dw, Dp = float(W0 / rw) - K, float(P0 / rp) - K
        # Set the wall-bulk coefficient independently, then match the paper-bulk
        # coating to its exact radiance contribution and the original area mass.
        extent = sum(max(abs(a - r), abs(b - l)) ** 2 for (a, b), (l, r) in zip(A, g.W))
        bare_min = h * h / (4 * (h * h + extent) ** 2)
        aw = bare_min * min(rp, rw) / 3
        awf = float(aw)
        # Exact bounds using 0 <= bulk exchange <= each bulk area.
        denom_low = 1 - rp * n[1] * aw**2 * W0 / rw
        assert denom_low > 0
        ap_bound = aw * rp * n[1] * c / denom_low
        assert max(aw / rw, ap_bound / rp) * Fr(9, 8) < bare_min
        ap = awf * float(rp * n[1] * c) / (1 - float(rp * n[1]) * awf**2 * Dw)
        m = min(t for (a, b), (l, r) in zip(g.P, g.W) for t in (a - l, r - b))
        lower = (P0 + area) * m**2 / (m * m + h * h)
        return cls(
            g,
            A,
            rectangle_field(A, h),
            float(area),
            float(c),
            float(odd),
            (float(rw), float(rp)),
            (awf, ap),
            (Dw, Dp),
            tuple(map(float, n)),
            float(ns),
            float(1 - 2 * area / lower),
        )

    def factors(self, p, paper):
        (l, r), (b, t) = self.box
        a = (p[0] - float(l)) / float(r - l)
        v = (p[1] - float(b)) / float(t - b)
        if not (0 <= a <= 1 and 0 <= v <= 1):
            return None
        A, B = 2 * a - 1, 2 * v - 1
        return (
            1 + (-0.10 if paper else 0.125) * A * B,
            (A - B if paper else A + B) / 2,
        )

    def residual(self, p, paper):
        i = int(paper)
        whole = self.g.wall_to_paper if paper else self.g.paper_to_wall
        return 1 / self.gains[i] - whole(*p) + self.view(*p)

    def bare(self, w, p):
        h = float(self.g.gap)
        return h * h / (pi * (h * h + sum((a - b) ** 2 for a, b in zip(w, p))) ** 2)

    def transmission(self, w, p):
        A, B = self.factors(w, False), self.factors(p, True)
        if A is None and B is None:
            return 1.0
        if A is not None and B is not None:
            law = self.c * (A[0] * B[0] + self.odd * A[1] * B[1])
        elif A is None:
            law = self.alpha[0] * self.residual(w, False) * B[0]
        else:
            law = self.alpha[1] * self.residual(p, True) * A[0]
        return law / self.bare(w, p)

    def response(self, even, odd):
        """Receive the two exact moments of the *known arbitrary* wall-patch drive."""
        rw, rp = self.gains
        aw, ap = self.alpha
        Dw, Dp = self.D
        nw = self.norm[0]
        meanA = even / (1 - rw * nw * (self.c * ap / aw + ap * ap * Dp))
        meanB = ap / aw * meanA
        bulk = ap * meanA
        k = self.c * self.odd
        paper_norm = self.s_norm if self.paper_s_norm is None else self.paper_s_norm
        tiltA = odd / (1 - rp * rw * k**2 * self.s_norm * paper_norm)
        tiltB = rp * paper_norm * k * tiltA
        return (
            bulk,
            rw * (self.c * meanB + ap * Dp * bulk),
            rp * (self.c * meanA + aw * Dw * bulk),
            rw * k * tiltB,
            rp * k * tiltA,
        )

    def field(self, p, paper, response, direct):
        f = self.factors(p, paper)
        if f is None:
            return response[0]
        i = int(paper)
        return (
            (0 if paper else direct) + f[0] * response[1 + i] + f[1] * response[3 + i]
        )

    def matrix(self):
        # Bare patch drives 1 and s_A observed through the same two area weights.
        const = self.response(self.area, 0)
        signed = self.response(0, self.s_norm)
        return (self.area * (1 + const[1]), self.s_norm * (1 + signed[3]))


def verify():
    import tracemalloc
    from math import cos, sin
    from statistics import median
    from time import perf_counter_ns

    import numpy as np
    from scipy.integrate import dblquad

    data = scene()
    for odd in (Fr(0), Fr(1, 4)):
        start = perf_counter_ns()
        b = Bridge.compile(data, odd=odd)
        prep = perf_counter_ns()
        # Third source has an independent smooth transverse structure.
        # Integrate (1+.4 cos(2 pi a) sin(2 pi t)) against w, s exactly.
        trials = (
            (b.area, 0.0, lambda a, t: 1.0),
            (b.area, b.s_norm * 0.6, lambda a, t: 1 + 0.6 * (a + t - 1)),
            (b.area, 0.0, lambda a, t: 1 + 0.4 * cos(2 * pi * a) * sin(2 * pi * t)),
        )
        for even, signed, source in trials:
            response = b.response(even, signed)
            rw, rp = b.gains
            aw, ap = b.alpha
            Dw, Dp = b.D
            nw, np_ = b.norm
            k = b.c * b.odd
            # Fresh physical mean and difference equations, with the extra
            # native wall constraint checked independently after elimination.
            rows = np.array(
                [
                    [1, -rw * nw * b.c, -rw * nw * ap * Dp],
                    [-rp * np_ * b.c, 1, -rp * np_ * aw * Dw],
                    [-ap, 0, 1],
                ]
            )
            mA, mB, bulk = np.linalg.solve(rows, [even, 0, 0])
            assert np.isclose(mA * ap, response[0], rtol=5e-15, atol=0)
            assert np.isclose(bulk, aw * mB, rtol=5e-15, atol=0)
            assert np.isclose(bulk, response[0], rtol=5e-15, atol=0)
            nA, nB = np.linalg.solve(
                [[1, -rw * b.s_norm * k], [-rp * b.s_norm * k, 1]], [signed, 0]
            )
            assert np.isclose(rw * k * nB, response[3]) and np.isclose(
                rp * k * nA, response[4]
            )
            for paper, points in (
                (False, ((-0.598, 1.86), (0.5, 1.5))),
                (True, ((-0.601, 1.854), (-0.4, 2.2))),
            ):
                for target in points:
                    active = b.factors(target, paper)

                    def integrand(
                        t,
                        a,
                        target=target,
                        paper=paper,
                        response=response,
                        source=source,
                        b=b,
                    ):
                        pos = tuple(
                            float(l) + (float(r) - float(l)) * s
                            for s, (l, r) in zip((a, t), b.box)
                        )
                        w, p = (pos, target) if paper else (target, pos)
                        tau = b.transmission(w, p)
                        assert 0 <= tau <= 1
                        return (
                            b.area
                            * b.bare(w, p)
                            * tau
                            * b.field(pos, not paper, response, source(a, t))
                        )

                    patch = dblquad(integrand, 0, 1, 0, 1, epsabs=5e-15)[0]
                    i = int(paper)
                    if active:
                        old = bulk * active[0] * b.alpha[1 - i] * b.D[1 - i]
                        coords = tuple(
                            (v - float(l)) / float(r - l)
                            for v, (l, r) in zip(target, b.box)
                        )
                        direct = 0 if paper else source(*coords)
                    else:
                        whole = b.g.wall_to_paper if paper else b.g.paper_to_wall
                        old = bulk * (whole(*target) - b.view(*target))
                        direct = 0
                    expected = direct + b.gains[i] * (patch + old)
                    assert abs(
                        expected - b.field(target, paper, response, direct)
                    ) < 2e-12 * max(abs(expected), 1e-20)
            print(
                "odd lobe / drive moments / bulk, active hidden point, active wall coefficient",
                odd,
                (even, signed),
                bulk,
                b.field((-0.601, 1.854), True, response, 0),
                response[1],
            )
        elapsed = []
        for _ in range(101):
            t = perf_counter_ns()
            res = b.response(b.area, 0.6 * b.s_norm)
            b.field((-0.601, 1.854), True, res, 0)
            elapsed.append((perf_counter_ns() - t) / 1000)
        tracemalloc.start()
        Bridge.compile(data, odd=odd)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(
            "retained / alphaW,alphaP / loaded geometry-prep ms / update and read us / prep peak",
            b.retain,
            b.alpha,
            (prep - start) / 1e6,
            median(elapsed),
            peak,
        )


if __name__ == "__main__":
    verify()
