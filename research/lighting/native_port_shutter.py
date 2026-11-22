"""A finite moving shutter in the frozen native-cavity instrument, exact diffuse returns."""

from cmath import exp
from dataclasses import dataclass
from itertools import pairwise
from math import asin, factorial, pi, sqrt

from .native_residual_disk import Front, Reflector
from .studio_lamp_certificate import scene


def primitive(theta, power):
    """Integral in theta of cos(theta)*(theta+pi/2+sin(2theta)/2)^power."""

    # Work with a=theta+pi/2, keeping exp(ik*theta) as the Fourier coordinate.
    def monomial(n, k):
        phase = exp(1j * k * theta)
        a = theta + pi / 2
        return phase * sum(
            (-1) ** j
            * factorial(n)
            / factorial(n - j)
            * a ** (n - j)
            / (1j * k) ** (j + 1)
            for j in range(n + 1)
        )

    if power == 1:
        return monomial(1, 1).real + (monomial(0, 3).imag + monomial(0, 1).imag) / 4
    if power == 2:
        return (
            monomial(2, 1).real
            + (monomial(1, 3).imag + monomial(1, 1).imag) / 2
            + monomial(0, 1).real / 8
            - (monomial(0, 3).real + monomial(0, 5).real) / 16
        )
    raise ValueError("Expected a field moment or its reciprocal square")


@dataclass(frozen=True)
class Shutter:
    front: Front
    face: Reflector
    fraction: float
    edge: float
    J: float

    @classmethod
    def at(cls, front, face, fraction, edge):
        if (
            not 0 < fraction < 1
            or face.sin != 0
            or face.cos != 1
            or face.x != 0
            or face.y != 0
        ):
            raise ValueError(
                "This shutter law uses parallel centered chart origins and an interior blade"
            )
        face.prepare(front)  # certify every unblocked chord lies in the physical cone
        opt = cls(front, face, fraction, edge, 0.0)
        return cls(front, face, fraction, edge, opt.moment(face.box, 2))

    def segment(self, u):
        R = float(self.front.radius)
        f = self.fraction
        s = (self.edge - f * u) / (1 - f)
        if s <= -R:
            return 0.0
        if s >= R:
            return R * R / self.face.z**2
        return (R * R * (asin(s / R) + pi / 2) + s * sqrt((R - s) * (R + s))) / (
            pi * self.face.z**2
        )

    def moment(self, box, power):
        # Projected first or second geometric field, times the authored linear texture.
        (l, r), (b, t) = box
        R = float(self.front.radius)
        f, e = self.fraction, self.edge
        ends = ((e - f * r) / (1 - f), (e - f * l) / (1 - f))
        lo, hi = max(-R, ends[0]), min(R, ends[1])
        total = max(0.0, ends[1] - max(R, ends[0])) * (pi * R * R) ** power
        if lo < hi:
            total += R ** (2 * power + 1) * (
                primitive(asin(hi / R), power) - primitive(asin(lo / R), power)
            )
        return (
            total
            * (1 - f)
            / f
            * (t - b)
            * (1 + self.face.slope * (b + t) / 2)
            / (pi * self.face.z**2) ** power
        )

    def settle(self, drive, gain, channel):
        assert 0 <= gain and all(
            gain * (1 + self.face.slope * y) <= 1 for y in self.face.box[1]
        )
        eta = gain * self.front.strength**2 * self.J
        denom = 1 - eta * self.front.D[channel]
        return drive / denom, eta * drive / denom

    def new(self, p, read, gain):
        return (
            gain
            * (1 + self.face.slope * p[1])
            * self.front.strength
            * read
            * self.segment(p[0])
        )

    def clip(self, box, read, gain):
        if not all(a <= l < r <= b for (a, b), (l, r) in zip(self.face.box, box)):
            raise ValueError("Camera clip extends beyond the receiver")
        return gain * self.front.strength * read * self.moment(box, 1)

    def front_field(self, t, p, paper, read, gain, j):
        f = self.fraction
        cut = (self.edge - (1 - f) * t[0]) / f
        (lo, hi), ys = self.face.box
        if cut <= lo:
            return 0.0
        B = ((lo, min(hi, cut)), ys)
        incoming = (
            gain
            * self.front.strength
            * read
            * self.moment(B, 1)
            / (pi * self.face.z**2)
        )
        return self.front.strength * self.front.front_lobe(t, p, paper, j) * incoming


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    import mpmath as mp
    from scipy.integrate import quad

    f = Front.freeze(scene())
    face = Reflector(0, 0, 0.125, 0, 1, ((-0.046, 0.055), (-0.027, 0.039)), 5.0)
    lumen = 30 * 0.0960636367784660607
    clip = ((-0.017, 0.036), (-0.018, 0.023))
    fraction = 2 / 3

    def inspect(b):
        t0 = perf_counter_ns()
        a = Shutter.at(f, face, fraction, b)
        ms = (perf_counter_ns() - t0) / 1000
        # Integrate the original positive plane kernel times actual mu^-4 on
        # the moving *finite disk chord*. The radial tangent integral is analytic.
        R = float(f.radius)

        def fresh(u):
            limit = (b - fraction * u) / (1 - fraction)
            if limit <= -R:
                return 0.0

            def chord(t):
                v = sqrt(max(0.0, R**2 - t * t))
                # K*B = 1/(pi*z^2), regardless of tangent coordinate.
                return 2 * v / (pi * face.z**2)

            return quad(chord, -R, min(limit, R), epsabs=5e-13)[0]

        cut = [(b - (1 - fraction) * v) / fraction for v in (-R, R)]

        def ref(B, power):
            (l, r), (bot, top) = B
            I = quad(
                lambda x: fresh(x) ** power,
                l,
                r,
                points=[z for z in cut if l < z < r],
                epsabs=1e-13,
            )[0]
            return I * (top - bot) * (1 + face.slope * (bot + top) / 2)

        assert abs(a.J - ref(face.box, 2)) < 4e-13
        for gain in (0.35, 0.7):
            C, m = a.settle(lumen, gain, 0)
            assert (
                abs(a.clip(clip, C, gain) - gain * f.strength * C * ref(clip, 1))
                < 2e-21
            )
            for t in ((-0.08, 0.01), (0.021, -0.034), (0.081, 0.001)):
                p = (-0.2, 2.2)
                (l, r), ys = face.box
                xr = min(r, (b - (1 - fraction) * t[0]) / fraction)
                J = ref(((l, xr), ys), 1) if l < xr else 0.0
                expected = (
                    f.strength**2
                    * f.front_lobe(t, p, True, 0)
                    * gain
                    * C
                    * J
                    / (pi * face.z**2)
                )
                assert abs(a.front_field(t, p, True, C, gain, 0) - expected) < 1e-20
            assert (
                abs(
                    a.new((0.052, 0.015), C, gain)
                    - gain * f.strength * C * (1 + 0.015 * face.slope) * fresh(0.052)
                )
                < 4e-21
            )
        with mp.workdps(65):
            gain = mp.mpf(7) / 10
            _, mm = a.settle(mp.mpf(lumen), gain, 0)
            eta = gain * f.strength**2 * a.J
            beyond = mm - eta * lumen
            if a.J:
                assert beyond > 0
        print(
            "blade / prepared us / overlap / probe / red old change / clip / repeated",
            b,
            ms,
            a.J,
            a.new((0.052, 0.015), C, 0.7),
            m,
            a.clip(clip, C, 0.7),
            mp.nstr(beyond, 7),
            flush=True,
        )
        return a

    states = [inspect(b) for b in (0.09, 0.012, -0.012, -0.09)]
    assert all(a.J > b.J for a, b in pairwise(states))
    assert (
        states[-1].J == 0
        and states[2].segment(0.052) == 0
        and states[1].segment(0.052) > 0
    )
    times = []
    for _ in range(301):
        t0 = perf_counter_ns()
        a = Shutter.at(f, face, fraction, -0.012)
        a.settle(lumen, 0.7, 0)
        times.append(perf_counter_ns() - t0)
    tracemalloc.start()
    a = Shutter.at(f, face, fraction, -0.012)
    a.settle(lumen, 0.7, 0)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print("visibility edit and settle us/B", median(times) / 1000, peak)


if __name__ == "__main__":
    verify()
