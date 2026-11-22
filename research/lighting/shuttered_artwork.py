"""A 4 cm filtered artwork pair with a moving shadow and exact infinite-rank feedback."""

from dataclasses import dataclass

import sympy as sp

from .region_optics import rectangle_integral
from .surface_geometry import x, y

Q = sp.Rational
r = sp.Symbol("r", real=True)
P = ((-Q(61, 100), Q(111, 100)), (Q(96, 100), Q(292, 100)))
W = ((-Q(17, 5), Q(17, 5)), (sp.S.Zero, Q(37, 10)))
h = Q(1, 25)
gamma = Q(1, 2**24)
rho_p, rho_w = Q(92, 100), Q(82, 100)


def line_mass(field, bounds):
    lo, hi = bounds
    return sum(
        c * (hi ** (j + 1) - lo ** (j + 1)) / (j + 1) for (j,), c in sp.Poly(field, y).terms()
    )


@dataclass(frozen=True)
class ShutterResponse:
    center: object
    length: object
    qhi: object
    qlo: object
    alpha: object
    beta: object
    left_gain: object
    frequency: object
    boundary: object

    @classmethod
    def prepare(cls, center):
        length = P[0][1] - P[0][0]
        qhi, qlo = 2 * center - P[0][0], 2 * center - P[0][1]
        if not W[0][0] < qlo < qhi < W[0][1]:
            raise ValueError("The moving front must sweep an interior wall interval")
        dx, dy = [max(abs(a - b) for a in p for b in w) for p, w in zip(P, W)]
        # A finite reciprocal mid-gap sheet transmits pi*gamma*h^2/cos^4(theta)
        # on its clear side and zero on its opaque side. All other straight rays
        # use the clipped passive law. The bound covers all actual endpoint pairs.
        assert sp.pi * gamma * (h * h + dx * dx + dy * dy) ** 2 / h**2 < 1
        alpha = rho_w * gamma * (W[1][1] - W[1][0])
        beta = rho_p * gamma * (P[1][1] - P[1][0])
        k = sp.sqrt(alpha * beta)
        gain = alpha * (qlo - W[0][0])
        boundary = sp.cos(k * length) - gain * beta * sp.sin(k * length) / k
        return cls(center, length, qhi, qlo, alpha, beta, gain, k, boundary)

    def settle(self, paper_supply, wall_supply):
        left = rectangle_integral(wall_supply, (W[0][0], self.qlo), W[1])
        fp = line_mass(paper_supply, P[1]).subs(x, P[0][0] + r)
        fw = line_mass(wall_supply, W[1]).subs(x, self.qhi - r)
        forcing = sp.Matrix([-fw, fp])
        operator = sp.Matrix([[0, -self.alpha], [self.beta, 0]])
        # Polynomial particular solution, finite because differentiation lowers degree.
        particular = sp.zeros(2, 1)
        term = forcing
        while term != sp.zeros(2, 1):
            term = -operator.inv() * term
            particular += term
            term = -term.diff(r)
        particular = particular.applyfunc(sp.expand)
        assert (particular.diff(r) - operator * particular - forcing).applyfunc(
            sp.expand
        ) == sp.zeros(2, 1)
        k, L = self.frequency, self.length
        b = -particular[1].subs(r, 0)
        c, s = sp.cos(k * L), sp.sin(k * L)
        e0, e1 = (p.subs(r, L) for p in particular)
        a = (
            left - e0 + self.left_gain * e1 + b * (self.alpha * s / k + self.left_gain * c)
        ) / self.boundary
        return Settled(self, sp.sympify(paper_supply), sp.sympify(wall_supply), particular, a, b)


@dataclass(frozen=True)
class Settled:
    scene: ShutterResponse
    paper_supply: object
    wall_supply: object
    particular: sp.Matrix
    cosine_amplitude: object
    sine_amplitude: object

    def masses(self, t):
        s = self.scene
        k, a, b = s.frequency, self.cosine_amplitude, self.sine_amplitude
        c, sn = sp.cos(k * t), sp.sin(k * t)
        p, w = self.particular.subs(r, t)
        return p + a * c - s.alpha * b * sn / k, w + b * c + s.beta * a * sn / k

    def fields(self):
        s = self.scene
        incoming, _ = self.masses(x - P[0][0])
        _, mid = self.masses(s.qhi - x)
        _, full = self.masses(s.length)
        wall = sp.Piecewise((full, x <= s.qlo), (mid, x < s.qhi), (0, True))
        return self.paper_supply + rho_p * gamma * incoming, self.wall_supply + rho_w * gamma * wall

    def paper_clip(self, xb, yb):
        # Orthographic image rectangle contained in the paper. At a normal
        # camera ray on the paper side of the mid-gap sheet there is no filter.
        if not (P[0][0] <= xb[0] < xb[1] <= P[0][1] and P[1][0] <= yb[0] < yb[1] <= P[1][1]):
            raise ValueError("The clip must lie on the paper")
        s = self.scene
        k = s.frequency
        low, high = [t - P[0][0] for t in xb]
        anti = sp.Poly(self.particular[0], r).integrate().as_expr()
        anti += self.cosine_amplitude * sp.sin(k * r) / k
        anti += s.alpha * self.sine_amplitude * sp.cos(k * r) / k**2
        return rectangle_integral(self.paper_supply, xb, yb) + rho_p * gamma * (yb[1] - yb[0]) * (
            anti.subs(r, high) - anti.subs(r, low)
        )


def verify(settled):
    s = settled.scene
    a, b = sp.symbols("A B", real=True)
    from dataclasses import replace

    symbolic = replace(settled, cosine_amplitude=a, sine_amplitude=b)
    p, w = symbolic.masses(r)
    fp = line_mass(settled.paper_supply, P[1]).subs(x, P[0][0] + r)
    fw = line_mass(settled.wall_supply, W[1]).subs(x, s.qhi - r)
    assert sp.expand(p.diff(r) + s.alpha * w + fw) == 0
    assert sp.expand(w.diff(r) - s.beta * p - fp) == 0
    pL, wL = symbolic.masses(s.length)
    assert sp.expand(symbolic.masses(0)[1].subs(b, settled.sine_amplitude)) == 0
    left = rectangle_integral(settled.wall_supply, (W[0][0], s.qlo), W[1])
    residual = sp.expand(pL - s.left_gain * wL - left)
    ca, cb, c0 = residual.coeff(a), residual.coeff(b), residual.subs({a: 0, b: 0})
    assert sp.expand(ca - s.boundary) == 0
    assert (
        sp.expand(sp.cancel(ca * settled.cosine_amplitude) + cb * settled.sine_amplitude + c0) == 0
    )
    # The crop primitive differentiates to the paper's full incoming field.
    pfield = symbolic.fields()[0]
    k = s.frequency
    mass_anti = (
        sp.Poly(settled.particular[0], r).integrate().as_expr()
        + a * sp.sin(k * r) / k
        + s.alpha * b * sp.cos(k * r) / k**2
    )
    assert sp.expand(mass_anti.diff(r) - p) == 0
    assert sp.expand(pfield - settled.paper_supply - rho_p * gamma * p.subs(r, x - P[0][0])) == 0


if __name__ == "__main__":
    for center in (Q(1, 8), Q(3, 16)):
        scene = ShutterResponse.prepare(center)
        for ep, ew in [(0, 1), (3 + x * y, 2 + x * x + y / 4)]:
            settled = scene.settle(ep, ew)
            verify(settled)
            clip = settled.paper_clip((-Q(61, 100), -Q(53, 100)), (Q(204, 100), Q(212, 100)))
            print("shutter", center, "supplies", ep, ew, "clip", clip.evalf(16), flush=True)
