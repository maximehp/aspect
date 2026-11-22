"""One curved opaque shutter in the original three-plane optical network."""

from collections import Counter
from dataclasses import dataclass, replace

import sympy as sp

from .patterned_artwork import Q
from .region_optics import Camera, project_rectangle
from .surface_geometry import x, y
from .three_plane_feedback import axes, geometry, scene


@dataclass(frozen=True)
class CurvedShutter:
    # Boundary of the physical solid is an extruded envelope of lines
    # X/b(t)+Y/t=1, intersected with its finite XY and height limits.
    cumulative: object
    upper: object
    bounds: tuple
    box_limit: object = Q(9, 10)

    def clear(self, a, b):
        return self.cumulative.subs(x, a) + self.cumulative.subs(x, b) < self.upper

    def contact(self, a, b):
        """Horizontal tangent point of the authored extrusion at its intercept pair."""
        if sp.simplify(self.cumulative.subs(x, a) + self.cumulative.subs(x, b) - self.upper) != 0:
            raise ValueError("The intercept pair must lie on the silhouette")
        deriv = self.cumulative.diff(x)
        slope = -deriv.subs(x, a) / deriv.subs(x, b)
        return b * b / (b - a * slope), -a * a * slope / (b - a * slope)


@dataclass(frozen=True)
class FrozenCurved:
    faces: tuple
    w: object
    F: object
    total: object
    gain: object
    optical_mass: sp.Matrix

    def split_input(self, i, profile):
        """Split a new incident function against the actual transverse port."""
        coord = (y, x)[i]
        bounds = (self.faces[i].geometry.y_bounds, self.faces[i].geometry.x_bounds)[i]

        def transverse(field):
            anti = sp.Poly(field, coord).integrate().as_expr()
            return anti.subs(coord, bounds[1]) - anti.subs(coord, bounds[0])

        gain = sp.cancel(transverse(self.w * profile) / transverse(self.w**2))
        if gain.has(x, y):
            raise ValueError("This axial drive needs a nonconstant cumulative response")
        residual = sp.factor(profile - gain * self.w)
        assert sp.expand(transverse(self.w * residual)) == 0
        return gain, residual

    def amplitudes(self, drive, source, transfer=None):
        """Incident drives are added outgoing multiples of w on A and B."""
        T = self.optical_mass if transfer is None else transfer
        ab = sp.Matrix([f.reflectance * self.gain for f in self.faces[:2]])
        r = self.faces[2].reflectance * self.gain * self.total
        row = sp.Matrix([[1, 1]]) * T
        c = (source + r * (row * drive)[0]) / (1 - r * (row * ab)[0])
        d = drive + ab * c
        return c, d, T * d

    def recover(self, d, masses):
        a, b = (f.reflectance * self.gain for f in self.faces[:2])
        k = sp.sqrt(a * b)
        cap = k * self.total

        def profile(t, direct, opposite, rate):
            return (direct * sp.cos(k * t) + rate * opposite * sp.sin(cap - k * t) / k) / sp.cos(
                cap
            )

        return (
            self.w * profile(self.F, d[0], d[1], a),
            self.w * profile(self.F.xreplace({x: y}), d[1], d[0], b),
            self.faces[2].emission + self.faces[2].reflectance * self.gain * self.w * sum(masses),
        )


def prepare():
    faces, coats = scene()
    # A source edit places the only direct light on the third face.
    faces = (
        replace(faces[0], emission=0),
        faces[1],
        replace(faces[2], emission=1 + (x - 1) * (y - 1)),
    )
    laws = geometry(faces, coats, [], Counter())
    density = laws[0, 1].density
    # Fix w by its authored constant term, derive its shape and geometric
    # multiplier from the reciprocal area law instead of supplying pair ranks.
    from .surface_geometry import u, v

    w = sp.factor(density.subs({u: 0, v: 0}) / density.subs({x: 0, y: 0, u: 0, v: 0}))
    gain = density.subs({x: 0, y: 0, u: 0, v: 0})
    assert all(
        sp.cancel(l.density - gain * w * w.xreplace({x: u, y: v})) == 0 for l in laws.values()
    )
    assert w == 1 + x * y / 8 or sp.expand(w - 1 - x * y / 8) == 0
    lo, hi = faces[0].geometry.x_bounds
    marginal = sp.Poly(w**2, y).integrate().as_expr()
    marginal = sp.expand(marginal.subs(y, hi) - marginal.subs(y, lo))
    anti = sp.Poly(marginal, x).integrate().as_expr()
    F = sp.expand(anti - anti.subs(x, lo))
    S = F.subs(x, hi)
    # The shutter is authored as a fixed algebraic curve in world coordinates.
    # Compare its tangent-intercept relation with the optical mass law.
    authored = (
        sp.Rational(61, 12288) * (x**3 - 1) / 3 + sp.Rational(9, 128) * (x**2 - 1) / 2 + (x - 1) / 4
    )
    assert sp.expand(F - authored) == 0
    shutter = CurvedShutter(authored, authored.subs(x, hi), (lo, hi))
    # With F'>0,F''>0, b'= -F'(a)/F'(b)<0 and b''<0.
    assert all(c > 0 for c in sp.Poly(F.diff(x), x).coeffs())
    assert all(c > 0 for c in sp.Poly(F.diff(x, 2), x).coeffs())
    ratio = F.diff(x).subs(x, lo) / F.diff(x).subs(x, hi)
    assert ratio > Q(4, 5)
    assert hi**2 / (hi + Q(4, 5) * lo) < shutter.box_limit
    assert 2 * shutter.box_limit / hi > 1 and shutter.box_limit < lo
    assert shutter.clear(lo, lo) == sp.true and shutter.clear(hi, hi) == sp.false
    for aa, bb in ((lo, hi), (hi, lo)):
        X, Y = shutter.contact(aa, bb)
        assert X / bb + Y / aa == 1 and max(X, Y) < shutter.box_limit
    a, b = faces[0].reflectance * gain, faces[1].reflectance * gain
    k = sp.sqrt(a * b)
    ang = k * S
    A = (a + k * sp.sin(ang)) / sp.cos(ang)
    B = (b + k * sp.sin(ang)) / sp.cos(ang)
    s = sp.Symbol("s", real=True)
    fA = A * sp.cos(k * s) - k * sp.sin(k * s)
    fB = B * sp.cos(k * s) - k * sp.sin(k * s)
    # Verify the original two cumulative area equations in the independent
    # variables cos(k*s),sin(k*s), without sampling the shadow boundary.
    U, V = sp.symbols("sin_S cos_S")
    replace_angle = {sp.sin(ang): U, sp.cos(ang): V}
    for left, right, rho in ((A, B, a), (B, A, b)):
        L, R = left.xreplace(replace_angle), right.xreplace(replace_angle)
        assert sp.cancel(L * V - k * U - rho) == 0
        cos_coeff = -k * k + rho * (R * V - k * U)
        sin_coeff = -k * L + rho * (R * U + k * V)
        assert sp.cancel(cos_coeff) == 0
        assert sp.rem(sp.fraction(sp.cancel(sin_coeff))[0], U**2 + V**2 - 1, U) == 0
    mass = (A + B) * sp.sin(ang) / k + 2 * (sp.cos(ang) - 1)
    source = faces[2].integrate(w * faces[2].emission)
    c = source / (1 - faces[2].reflectance * gain * S * mass)
    fields = (
        w * c * fA.subs(s, F),
        w * c * fB.subs(s, F.xreplace({x: y})),
        faces[2].emission + faces[2].reflectance * gain * w * c * mass,
    )
    assert sp.cancel(c - source - faces[2].reflectance * gain * S * c * mass) == 0
    diagonal = sp.tan(ang) / k
    off = (1 / sp.cos(ang) - 1) / k**2
    response = FrozenCurved(
        faces, w, F, S, gain, sp.Matrix([[diagonal, a * off], [b * off, diagonal]])
    )
    return faces, fields, shutter, source, c, response


if __name__ == "__main__":
    from time import perf_counter

    t = perf_counter()
    faces, fields, shutter, source, c, response = prepare()
    print(
        "Three full fields build and check ms",
        1000 * (perf_counter() - t),
        "S",
        shutter.upper,
        flush=True,
    )
    for i, f in enumerate(fields):
        print(i, "ops", sp.count_ops(f), "inside", f.subs({x: Q(9, 8), y: Q(11, 10)}).evalf(18))
    # The eye is between the z=0 face and the z>=1 extrusion, aimed normally
    # at a clipped patch of the third face. Both other rectangles are edge-on.
    eye = Camera((1, Q(5, 4), Q(1, 2)), axes[0], (0, -1, 0))
    win = ((0, Q(3, 16)), (0, Q(3, 16)))
    view = project_rectangle(
        faces[2].geometry, fields[2], eye, win, [f.geometry for f in faces[:2]]
    )
    print("Clipped third-face image integral", view.integral.evalf(18))
