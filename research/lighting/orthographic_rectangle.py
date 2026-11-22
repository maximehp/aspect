"""Exact whole-window readout on a fully visible chart-aligned orthographic face."""

from dataclasses import dataclass
from fractions import Fraction

import sympy as sp

from .three_plane_feedback import box, x, y


def numbers(values):
    return tuple(Fraction(v) for v in values)


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


@dataclass(frozen=True)
class OrthoRectangle:
    right: tuple
    up: tuple
    forward: tuple
    face_origin: tuple
    axes: tuple
    bounds: tuple
    blocker_boxes: tuple
    polynomial: tuple

    @classmethod
    def prepare(cls, faces, fields, camera, screens):
        if camera.focal_length is not None:
            raise ValueError("This primitive requires orthographic projection")
        ids = [i for i, f in enumerate(faces) if f.geometry.normal.dot(camera.forward) < 0]
        if len(ids) != 1:
            raise ValueError("The complete view must have one forward-facing layer")
        (i,) = ids
        face = faces[i].geometry
        if face.normal.dot(camera.forward) != -1 or abs(face.axis_x.dot(camera.right)) not in (
            0,
            1,
        ):
            raise ValueError("Face and image axes must be aligned")
        poly = sp.Poly(fields[i], x, y)
        if any(a > 1 or b > 1 for a, b in poly.monoms()):
            raise ValueError("This primitive integrates a bilinear field")
        opaque = [f.geometry for j, f in enumerate(faces) if j != i] + list(screens)
        return cls(
            *(numbers(a) for a in (camera.right, camera.up, camera.forward, face.origin)),
            tuple(numbers(a) for a in (face.axis_x, face.axis_y)),
            tuple(numbers(a) for a in (face.x_bounds, face.y_bounds)),
            tuple(tuple(numbers(z) for z in box(b)) for b in opaque),
            numbers(poly.coeff_monomial(m) for m in (1, x, y, x * y)),
        )

    def read(self, origin, window):
        start = numbers(origin)
        wx, wy = map(numbers, window)
        if wx[1] <= wx[0] or wy[1] <= wy[0]:
            raise ValueError("The window must have positive area")
        dist = dot(tuple(o - c for o, c in zip(self.face_origin, start)), self.forward)
        if dist <= 0:
            raise ValueError("The face is behind the eye")
        base = tuple(c + dist * d for c, d in zip(start, self.forward))

        # A linear coordinate on the swept window reaches its extrema at corners.
        def extent(offset, dx, dy):
            sx, sy = (dx * wx[0], dx * wx[1]), (dy * wy[0], dy * wy[1])
            return offset + min(sx) + min(sy), offset + max(sx) + max(sy)

        sweep = []
        for c, p, r, u in zip(start, base, self.right, self.up):
            lo, hi = extent(min(c, p), r, u)
            sweep.append((lo, hi + abs(c - p)))
        for blocker in self.blocker_boxes:
            if all(b >= p and a <= q for (a, b), (p, q) in zip(sweep, blocker)):
                raise ValueError("The window needs a blocker boundary test")
        shifts = tuple(p - o for p, o in zip(base, self.face_origin))
        params = [(dot(shifts, a), dot(self.right, a), dot(self.up, a)) for a in self.axes]
        for coeff, (lo, hi) in zip(params, self.bounds):
            a, b = extent(*coeff)
            if a < lo or b > hi:
                raise ValueError("The requested window crosses the face boundary")
        (i, ir, iu), (j, jr, ju) = params
        a, b, c, d = self.polynomial
        coefficients = (
            a + b * i + c * j + d * i * j,
            b * ir + c * jr + d * (i * jr + j * ir),
            b * iu + c * ju + d * (i * ju + j * iu),
            d * (ir * ju + iu * jr),
        )
        s, t = sum(wx) / 2, sum(wy) / 2
        a, b, c, d = coefficients
        return coefficients, (a + b * s + c * t + d * s * t) * (wx[1] - wx[0]) * (wy[1] - wy[0])
