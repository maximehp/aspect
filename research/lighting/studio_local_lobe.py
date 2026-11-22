"""Reapply the actual studio opening to the localized angular-wall control."""

from fractions import Fraction as Fr
from time import perf_counter

import mpmath as mp
import sympy as sp

from .disk_return_moments import val
from .local_directional_wall import lamp_pieces
from .paired_native_windows import intersection
from .polygon_lamp_moments import lamp_polygon
from .region_optics import _area2, _clip
from .studio_lamp_certificate import ranges, rectangles, scene, window_edge
from .surface_geometry import x, y
from .window_weighted_exchange import tent_moment, weighted_exchange


def verify():
    import math

    from scipy.integrate import dblquad

    data = scene()
    sheets = {s["id"]: s for s in data["sheets"]}
    p, w = (sheets[k] for k in ("print-paper", "north-wall"))
    P, W = ranges(p)[:2], ranges(w)[:2]
    gap = sp.Rational(p["center"][2] - w["center"][2])
    height = sp.Rational(data["lamp"][2] - w["center"][2])
    light = tuple(map(sp.Rational, data["lamp"][:2]))
    c = (sp.Rational(P[0][0]), sp.Integer(2))
    r = (4 * gap / 5,) * 2
    box = tuple((o - v, o + v) for o, v in zip(c, r))
    audit = rectangles(data, box)
    assert {k: v for k, v in audit.items() if v != "clear"} == {
        "north-wall": "receiving endpoint",
        "window-above": "needs clipping",
    }
    slope = window_edge(data, box)
    line = light[1] + slope * (x - light[0]) - y
    D = ((Fr(-79, 125), Fr(-31, 50)), (Fr(993, 500), Fr(252, 125)))
    moved = tuple(
        tuple(v + shift for v in ends)
        for ends, shift in zip(D, (Fr(-16, 1000), Fr(-3, 1000)))
    )
    rhoW = val(w["color"][0])

    def shadow(rect):
        return tuple(
            tuple(l + height / (height - gap) * (q - l) for q in ends)
            for l, ends in zip(light, rect)
        )

    def patches(region, cut):
        for rect, weight in lamp_pieces(region, c, r, light, gap, height):
            (a, b), (d, e) = rect
            cell = ((a, d), (b, d), (b, e), (a, e))
            if cut:
                cell = _clip(cell, line)
            if cell:
                yield cell, weight

    def mass(region, cut):
        start = perf_counter()
        cells = list(patches(region, cut))
        value = sum(lamp_polygon(poly, weight, light, height) for poly, weight in cells)
        scale = val(data["rgb"][0]) * rhoW / val(height) ** 3
        return scale * value, cells, 1000 * (perf_counter() - start)

    lamp, cells, time_ms = mass(box, True)
    old_old, _, _ = mass(box, False)
    assert not intersection(shadow(P), box)
    assert not list(patches(shadow(D), True))
    delta, c2, _ = mass(shadow(moved), True)
    assert 0 < delta < lamp

    # Independent area check on physical scalars. Integrate in barycentric coordinates
    # with the original tents, avoiding polynomial-basis cancellation here.
    def physical(cells):
        def density(X, Y):
            h, H = map(float, (gap, height))
            lx, ly = map(float, light)

            def tent(a, b):
                return math.prod(
                    max(0, 1 - abs(v - float(k)) / float(t))
                    for v, k, t in zip((a, b), c, r)
                )

            return (
                tent(X, Y) ** 2
                * tent(X + h / H * (lx - X), Y + h / H * (ly - Y))
                * math.sqrt(H * H + (X - lx) ** 2 + (Y - ly) ** 2)
            )

        total = 0
        for polygon, _ in cells:
            for i in range(1, len(polygon) - 1):
                verts = [
                    tuple(map(float, v))
                    for v in (polygon[0], polygon[i], polygon[i + 1])
                ]
                (a, b), (u, v), (s, t) = verts
                det = (u - a) * (t - b) - (s - a) * (v - b)

                def integrand(j, k, a=a, b=b, u=u, v=v, s=s, t=t, det=det):
                    return (
                        (1 - k)
                        * det
                        * density(
                            a + k * (u - a) + (1 - k) * j * (s - a),
                            b + k * (v - b) + (1 - k) * j * (t - b),
                        )
                    )

                total += dblquad(integrand, 0, 1, 0, 1, epsabs=1e-30)[0]
        return total * float(data["rgb"][0]) * float(rhoW) / float(height) ** 3

    for num, parts in ((lamp, cells), (delta, c2)):
        assert abs(physical(parts) / float(num) - 1) < 1e-9
    print(
        "visible positive cells / area m2",
        len(cells),
        float(sum(_area2(poly) for poly, _ in cells) / 2),
        "lamp moment",
        mp.nstr(lamp, 16),
        "fraction of two-face source",
        mp.nstr(lamp / old_old, 16),
        "moment ms",
        time_ms,
        flush=True,
    )
    print(
        "first attachment loses exactly zero; translated attachment loses",
        mp.nstr(delta / lamp, 16),
        flush=True,
    )

    def symbox(rect):
        return tuple(tuple(map(sp.Rational, axis)) for axis in rect)

    P, W = map(symbox, (P, W))
    rho = val(p["color"][0])
    alpha = 1 / (mp.pi * val(gap) ** 2)
    gramP = rho * val(tent_moment(c, r, P, 2))
    B = rhoW * alpha * val(tent_moment(c, r, W, 2))
    oldgain = 1 / (1 - alpha * B * gramP)
    uniformP = rho * weighted_exchange(c, r, P, W, gap)._to_mpmath(mp.mp.prec)
    assert uniformP > 0
    for face, loss in ((D, mp.mpf(0)), (moved, delta)):
        face = symbox(face)
        ud = weighted_exchange(c, r, face, W, gap)._to_mpmath(mp.mp.prec)
        gd = val(tent_moment(c, r, face, 2))
        # A central rectangular camera clip in each attachment integrates the same analytic field.
        region = tuple(((3 * a + b) / 4, (a + 3 * b) / 4) for a, b in face)
        clip1 = val(tent_moment(c, r, region, 1))
        for k in (mp.mpf(".7"), mp.mpf(".35")):
            xgain = alpha * k * gd * B * oldgain
            m = oldgain * (lamp - loss) / (1 - xgain)
            fresh = mp.lu_solve(
                mp.matrix(
                    [[1, 0, -alpha * gramP], [0, 1, -alpha * k * gd], [-B, -B, 1]]
                ),
                mp.matrix([0, 0, lamp - loss]),
            )
            assert abs(m - fresh[2]) < mp.mpf("1e-55")
            assert clip1 > 0
            neutral = (loss - B * alpha * k * gd * oldgain * lamp) / (
                B * k * (ud + alpha * gd * oldgain * B * uniformP)
            )
            print(
                "gain, neutral uniform/lamp, hidden coefficient change, lamp-only clip",
                k,
                *[
                    mp.nstr(q, 13)
                    for q in (neutral, m - oldgain * lamp, k * alpha * m * clip1)
                ],
                flush=True,
            )


if __name__ == "__main__":
    with mp.workdps(68):
        verify()
