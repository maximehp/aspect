"""A direct tensor contraction for physical rectangular source and camera apertures."""

from fractions import Fraction as Fr
from functools import cache
from itertools import pairwise
from math import comb

import numpy as np
from flint import acb, arb, arb_mat, ctx

from .frozen_radial_endpoints import real
from .rectangle_lamp_program import rectangle


def axial_cells(source, receiver, h, origin, scale, degree):
    knots = sorted({(w - p) / h for p in source for w in receiver})
    terms = []
    for l, r in pairwise(knots):
        mean = (l + r) / 2
        bounds = []
        for i, (p, w) in enumerate(zip(source, receiver)):
            fixed = p > w - h * mean if i == 0 else p < w - h * mean
            bounds.append(
                ((p - origin) / scale, 0)
                if fixed
                else ((w - origin) / scale, -h / scale)
            )
        (a, b), (A, B) = bounds
        if A + B * mean <= a + b * mean:
            continue
        table = arb_mat(degree + 2, degree + 1)
        for i in range(degree + 1):
            for j in range(i + 2):
                table[j, i] = real(
                    Fr(comb(i + 1, j), i + 1)
                    * (A ** (i + 1 - j) * B**j - a ** (i + 1 - j) * b**j)
                )
        terms.append(((l, r), table))
    return terms


def rectangle_slopes(mx, my):
    """Per-camera analytic endpoint cache shared by all translated overlap rectangles."""

    @cache
    def powers(x, n):
        z = real(x)
        out = [arb(1)]
        for _ in range(n):
            out.append(out[-1] * z)
        return out

    @cache
    def axial(d, z, n):
        A2 = real(1 + d * d)
        A = A2.sqrt()
        t = real(z)
        out = [(t / A).atan() / A, (1 + t * t / A2).log() / 2]
        p = powers(z, n)
        for j in range(2, n + 1):
            out.append(p[j - 1] / (j - 1) - A2 * out[j - 2])
        return out

    @cache
    def log_flux(d, z):
        if not d or not z:
            return arb(0)
        D = real(abs(d))
        g = (1 + D * D).sqrt() + D
        theta = (real(z) / D).atan()
        v = acb(0, 2 * theta).exp()
        term = (
            theta * g.log() + ((-v).polylog(2).imag - (-v / g**2).polylog(2).imag) / 2
        )
        return term if d > 0 else -term

    @cache
    def corner(x, y):
        return log_flux(x, y) + log_flux(y, x)

    @cache
    def ends(d, l, r, n):
        return [a - b for a, b in zip(axial(d, r, n), axial(d, l, n))]

    def tile(xb, yb):
        l, r = xb
        b, t = yb
        xl, xr = powers(l, mx + 1), powers(r, mx + 1)
        yb, yt = powers(b, my + 1), powers(t, my + 1)
        L, R = ends(l, b, t, my), ends(r, b, t, my)
        B, T = ends(b, l, r, mx), ends(t, l, r, mx)
        F = arb_mat(mx + 1, my + 1)
        M = arb_mat(mx + 1, my + 1)
        for i in range(mx + 1):
            for j in range(my + 1):
                flux = (
                    xr[i + 1] * R[j]
                    - xl[i + 1] * L[j]
                    + yt[j + 1] * T[i]
                    - yb[j + 1] * B[i]
                )
                if i + j == 0:
                    M[i, j] = flux / 2
                    F[i, j] = corner(r, t) - corner(l, t) - corner(r, b) + corner(l, b)
                else:
                    if i:
                        m = (
                            ((i - 1) * F[i - 2, j] if i > 1 else 0)
                            - xr[i - 1] * R[j]
                            + xl[i - 1] * L[j]
                        )
                    else:
                        m = (
                            ((j - 1) * F[i, j - 2] if j > 1 else 0)
                            - yt[j - 1] * T[i]
                            + yb[j - 1] * B[i]
                        )
                    M[i, j] = m / 2
                    F[i, j] = (flux - m) / (i + j)
        return M

    return tile


def project_rectangles(source, receiver, h, frame, fields):
    if h <= 0 or any(l >= r for l, r in (*source, *receiver)):
        raise ValueError("Expected positive rectangles at positive physical gap")
    rows = [f.to_dict() for f in fields]
    m, n = (max(int(key[k]) for row in rows for key in row) for k in range(2))
    with ctx.workprec(max(ctx.prec, 272)):
        xs, ys = (
            axial_cells(s, r, h, o, t, d)
            for s, r, o, t, d in zip(source, receiver, *frame, (m, n))
        )
        # Sum the adjoint geometry once for all physical polynomial fields.
        G = arb_mat(m + 1, n + 1)
        moments = rectangle_slopes(m + 1, n + 1)
        for xb, X in xs:
            for yb, Y in ys:
                S = moments(xb, yb)
                G += X.transpose() * S * Y
        scale = real(frame[1][0] * frame[1][1]) / arb.pi()
        return np.array(
            [
                float(scale * sum(G[int(i), int(j)] * v for (i, j), v in mat.items()))
                for mat in rows
            ]
        )


def verify():
    import resource
    from statistics import median

    import mpmath as mp

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .quadratic_polygon_exchange import RING, project_fields, projected_fields
    from .rotational_paper_mixing import Rotation

    with mp.workdps(55), ctx.workprec(325):
        S, _, r, n = fixture_geometry()
        rot = Rotation.compile(r, S)
        P, N = rot.frozen.paper, rot.frozen.install(n).face
        c = r.pair.coatings[1]

        def point(u, v):
            return tuple(
                z + c.d * (Fr(u) * i + Fr(v) * j) for z, i, j in zip(c.o, c.u, c.v)
            )

        oblique = tuple(
            point(u, v)
            for u, v in (
                ("-.6", "-.8"),
                (".6", "-.67"),
                (".3", "-.15"),
                ("-.4", "-.24"),
            )
        )
        rects = (
            rectangle(((Fr(".983"), Fr(".998")), (Fr(".516"), Fr(".531")))),
            rectangle(((Fr(".981"), Fr("1.001")), (Fr(".508"), Fr(".529")))),
            rectangle(((Fr("-.605"), Fr("-.59")), (Fr("1.83"), Fr("1.85")))),
        )
        for face in (P, N):
            for poly in (oblique, *rects):
                (vec, con), ms = timed(face.camera, poly)
                ref, co = face.camera(poly, True)
                if poly == rects[-1] and face is P:
                    # The independent fixed 64-point rule does not resolve the
                    # narrow peak over the entire 1.72 x 1.96 m paper here.
                    # Split its verification domain at the detector and several gap offsets.
                    from .quadratic_polygon_exchange import reference
                    from .rectangle_lamp_program import rectangle as rect

                    bounds = tuple((min(z), max(z)) for z in zip(*face.poly))
                    cb = tuple((min(z), max(z)) for z in zip(*poly))
                    knots = [
                        sorted(
                            {
                                lo,
                                hi,
                                *(
                                    v + j * face.h
                                    for v in axis
                                    for j in (-3, -1, 0, 1, 3)
                                    if lo < v + j * face.h < hi
                                ),
                            }
                        )
                        for (lo, hi), axis in zip(bounds, cb)
                    ]
                    keys = tuple(
                        set().union(*(p.to_dict().keys() for p in face.fields))
                    )
                    row = sum(
                        reference(rect((x, y)), poly, face.h, face.frame, keys)
                        for x in pairwise(knots[0])
                        for y in pairwise(knots[1])
                    )
                    co = row[keys.index((0, 0))]
                    ref = np.array(
                        [
                            sum(
                                float(p.to_dict().get(k, 0)) * v
                                for k, v in zip(keys, row)
                            )
                            / u
                            for p, u in zip(face.fields, (1, np.pi, 1))
                        ]
                    )
                assert np.isclose(con, co, rtol=1e-8, atol=1e-22)
                assert np.allclose(vec, ref, rtol=1e-8, atol=1e-22), (vec, ref)
                print(
                    "paper, axis-aligned, projection ms and maximum scaled physical-area difference",
                    face is P,
                    poly != oblique,
                    ms,
                    np.max(abs(vec - ref)) / max(abs(ref)),
                    flush=True,
                )
        funcs = (*P.fields[:2], RING.constant(1))
        for fun in (project_fields, projected_fields):
            (v, k), t = timed(fun, P.poly, oblique, P.h, P.frame, funcs)
            assert k == 24
            print(fun.__name__, t, v, flush=True)
        print(
            "repeat medians paper oblique/axis, process RSS",
            median(timed(P.camera, oblique)[1] for _ in range(5)),
            median(timed(P.camera, rects[0])[1] for _ in range(7)),
            resource.getrusage(0).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
