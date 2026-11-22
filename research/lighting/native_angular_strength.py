"""Absolute lamp throughput of physically specified square angular lobes on the native wall."""

from fractions import Fraction as Fr
from itertools import pairwise, product
from math import sqrt
from statistics import median
from time import perf_counter_ns

import mpmath as mp
import numpy as np
from flint import ctx
from scipy.integrate import quad

from .clipped_lamp_moments import LampMoments
from .cosine_lamp_native_patch import midpoint
from .disk_return_moments import val
from .native_paper_matte_port import Frozen, Matte
from .native_paper_umbra import area
from .native_wall_outline import aperture, compact_edges, conic
from .planar_native_umbra import arrangement
from .radial_hidden_paper import box, mids
from .studio_lamp_certificate import scene


def physical_slopes(old):
    # R=1/2 and the 5:4 progression specify the material. Once 2 R² >= D²/h²,
    # all further densities are already dominated by the globally present background.
    g = old.g
    D2 = max(
        sum(max((x - y) ** 2 for x, y in product(w, p)) for w, p in zip(g.W, s))
        for s in (g.P, *old.reservations)
    )
    r = Fr(1, 2)
    result = []
    while 2 * (r * g.gap) ** 2 < D2:
        result.append(r)
        r *= Fr(5, 4)
    return tuple(result)


def section(label, v):
    (c, b, a, d, e, f), side = label
    v = mp.mpf(v)
    c = (f * v + a) * v + c
    b = b + e * v
    if not d:
        return float(-c / b)
    return float(
        (-b + side * (1 if d > 0 else -1) * mp.sqrt(max(0, b * b - 4 * d * c)))
        / (2 * d)
    )


def area_reference(prep, old, target, point):
    # Verification only. Integrate the original vertical visibility spans. The inner
    # integral of the lamp times an affine overlap weight is elementary on each x strip.
    tri, rows, _ = prep
    x0, y0 = map(float, tri[0][:2])
    dx, dy = float(tri[1][0] - tri[0][0]), float(tri[2][1] - tri[0][1])
    S = old.lamp[0]
    lx, ly = map(float, S.lamp)
    H = float(S.H)
    T = (
        tuple((float(x), float(x)) for x in target)
        if point
        else np.array(target, float)
    )

    def axial(b, r):
        a, h = b
        if point:
            return ((a - r, a + r, 0, 1),)
        u, v = sorted((a + r, h - r))
        return (
            (a - r, u, 1, r - a),
            (u, v, 0, min(h - a, 2 * r)),
            (v, h + r, -1, h + r),
        )

    bands = [(k, axial(T[0], float(r)), axial(T[1], float(r))) for r, k in old.bands]
    xcuts = {s for _, xs, _ in bands for b in xs for s in b[:2]}
    ycuts = {s for _, _, ys in bands for b in ys for s in b[:2]}
    for edge in S.edges:
        for cut in xcuts:
            for t in edge.roots_at(0, mp.mpf(cut) - val(S.lamp[0])):
                ycuts.add(float(edge.point(t).imag + val(S.lamp[1])))
    background = old.base * (1 if point else float(area(target)))

    def row(y, spans):
        B = H * H + (y - ly) ** 2

        def primitive(x, k, c):
            X = x - lx
            return H * ((c + k * lx) * X / B - k) / sqrt(B + X * X)

        total = 0
        for left, right in spans:
            xl, xr = (x0 + dx * section(t, (y - y0) / dy) for t in (left, right))
            total += background * (primitive(xr, 0, 1) - primitive(xl, 0, 1))
            for k, xs, ys in bands:
                yweight = next((c + s * y for a, b, s, c in ys if a < y < b), 0)
                if yweight:
                    for a, b, s, c in xs:
                        l, r = max(xl, a), min(xr, b)
                        if l < r:
                            total += (
                                k * yweight * (primitive(r, s, c) - primitive(l, s, c))
                            )
        return total

    total = 0
    for l, r, spans in rows:
        if not spans:
            continue
        a, b = (y0 + dy * float(midpoint(conic["point"](u))) for u in (l, r))
        cuts = sorted({a, b, *(s for s in ycuts if a < s < b)})
        total += sum(
            quad(row, i, j, args=(spans,), epsabs=2e-16, epsrel=1e-12)[0]
            for i, j in pairwise(cuts)
        )
    return total


def timed(f, *args, **kwargs):
    start = perf_counter_ns()
    value = f(*args, **kwargs)
    return value, (perf_counter_ns() - start) / 1e6


def verify():
    import resource

    data = scene()
    with ctx.workprec(270), mp.workdps(55):
        geom, t0 = timed(arrangement["native_aperture"])
        prep, t1 = timed(lambda: aperture(geom))
        L, t2 = timed(lambda: LampMoments.compile(compact_edges(prepared=prep), data))
        F, t3 = timed(lambda: Frozen.compile(data, geom, prep, L))
        all_slopes = physical_slopes(F.core.old)
        print(
            "geometry, outline, 21 endpoint charts, single-lobe freeze ms",
            t0,
            t1,
            t2,
            t3,
            flush=True,
        )
        pts = [
            tuple(map(Fr, p))
            for p in (("-.597", "1.885"), (".25", "1.94"), ("1", "1.05"))
        ]
        # Independent bare Lambertian reference at these locations, see the native tensor-area fixture.
        bare = np.array([0.2161692219, 0.00014048512488, 0.006784653009])
        cells = ((box(("-.652", "-.625"), ("2.028", "2.055")), 0.87),)
        p = mids(cells[0][0])
        clip = tuple(((a + t) / 2, (b + t) / 2) for t, (a, b) in zip(p, cells[0][0]))
        for slopes in ((8,), (1, 8), all_slopes):
            old = F
            F, prep_ms = timed(old.recoat_source, slopes)
            f = F.core.old
            assert all(
                a.column is b.column and a.source_response is b.source_response
                for a, b in zip(old.colors, F.colors)
            )
            assert f.lamp is old.core.old.lamp
            face, attachment_ms = timed(Matte.attach, F, cells)
            j = 0
            c = F.colors[j]
            rates = [float(data["rgb"][j]), 0, 0, 0]
            emission = [0.0]
            s = face.settle(j, rates, 0.73, emission)
            E = np.vstack((F.core.active, [0, 1]))
            ar = np.r_[F.core.areas, face.areas]
            rho = np.r_[np.full(len(F.core.cells), c.rp), 0.73 * face.materials]
            K = E @ np.diag(c.tau / F.measures) @ E.T
            mat = np.diag(1 - rho * (c.sigma - E @ c.tau)) - (rho * ar)[:, None] * K
            sup = np.vstack((F.core.supplies, face.drives)) @ s.source
            direct = np.linalg.solve(mat, rho * sup)
            assert np.allclose(E.T @ direct / F.measures, s.means, rtol=2e-13, atol=0)
            assert np.isclose(direct[-1], s.mass, rtol=2e-13, atol=0)
            start = perf_counter_ns()
            actual = np.array([f.receive(q)[0] for q in pts])
            point_ms = (perf_counter_ns() - start) / 3e6
            first = c.rw * rates[0] * actual
            assert all(a > 0 for a in first)
            if slopes == all_slopes:
                assert np.all(first / bare > 64 / 625)
                for q, value in zip(pts, actual):
                    check = area_reference(prep, f, q, True)
                    print("independent point", q, value, check, flush=True)
                    assert np.isclose(value, check, rtol=2e-10, atol=0)
                expected = area_reference(prep, f, clip, False)
                assert np.isclose(f.projected(clip)[0], expected, rtol=4e-10, atol=0)
                fresh, mt = timed(
                    Frozen.compile, data, geom, prep, L, slopes=slopes
                )
                assert np.allclose(
                    fresh.core.supplies, F.core.supplies, rtol=2e-14, atol=1e-18
                )
                assert np.allclose(fresh.core.whole, F.core.whole, rtol=2e-14, atol=0)
                assert all(
                    np.allclose(x.baseline, y.baseline, rtol=2e-14, atol=0)
                    for x, y in zip(F.colors, fresh.colors)
                )
                print("fresh full frozen material ms", mt, flush=True)
            times = [
                timed(face.settle, j, rates, 0.73, emission)[1]
                for _ in range(201)
            ]
            region, cm = timed(face.new_region, clip, s)
            center = face.new_point(p, s)
            print(
                "lobes, recoat/attach/update/point/clip ms, first/fractions, new point/clip/increment, peakRSS",
                len(f.bands),
                prep_ms,
                attachment_ms,
                median(times),
                point_ms,
                cm,
                first,
                first / bare,
                center,
                region,
                face.old_point((Fr("-.59"), Fr("2.037")), s, True),
                resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                flush=True,
            )


if __name__ == "__main__":
    verify()
