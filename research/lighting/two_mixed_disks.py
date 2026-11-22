"""Two independent geometric source shapes on a native paper and a two-disk angular wall."""

from dataclasses import replace
from fractions import Fraction as Fr
from functools import cache
from itertools import product
from time import perf_counter

import mpmath as mp
import sympy as sp

from .disk_mixed_wall import disk_weighted, native_crossing, patches, profile, shape
from .disk_return_moments import footprint, lamp_angle, val
from .prepared_bilinear_crossing import CornerField
from .studio_disk_handoff import disk_segment
from .studio_lamp_certificate import ranges, read, rectangles, scene, window_edge
from .window_weighted_exchange import t, tent_segments


def cross_norm(first, second):
    bounds, radii = shape(first)
    other = shape(second)[1]
    shift = [
        sp.Rational(v) - sp.Rational(u) for u, v in zip(first.center, second.center)
    ]

    @cache
    def pair(d, a, b, ends):
        total = 0
        for l, r, f in tent_segments(0, a, ends):
            for lo, hi, g in tent_segments(d, b, ends):
                start, end = max(l, lo), min(r, hi)
                if start < end:
                    anti = sp.Poly(f * g, t).integrate().as_expr()
                    total += anti.subs(t, end) - anti.subs(t, start)
        return total

    return sum(
        sp.prod(pair(d, a, b, e) for d, e in zip(shift, bounds)) / 16 ** (i + j)
        for i, a in enumerate(radii)
        for j, b in enumerate(other)
    )


def shift_pieces(pieces, donor, origin):
    ds = [sp.Rational(v) - sp.Rational(u) for v, u in zip(donor.center, origin.center)]
    return [
        (
            tuple(tuple(z + d for z in ends) for d, ends in zip(ds, box)),
            tuple((a - b * d, b) for d, (a, b) in zip(ds, factors)),
            weight,
        )
        for box, factors, weight in pieces
    ]


def certify(gs):
    f, s = gs
    assert f.center[0] == s.center[0] and f.gap == s.gap and f.radius == s.radius
    h = f.gap
    dist = abs(f.center[1] - s.center[1])
    assert 2 * f.radius < dist < 3 * h / 5
    mid = (f.center[1] + s.center[1]) / 2
    assert all(
        lo < z - h / 4 < z + h / 4 < hi
        for (lo, hi), z in zip(f.paper, (f.center[0], mid))
    )
    q = f.paper_gain * f.wall_gain
    rr = f.radius / h
    # Scale-invariant bounds: S is dimensionless, M and N are areas.
    # The Neumann norm below proves invertibility of a finite 4x4 equation.
    small = 2 * q * Fr(16, 15) * rr**2 / 64
    Scap = Fr(1, 64 * 3) * Fr(16, 21) ** 2 / (1 - small)
    assert small < 1
    # g_i g_j on the shared central square bounds every cross norm below.
    assert (
        2 * q * Scap * Fr(16, 15) * Fr(22, 7) * rr**2
        < Fr(1, 4) * (Fr(3, 4) * Fr(9, 20)) ** 2
    )
    for g in gs:
        _, radii = shape(g)
        for j in range(len(radii) - 1):
            lo = Fr(0) if j == 0 else Fr(2) ** (j - 1)
            hi = Fr(2) ** j
            zmax = rr**2 / (1 + max(0, lo - dist / h - rr) ** 2) ** 2
            assert 2 * q * Scap * zmax < Fr(1, 64 * 16**j)
            assert Fr(16, 15 * 16**j) * (1 + (Fr(71, 50) * hi + rr) ** 2) ** 2 <= 64


def lamp_on(data, g):
    region = tuple((a - g.radius, a + g.radius) for a in g.center)
    audit = rectangles(data, region)
    assert all(
        v == "clear"
        for k, v in audit.items()
        if k not in ("window-above", "north-wall")
    )
    status = audit["window-above"]
    local = replace(g, light=tuple(data["lamp"][:2]))
    if status == "blocked":
        return mp.mpf(0), status
    if status == "clear":
        return lamp_angle(g.center, g.radius, local.light, g.height), status
    slope = window_edge(data, region)
    return disk_segment(local, slope), status


def verify():
    data = scene()
    upper = ranges(next(s for s in data["sheets"] if s["id"] == "window-above"))
    lx, ly, z = data["lamp"]
    ox = Fr(-597, 1000)
    oy = ly + (upper[1][0] - ly) * (ox - lx) / (upper[0][0] - lx) + Fr(3, 1000)
    gs = tuple(read((ox, oy - d), data, window_cut=True)[0] for d in (0, Fr(22, 1000)))
    certify(gs)
    start = perf_counter()
    pieces = [tuple(patches(g)) for g in gs]
    corners = [CornerField.compile(p, g.gap) for p, g in zip(pieces, gs)]
    N = mp.matrix(2)
    M = mp.matrix(2)
    for i, j in product(range(2), repeat=2):
        N[i, j] = val(cross_norm(gs[i], gs[j])) if j >= i else N[j, i]
        M[i, j] = disk_weighted(shift_pieces(pieces[j], gs[j], gs[i]), gs[i])
    q = val(gs[0].paper_gain * gs[0].wall_gain)
    alpha = 1 / (64 * mp.pi * val(gs[0].gap) ** 2)
    B = mp.pi * val(gs[0].radius) ** 2
    index = tuple(product(range(2), repeat=2))
    Q = mp.eye(4)
    for a, (i, j) in enumerate(index):
        for k in range(2):
            Q[a, index.index((k, i))] += alpha * q * M[k, j]
    values = mp.lu_solve(Q, mp.matrix([alpha * N[i, j] for i, j in index]))
    S = mp.matrix([[values[2 * i + j] for j in range(2)] for i in range(2)])
    assert mp.norm(S - alpha * (N - q * S.T * M)) < mp.mpf("1e-39")
    K = mp.eye(2) / alpha - q * (M - B * S)
    shared = mp.inverse(K) * q
    print(
        "material moments / response seconds",
        perf_counter() - start,
        "prepared independent shapes",
        len(corners),
        flush=True,
    )
    # Certify a fresh balance by expanding in the four independent physical profiles
    # g_1,g_2,z_1,z_2. Any Gram read of z_i*z_j disappears identically when the
    # z-shaped residual vanishes; no such moment is assumed computable here.
    C = alpha * mp.eye(2)
    Ar = mp.matrix(4, 2)
    Ar[:2, :] = C
    Ar[2:, :] = -q * S * C
    Zr = mp.matrix(4, 2)
    Zr[2:, :] = mp.eye(2)
    Gr = mp.matrix(4, 2)
    Gr[:2, :] = mp.eye(2)
    fresh = Gr - q * (Ar * M + Zr * S - Ar * (B * S))
    assert mp.norm(fresh - Ar * K) < mp.mpf("1e-39")
    adjusted = dict(data, lamp=(lx, ly + Fr(16, 1000), z))
    drives = []
    for case in (data, adjusted):
        amps, states = zip(*(lamp_on(case, g) for g in gs))
        drives.append(mp.matrix([val(g.intensity) * v for v, g in zip(amps, gs)]))
        print("source", states, "moments", *[mp.nstr(v, 11) for v in amps], flush=True)
    assert all(v > 0 for v in drives[0]) and drives[1][0] == 0 < drives[1][1]
    for D in (*drives, drives[0] + drives[1]):
        L = shared * D
        # Independently recover both free coefficients from the top fresh rows.
        target = q * Ar * D
        l2 = mp.lu_solve(fresh[:2, :], target[:2, :])
        assert mp.norm(l2 - L) + mp.norm(fresh * l2 - target) < mp.mpf("1e-39")
        print("paper amplitudes", *[mp.nstr(x, 13) for x in L], flush=True)
        # All four spatial profiles are actual functions in the original field equation.
        for point in (gs[0].center, gs[1].center, (Fr(9, 10), Fr(5, 2))):
            gp = mp.matrix(
                [profile(*(val(v - o) for v, o in zip(point, g.center)), g) for g in gs]
            )
            zp = mp.matrix([footprint(point, g.center, g.gap, g.radius) for g in gs])
            ap = alpha * (gp - q * S.T * zp)
            physical = q * (ap.T * (D + M * L - B * S * L) + zp.T * S * L)[0]
            assert abs(physical - (gp.T * L)[0]) < mp.mpf("1e-39")
    # Ordinary illumination V_P L on either disk is a linear combination of the two
    # independently compiled corners. Verify each old directional wall leg.
    for g in gs:
        for source, ps, field in zip(gs, pieces, corners):
            rel = tuple(val(v - o) for v, o in zip(g.center, source.center))
            assert abs(
                native_crossing(*rel, ps, source) - field(*map(float, rel))
            ) < mp.mpf("1e-11")

    from math import cos, pi, sin

    from scipy.integrate import dblquad

    from .offset_mirror_disks import circle_exchange
    from .studio_disk_handoff import FrontVisibility
    from .tilted_mirror_handoff import Mirror

    # Mount a single finite mirror after both material functions and the response are frozen.
    mirror = Mirror(
        Fr(1, 10),
        Fr(4, 5),
        Fr(3, 5),
        (Fr(-7, 1000), Fr(1, 125)),
        (Fr(-37, 1000), Fr(1, 100)),
    )
    for g in gs:
        delta = g.center[1] - gs[0].center[1]
        replace(mirror, y_bounds=tuple(y - delta for y in mirror.y_bounds)).certify(g)
    front = FrontVisibility.prepare(data, gs[0], mirror)
    start = perf_counter()
    diag = mirror.exchange(gs[0].radius)
    sep = gs[0].center[1] - gs[1].center[1]
    cross = circle_exchange(mirror, gs[0].radius, sep)
    print(
        "offset-circle compilation ms",
        1000 * (perf_counter() - start),
        "exchange",
        mp.nstr(cross, 18),
        flush=True,
    )
    check = dblquad(
        lambda r, t: r * float(mirror.view_factor(r * cos(t), float(sep) + r * sin(t))),
        0,
        2 * pi,
        0,
        float(gs[0].radius),
        epsabs=1e-17,
    )[0]
    assert abs(float(cross) - check) < 1e-18 and 0 < cross < diag
    G = mp.matrix([[diag, cross], [cross, diag]])
    wall = val(gs[0].wall_gain)
    # Factor the optical geometry once. Material edits use this 2x2 matrix.
    gain_matrix = shared * G * wall * S
    for k in (mp.mpf(".70"), mp.mpf(".35")):
        dressed = mp.inverse(mp.eye(2) - k * gain_matrix) * shared
        for load, D in enumerate(drives):
            L = dressed * D
            Y = k * wall * S * L
            physical = mp.eye(4)
            physical[:2, :2], physical[:2, 2:] = fresh[:2, :], -q * Ar[:2, :] * G
            physical[2:, :2] = -k * wall * S
            supply = mp.matrix(4, 1)
            supply[:2, :] = q * Ar[:2, :] * D
            result = mp.lu_solve(physical, supply)
            assert mp.norm(result[:2, :] - L) + mp.norm(result[2:, :] - Y) < mp.mpf(
                "1e-39"
            )
            assert mp.norm(fresh * L - q * Ar * (D + G * Y)) < mp.mpf("1e-39")
            clip = (
                val(mirror.down)
                * val(gs[0].radius) ** 2
                * (mp.pi / 6 + mp.sqrt(3) / 4)
                * (Y[0] / 2 + Y[1])
            )
            print(
                "lamp",
                load,
                "mirror",
                k,
                "paper changes",
                *[mp.nstr(u, 10) for u in L - shared * D],
                "asymmetric clip",
                mp.nstr(clip, 15),
                flush=True,
            )
            for i, g in enumerate(gs):
                # A camera aimed in the local normal direction at each projected disk centre.
                local_y = g.center[1] - gs[0].center[1]
                assert (
                    front.reflected(
                        mirror,
                        0,
                        local_y,
                        (mirror.nx, 0, -mirror.down),
                        gs[0],
                        Y[0],
                        k,
                        ((gs[1].center, gs[1].radius, Y[1]),),
                    )
                    == Y[i]
                )

            def wall_field(w, p, load=load, L=L, Y=Y):
                i = next(
                    (
                        i
                        for i, g in enumerate(gs)
                        if sum((v - o) ** 2 for v, o in zip(w, g.center)) <= g.radius**2
                    ),
                    None,
                )
                if i is None:
                    return 0
                g = gs[i]
                gp = mp.matrix(
                    [
                        profile(*(val(v - o) for v, o in zip(p, scene.center)), scene)
                        for scene in gs
                    ]
                )
                zp = mp.matrix(
                    [
                        footprint(p, scene.center, scene.gap, scene.radius)
                        for scene in gs
                    ]
                )
                ap = alpha * (gp - q * S.T * zp)
                K = val(g.gap) ** 2 / (
                    mp.pi
                    * (val(g.gap) ** 2 + sum(val(a - b) ** 2 for a, b in zip(p, w)))
                    ** 2
                )
                lobe = ap[i] / K if front.inside(p, g.paper) else 0
                lx, ly, _ = (data, adjusted)[load]["lamp"]
                slope = (upper[1][0] - ly) / (upper[0][0] - lx)
                h = val(g.height)
                direct = (
                    val(g.intensity)
                    * h
                    / (h * h + val(w[0] - lx) ** 2 + val(w[1] - ly) ** 2)
                    ** mp.mpf("1.5")
                    if w[1] < ly + slope * (w[0] - lx)
                    else 0
                )
                incoming = direct
                for j, donor in enumerate(gs):
                    rel = tuple(val(v - o) for v, o in zip(w, donor.center))
                    incoming += L[j] * native_crossing(*rel, pieces[j], donor) + Y[
                        j
                    ] * mirror.view_factor(*rel, donor.radius)
                return wall * (lobe * incoming + (1 - lobe) * (S * L)[i])

            radiances = [wall_field(g.center, g.center) for g in gs]
            assert all(v > 0 for v in radiances)
            print(
                "old directional disk centres",
                *[mp.nstr(v, 12) for v in radiances],
                flush=True,
            )


if __name__ == "__main__":
    with mp.workdps(43):
        verify()
