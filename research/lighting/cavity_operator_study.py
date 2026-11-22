"""Run from repo root as a module; invocation and measurement scope in cavity-response-study.md."""

import argparse
import contextlib
import json
import platform
import resource
import runpy
import sys
from fractions import Fraction as F
from pathlib import Path
from statistics import median
from time import perf_counter

import mpmath as mp
import numpy as np
from flint import ctx
from scipy.sparse.linalg import LinearOperator, cg

from .cavity_operator_certificate import (
    RADIUS,
    TICKS,
    Certificate,
    corrected_wall_tail,
    finite_balance,
    isolated_shadow,
    wall_tail_bound,
)
from .cavity_response_operator import (
    BASE,
    Branch,
    Chart,
    Exterior,
    FrozenCavity,
    FullJoin,
    Global,
    Hierarchy,
    Join,
    RadialPair,
    WallLeg,
    WallMap,
    coupling,
    load_cavity,
    save_cavity,
)
from .clipped_lamp_moments import LampMoments
from .native_wall_outline import aperture, compact_edges
from .studio_lamp_certificate import WallLamp, ranges, rectangles, scene

HERE = Path(__file__).parent
STRIP = runpy.run_path(HERE / "cavity-strip-studio.py")
SOURCE_PROBES = ((0.25, 1.94), (-0.58, 0.99), (1.11, 1.94), (1.11, 2.92), (-0.61, 2.09))
CROP = (-0.61, -0.53, 2.04, 2.12)
WALL_CROP = (-2.49, -2.45, 1.31, 1.36)


def timed(f, repeats=1):
    times = []
    for _ in range(repeats):
        t = perf_counter()
        value = f()
        times.append(perf_counter() - t)
    return value, median(times)


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
        1 if sys.platform == "darwin" else 1024
    )


def nodal(chart, weighted):
    return chart.values(weighted).reshape(*chart.shape, 3)


def old_solve(model, q, rhs):
    return np.column_stack([model.solve(g, rhs[:, i : i + 1]) for i, g in enumerate(q)])


class Source:
    def __init__(self, wall, h, data):
        self.wall, self.h, self.data = wall, h, data
        self.leg = WallLeg(wall, h)
        physical = STRIP["studio"](24)
        self.lamp = np.array(physical["lightPosition"][:2])
        self.H = float(
            data["lamp"][2]
            - next(s["center"][2] for s in data["sheets"] if s["id"] == "north-wall")
        )
        self.mask = WallLamp(data)
        self.region_program = LampMoments.compile(
            compact_edges(prepared=aperture()), data
        )
        x, y = self.leg.centers
        # Half-cell offsets integrate across the physical shadow, including the fillet.
        # The independent certificate bounds the exact source on entire cells.
        cells = np.zeros((len(x), len(y)))
        for offset in (-0.0025, 0.0025):
            for delta in (-0.0025, 0.0025):
                for i in range(0, len(x), 32):
                    xx, yy = x[i : i + 32, None] + offset, y[None, :] + delta
                    cells[i : i + 32] += (
                        0.25 * STRIP["clear_wall"](xx, yy, physical) * self.flux(xx, yy)
                    )
        self.lamp_incidence = self.leg.transfer(cells[..., None])
        self.rect = [
            complex(x, y)
            for x, y in [
                (wall.axes[0][0], wall.axes[1][0]),
                (wall.axes[0][-1], wall.axes[1][0]),
                (wall.axes[0][-1], wall.axes[1][-1]),
                (wall.axes[0][0], wall.axes[1][-1]),
            ]
        ]

    def flux(self, x, y):
        d2 = self.H**2 + (x - self.lamp[0]) ** 2 + (y - self.lamp[1]) ** 2
        return self.H / (d2 * np.sqrt(d2))

    def incident(self, chart, rgb, bulb):
        if bulb:
            return self.leg.extract(self.lamp_incidence, chart) * rgb
        m = BASE["rectangle_gain"](self.rect, *chart.axes, self.h)
        return np.broadcast_to(m.reshape(-1, 1), (m.size, 3))

    def direct_point(self, x, y, scale):
        return (
            self.flux(x, y) * scale if self.mask.visible((F(x), F(y))) else np.zeros(3)
        )

    def direct_region(self, rect, scale):
        box = tuple((F(str(a)), F(str(b))) for a, b in zip(rect[::2], rect[1::2]))
        return float(self.region_program.region(box)) * scale


def annex(data, paper, wall, h):
    # Only now is an independent 10 x 16 cm geometry supplied to the old object.
    chart = Chart((-78, -68, 207, 223), 2)
    assert chart.box[1] < paper.box[0]
    H = data["lamp"][2] - next(
        s["center"][2] for s in data["sheets"] if s["id"] == "north-wall"
    )
    shadow = tuple(
        tuple(l + (F(n, 100) - l) * H / (H - h) for n in pair)
        for l, pair in zip(data["lamp"], zip(chart.box[::2], chart.box[1::2]))
    )
    blocked = [s for s, v in rectangles(data, shadow).items() if v == "blocked"]
    assert "window-above" in blocked
    return chart, WallMap(chart, wall, float(h))


def readouts(chart, p, w, wallvals, source, scale, light):
    paper_points = [chart.point(p, *v).tolist() for v in SOURCE_PROBES]

    def wp():
        x, y = -2.475, 1.335
        return w.point(wallvals, x, y) + (
            source.direct_point(x, y, scale) if light else 1.0
        )

    def wr():
        a, b, c, d = WALL_CROP
        return w.region(wallvals, WALL_CROP) + (
            source.direct_region(WALL_CROP, scale) if light else (b - a) * (d - c)
        )

    point, t1 = timed(lambda: chart.point(p, -0.609, 2.091), 31)
    reg, t2 = timed(lambda: chart.region(p, CROP), 21)
    wpt, t3 = timed(wp, 7)
    wrg, t4 = timed(wr, 3)
    return dict(
        hidden_rgb=paper_points,
        paper_clip=reg.tolist(),
        wall_rgb=wpt.tolist(),
        wall_clip=wrg.tolist(),
        seconds=dict(paper_point=t1, paper_region=t2, wall_point=t3, wall_region=t4),
    )


def check_sources(p, w, data):
    sheets = {s["id"]: s for s in data["sheets"]}
    for ch, name in [(p, "print-paper"), (w, "north-wall")]:
        true = sum((tuple(v) for v in ranges(sheets[name])[:2]), ())
        assert max(abs(F(a, 100) - b) for a, b in zip(ch.box, true)) < F(1, 10**15)
    return sheets


def run(kind, archive):
    start = perf_counter()
    ctx.prec, mp.mp.dps = 270, 55
    data, tscene = timed(scene)
    p, w = (
        Chart((-61, 111, 96, 292), 2 if kind == "hierarchy2cm" else 4),
        Chart((-340, 340, 0, 370), 2, moments=False),
    )
    sheets = check_sources(p, w, data)
    h = sheets["print-paper"]["center"][2] - sheets["north-wall"]["center"][2]
    rp, rw, power = (
        np.array(v, float)
        for v in (
            sheets["print-paper"]["color"],
            sheets["north-wall"]["color"],
            data["rgb"],
        )
    )
    q, scale = rp * rw, rw * power
    source, ts = timed(lambda: Source(w, float(h), data))
    exterior = Exterior(w, float(h))
    pair, tB = timed(lambda: RadialPair(p, float(h), exterior))
    pmap, tm = timed(lambda: WallMap(p, w, float(h)))
    model, tf = timed(
        lambda: (
            Global(pair, int(kind[6:]))
            if kind.startswith("global")
            else Hierarchy(pair, q, compact=kind == "hierarchy2cm")
        )
    )
    frozen = FrozenCavity(p, pmap, model, rp, rw, source.leg)
    ready = perf_counter() - start
    rank = (
        len(model.s)
        if isinstance(model, Global)
        else dict(
            leaves=model.leaves,
            off_diagonal_ranks=model.ranks,
            bare_factor_bytes=model.bare_bytes,
        )
    )
    kdim = len(p.xy)
    meta = dict(
        candidate=kind,
        complete_preparation_s=ready,
        paper_nodes=kdim,
        rank=rank,
        paper_reflectance=rp.tolist(),
        wall_reflectance=rw.tolist(),
        lamp_power=power.tolist(),
        gap=float(h),
        wall_tail_native=wall_tail_bound(
            ranges(sheets["north-wall"])[:2], ranges(sheets["print-paper"])[:2], h
        ),
        construction_seconds=dict(
            scene=tscene,
            finite_sources_and_shadow_region_program=ts,
            radial_assembly=tB,
            factor=tf,
            wall_recovery_map=tm,
        ),
        frozen_factor_bytes=model.nbytes,
        wall_recovery_kernel_bytes=pmap.kernel.nbytes,
        source_geometry_grid_bytes=source.leg.kernel.nbytes,
        cached_unit_bulb_incident_bytes=source.lamp_incidence.nbytes,
        chart_bytes=sum(
            v.nbytes
            for v in [
                p.xy,
                w.xy,
                *p.axes,
                *w.axes,
                p.L.data,
                p.L.indices,
                p.L.indptr,
                p.LT.data,
                p.LT.indices,
                p.LT.indptr,
            ]
        ),
        prep_peak_rss_bytes=rss(),
        base={},
        attached={},
    )
    pbounds = ranges(sheets["print-paper"])[:2]
    meta["finite_wall_correction_terms"] = len(exterior.boxes)
    meta["remaining_wall_bound_native"] = corrected_wall_tail(
        meta["wall_tail_native"], exterior, [pbounds], h
    )
    saved = {}
    for label, light in [("uniform", False), ("bulb", True)]:

        def base():
            return frozen.settle(source.incident(p, scale, light))

        (rhs, balanced, v, wallvals), tt = timed(base, 3)
        _, tinv = timed(lambda: old_solve(model, q, rhs), 11)
        saved[label] = (balanced, v, wallvals)
        obs = readouts(p, v, w, wallvals, source, scale, light)
        meta["base"][label] = dict(
            settle_and_publish_s=tt, paper_factor_apply_s=tinv, **obs
        )
    pose = json.loads(
        (HERE.parents[1] / "benchmarks/room-cavity-source.json").read_text()
    )["poses"][0]
    assert pose["angle"] == 24 and pose["slats"] == 1
    bulb_points = np.array(meta["base"]["bulb"]["hidden_rgb"][:4])
    inside = (np.asarray(pose["lower"]) <= bulb_points) & (
        bulb_points <= np.asarray(pose["upper"])
    )
    meta["archived_bulb_probe_intervals"] = dict(
        inside=inside.tolist(), passed=int(inside.sum()), total=inside.size
    )
    # Original isolated-pair control in check-finite-cavity.py: same lamp and
    # wall, with only the physical projected paper shadow in its supply.
    (sx0, sx1), (sy0, sy1) = isolated_shadow(data)
    x, y = source.leg.centers

    def overlap(axis, a, b):
        return np.clip(
            (np.minimum(axis + 0.005, float(b)) - np.maximum(axis - 0.005, float(a)))
            * 100,
            0,
            1,
        )

    lit = 1 - overlap(x, sx0, sx1)[:, None] * overlap(y, sy0, sy1)
    iso = source.leg.transfer((lit * source.flux(x[:, None], y))[..., None])
    irhs, _, ip, iw = frozen.settle(source.leg.extract(iso, p) * scale)
    del iso
    original = json.loads(
        (HERE.parents[1] / "benchmarks/finite-cavity-equilibrium.json").read_text()
    )
    finite_rows = []
    # The last two archived entries translate the wall away from its native pose.
    for row in original["finite_schur"][:5]:
        endpoints = np.array([row["source"], row["receiver"]])
        bulk = BASE["bulk_values"](
            np.array([np.linalg.norm(endpoints[1] - endpoints[0])]), float(h)
        )[0]
        cols = exterior.raw(endpoints)
        removed = cols[0] @ cols[1]
        finite_rows.append(
            dict(
                original=row["value"],
                raw_bulk=float(bulk),
                removed=float(removed),
                remaining=float(bulk - removed - row["value"]),
            )
        )
    assert all(0 < row["removed"] and row["remaining"] >= -1e-12 for row in finite_rows)
    meta["exterior_kernel_checks"] = finite_rows
    references = original["finite_paper_infinite_wall_references"]
    meta["isolated_bulb_control"] = dict(
        center=p.point(ip, 0.25, 1.94).tolist(),
        archived_fine_center=references[-1]["lamp_paper_rgb"][0],
    )
    # Two independent source spaces and a signed superposition, same frozen factors.
    x, y = p.xy.T
    emission = np.column_stack([np.cos(3 * x) * np.sin(2 * y), x / 2, (y - 1.5) / 3])
    extra = frozen.settle(0.0, emission)
    mixed = frozen.settle(source.incident(p, scale, True), emission)
    linear_error = max(
        np.max(abs(mixed[i] - extra[i] - saved["bulb"][i - 1])) for i in (1, 2, 3)
    )
    assert linear_error < 2e-12
    meta["independent_paper_and_wall_superposition_max"] = float(linear_error)
    # Check FFT assembly using full, independently constructed physical rows.
    z = np.random.default_rng(287).normal(size=kdim)
    sample = np.unique(np.r_[0, kdim - 1, np.arange(3, kdim, 171)])
    rows = pair.block(pair.support(sample), pair.support(pair.indices))
    assert np.max(abs(rows @ z - pair.apply(z)[sample])) < 1e-12
    # Reproduce the deterministic pre-inversion hierarchy for independent
    # finite arithmetic checks, after timing/serializing the frozen response.
    audit = (
        Branch(
            pair,
            pair.indices,
            pair.support(pair.indices),
            p.weighted(np.ones(kdim)),
            80,
            3e-4,
            np.random.default_rng(9421),
        )
        if kind.startswith("hierarchy")
        else None
    )
    # Direct comparison with 80 old bare return applications on this same nodal model.
    rhs = p.weighted(source.incident(p, scale, True) * rp)

    def eighty():
        u = rhs.copy()
        for _ in range(80):
            u = rhs + np.column_stack([pair.apply(f) for f in u.T]) * q
        return u

    reference, t80 = timed(eighty)
    meta.update(
        eighty_uncompressed_bare_returns_s=t80,
        paper_max_rgb_vs_80=np.max(
            abs(p.values(reference - saved["bulb"][0])), axis=0
        ).tolist(),
    )
    _, tsave = timed(lambda: save_cavity(archive, frozen, float(h), w))
    loaded, tload = timed(lambda: load_cavity(archive))
    base_check = loaded.settle(source.incident(p, scale, True))
    reload_error = max(
        np.max(abs(a - b)) for a, b in zip(base_check[1:], saved["bulb"])
    )
    assert reload_error < 1e-12
    meta.update(
        archive_bytes=archive.stat().st_size,
        archive_save_s=tsave,
        archive_load_s=tload,
        max_reloaded_field_error=float(reload_error),
    )

    # Public complete operator: a newly supplied wall field, its direct
    # point and area functions, plus an independent signed hidden paper input.
    def affine(x, y):
        return (1 + 0.05 * np.asarray(x) + 0.07 * np.asarray(y))[..., None] * np.array(
            [1.0, 0.8, 0.4]
        )

    def affine_area(rect):
        a, b, c, d = rect
        return (b - a) * (d - c) * affine((a + b) / 2, (c + d) / 2)

    cells = affine(source.leg.centers[0][:, None], source.leg.centers[1])

    def new_supply():
        return loaded.from_wall_cells(cells, affine, affine_area, emission)

    later, tnew = timed(new_supply, 3)
    z = frozen.from_wall_cells(cells, affine, affine_area, emission)
    err = max(
        np.max(abs(z.paper_values - later.paper_values)),
        np.max(abs(z.wall_return - later.wall_return)),
    )
    assert err < 2e-12
    meta["new_rgb_wall_and_paper_supply"] = dict(
        embedding_and_publication_s=tnew,
        reload_max=float(err),
        wall_point=later.point(loaded.wall, -0.73, 2.15).tolist(),
        paper_region=later.region(loaded.paper, CROP).tolist(),
    )
    (j, jmap), tgeom = timed(lambda: annex(data, p, w, h))
    join, tjoin = timed(
        lambda: Join(loaded.factor, loaded.paper, j, float(h), q, rw, exterior)
    )
    full_join, full_time = timed(
        lambda: FullJoin(loaded.factor, loaded.paper, j, float(h), q, rw, exterior)
    )
    cross = join.U @ join.V.T
    meta.update(
        connection_rank=join.U.shape[1],
        full_connection_bytes=full_join.nbytes,
        full_connection_seconds=full_time,
        connection_relative_frobenius_tail=join.relative_frobenius_tail,
    )
    geometry_tail = wall_tail_bound(
        ranges(sheets["north-wall"])[:2], ranges(sheets["print-paper"])[:2], h, j
    )
    meta.update(
        connection_seconds=tjoin,
        annex_geometry_and_recovery_map_s=tgeom,
        join_bytes=join.nbytes,
        patch_nodes=len(j.xy),
        joined_wall_tail=geometry_tail,
        join_recovery_kernel_bytes=jmap.kernel.nbytes,
    )
    jbounds = tuple((F(a, 100), F(b, 100)) for a, b in zip(j.box[::2], j.box[1::2]))
    meta["remaining_wall_bound_joined"] = corrected_wall_tail(
        geometry_tail, exterior, [pbounds, jbounds], h
    )
    cert, tc = timed(lambda: Certificate(data, w, h))
    meta.update(certificate_setup_s=tc, uncertain_lamp_cells=cert.uncertain_cells)

    def certify(fields, wf, light):
        ret = cert.run(fields, wf, light, rp, rw, power)
        bound = meta[
            "remaining_wall_bound_joined"
            if len(fields) > 1
            else "remaining_wall_bound_native"
        ]
        vmax = np.maximum.reduce([np.max(abs(f), axis=(0, 1)) for _, f, _ in fields])
        ret["wall_boundary_schur_residual_alone"] = [
            (g * rw * bound * vmax * (1 + 1e-12)).tolist() for _, _, g in fields
        ]
        return ret

    meta["isolated_bulb_control"]["certificate"] = certify(
        [(p, ip, rp)], iw, "isolated"
    )
    meta["isolated_bulb_control"]["finite_arithmetic_residual"] = finite_balance(
        model, audit, p, ip, irhs, q, rw
    )
    for label, light in [("uniform", False), ("bulb", True)]:
        b, old, wo = saved[label]
        meta["base"][label]["certificate"] = certify([(p, old, rp)], wo, light)
        drives = p.weighted(source.incident(p, scale, light) * rp)
        meta["base"][label]["finite_arithmetic_residual"] = finite_balance(
            model, audit, p, old, drives, q, rw
        )
        for gain in (0.35, 0.70):

            def changed():
                inc = j.weighted(source.incident(j, scale, light))
                bp, bj = join.update(b, inc, gain)
                pp, jj = nodal(p, bp), nodal(j, bj)
                return bp, bj, pp, jj, wo + rw * (pmap.apply(pp - old) + jmap.apply(jj))

            (bp, bj, pp, jj, wf), total = timed(changed, 3)
            inc = j.weighted(source.incident(j, scale, light))
            _, tu = timed(lambda: join.update(b, inc, gain), 11)
            full_solution, full_update = timed(
                lambda: full_join.update(b, inc, gain), 11
            )
            join_diff = max(
                np.max(abs(ch.values(x - y)))
                for ch, x, y in zip((p, j), (bp, bj), full_solution)
            )
            # Independent full uncompressed augmented system. CG is verification only.
            fresh_cross = coupling(p, j, float(h), exterior)
            bare = coupling(j, j, float(h), exterior)
            fresh = []
            drives = p.weighted(source.incident(p, scale, light) * rp)
            for c, g in enumerate(q):
                old_to_j = gain * rw[c]
                scale_p, scale_j = np.sqrt(g), np.sqrt(old_to_j)

                def system(u):
                    a, jj = u[:kdim], u[kdim:]
                    return (
                        u
                        - np.r_[
                            g * pair.apply(a)
                            + (scale_p * scale_j) * (fresh_cross @ jj),
                            (scale_p * scale_j) * (fresh_cross.T @ a)
                            + old_to_j * (bare @ jj),
                        ]
                    )

                f = np.r_[drives[:, c] / scale_p, gain * inc[:, c] / scale_j]
                M = LinearOperator((len(f), len(f)), matvec=system, dtype=float)
                u, info = cg(M, f, rtol=5e-14, atol=0.0)
                assert info == 0 and np.linalg.norm(
                    system(u) - f
                ) < 1e-12 * np.linalg.norm(f)
                sol = np.r_[scale_p * u[:kdim], scale_j * u[kdim:]]
                fresh.append(sol)
            ref = np.array(fresh).T
            delta = np.max(abs(p.values(bp - ref[:kdim])), axis=0)
            jdelta = np.max(abs(j.values(bj - ref[kdim:])), axis=0)

            # Repeated application of the complete frozen old inverse for the patch
            # feedback recurrence. Same compressed old model as the small solve.
            def repeat_join():
                f = gain * (inc + cross.T @ b * rw)
                z = f.copy()
                for _ in range(80):
                    old_response = old_solve(model, q, cross @ z) * q
                    z = f + gain * rw * (bare @ z + cross.T @ old_response)
                return z

            z, told = timed(repeat_join)
            err = np.max(abs(j.values(z - bj)))
            assert err < 1e-10
            pose = dict(
                known_connector_update_and_publish_s=total,
                small_solve_and_lift_s=tu,
                cold_attachment_and_publish_s=tgeom + tjoin + total,
                old_return_calls_80_s=told,
                full_connection_update_algebra_s=full_update,
                connection_rank_truncation_nodal_difference=float(join_diff),
                small_solve_vs_80_max=err,
                vs_fresh_uncompressed_nodal_rgb=[delta.tolist(), jdelta.tolist()],
                paper_clip_change=(p.region(pp, CROP) - p.region(old, CROP)).tolist(),
                patch_center=j.point(jj, -0.73, 2.15).tolist(),
                patch_center_oneway=j.point(
                    nodal(j, gain * (inc + cross.T @ b * rw)), -0.73, 2.15
                ).tolist(),
                patch_region=j.region(jj, (-0.77, -0.70, 2.085, 2.19)).tolist(),
                **readouts(p, pp, w, wf, source, scale, light),
            )
            _, pose["seconds"]["reflector_point"] = timed(
                lambda: j.point(jj, -0.73, 2.15), 21
            )
            _, pose["seconds"]["reflector_region"] = timed(
                lambda: j.region(jj, (-0.77, -0.70, 2.085, 2.19)), 21
            )
            pose["finite_arithmetic_residual"] = finite_balance(
                model, audit, p, pp, drives, q, rw, (j, jj, inc, gain, cross, bare)
            )
            pose["certificate"] = certify(
                [(p, pp, rp), (j, jj, np.full(3, gain))], wf, light
            )
            meta["attached"][f"{label}_{gain}"] = pose
    meta.update(
        entire_process_peak_rss_bytes=rss(),
        computer=platform.machine(),
        python=platform.python_version(),
        certificate_step=1 / TICKS,
        certificate_radius=RADIUS / TICKS,
        field_bytes=old.nbytes + wo.nbytes,
        patch_field_bytes=jj.nbytes,
    )
    return meta


def audit_archive(archive, measured):
    """Fresh-process replay of the public attachment API and positivity checks."""
    import hashlib

    frozen = load_cavity(archive)
    p, w = frozen.paper, frozen.wall
    ctx.prec, mp.mp.dps = 270, 55
    data = scene()
    h = frozen.input_map.h
    source = Source(w, h, data)
    j, jmap = annex(data, p, w, F(h))
    join = frozen.attach(j)
    scale = frozen.rw * np.array(data["rgb"], float)
    audit = {}
    for label, light in (("uniform", False), ("bulb", True)):
        _, b, old, wo = frozen.settle(source.incident(p, scale, light))
        for gain in (0.0, 0.35, 0.70):
            if gain:
                bp, bj = join.update(
                    b, j.weighted(source.incident(j, scale, light)), gain
                )
                pp, jj = nodal(p, bp), nodal(j, bj)
                wf = wo + frozen.rw * (frozen.wall_map.apply(pp - old) + jmap.apply(jj))
                observed = measured["attached"][f"{label}_{gain}"]
                assert (
                    np.max(abs(j.point(jj, -0.73, 2.15) - observed["patch_center"]))
                    < 2e-12
                )
            else:
                pp, wf, observed = old, wo, measured["base"][label]
            error = np.max(abs(p.point(pp, 0.25, 1.94) - observed["hidden_rgb"][0]))
            assert error < 2e-12
            ids = np.unravel_index(np.argmin(pp), pp.shape)
            audit[f"{label}_{gain}"] = dict(
                paper_min_rgb=pp.min(axis=(0, 1)).tolist(),
                most_negative_or_smallest_paper_xy=[
                    p.axes[i][ids[i]] for i in range(2)
                ],
                wall_indirect_min_rgb=wf.min(axis=(0, 1)).tolist(),
                center_replay_max=float(error),
            )
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return dict(sha256=digest, cases=audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "candidate", choices=["global64", "global192", "hierarchy", "hierarchy2cm"]
    )
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--replay",
        action="store_true",
        help="Audit an existing archive and retain its timings",
    )
    args = parser.parse_args()
    archive = args.output.with_suffix(".npz")
    with contextlib.redirect_stdout(sys.stderr):
        result = (
            json.loads(args.output.read_text())
            if args.replay
            else run(args.candidate, archive)
        )
        assert result["candidate"] == args.candidate
        result["archive_audit"] = audit_archive(archive, result)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
