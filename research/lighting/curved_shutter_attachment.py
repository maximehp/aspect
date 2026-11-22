"""Independent asymmetric return to the frozen finite/infinite-rank network."""

from collections import Counter

import sympy as sp

from .curved_shutter_feedback import prepare
from .finite_rank_planes import rectangular_plane
from .region_optics import Camera, project_rectangle
from .three_plane_feedback import Coating, Q, axes, optical_edge, scene, u, v, x, y


def check(ripple=False, matched_control=False):
    old, _, solid, source, _, frozen = prepare()
    # Freeze before selecting the new rectangle, its asymmetric angular lobes,
    # varying diffuse gain and the portion of its field read by the camera.
    fourth = rectangular_plane(
        (Q(7, 5), Q(3, 2)), (1, Q(19, 16)), 0, (3 + x) / 8, axis_x=axes[0], axis_y=axes[1]
    )
    faces = (*old, fourth)
    _, initial_coats = scene()
    lobes = (Q(1, 4), Q(3, 8)) if matched_control else (Q(1, 2), Q(3, 4))
    modulation = (Q(1, 2), Q(1, 3)) if ripple else (0, 0)
    coats = (*initial_coats, Coating(lobe_gains=lobes, depth_ripple=modulation))
    # On A-D every endpoint has Y>=1; on B-D every endpoint has X>=1.
    # D is outside the old chord hull in X and coplanar with C.
    assert fourth.geometry.x_bounds[0] > max(f.geometry.x_bounds[1] for f in old)
    assert min(fourth.geometry.x_bounds + fourth.geometry.y_bounds) > solid.box_limit
    counts = Counter()
    laws = [optical_edge(faces, coats, i, 3, [], counts) for i in range(3)]
    assert [t.rank for t in laws] == [1, 1, 0]
    terms = [law.factors[0] for law in laws[:2]]
    shape = sp.cancel(terms[0][1] / terms[0][1].subs({x: 0, y: 0}))
    profiles = [sp.cancel(a * b / shape) for a, b in terms]
    assert all(
        sp.cancel(l.density - p * shape.xreplace({x: u, y: v})) == 0 for l, p in zip(laws, profiles)
    )
    split = [frozen.split_input(i, p) for i, p in enumerate(profiles)]
    gains = sp.Matrix([k for k, _ in split])
    residuals = [r for _, r in split]
    residual_grams = [f.integrate(f.reflectance * r**2) for f, r in zip(old, residuals)]
    extra = sum(residual_grams)
    assert bool(extra > 0) == ripple and gains[0] != gains[1]
    drive = sp.diag(*(f.reflectance for f in old[:2])) * gains
    # Abstract the already evaluable trigonometric constants for the matrix
    # comparison, then restore their physical expressions in the published fields.
    diag, off = sp.symbols("diagonal off", real=True)
    ab = sp.Matrix([f.reflectance * frozen.gain for f in old[:2]])
    T = sp.Matrix([[diag, ab[0] * off], [ab[1] * off, diag]])
    _, base_d, base_m = frozen.amplitudes(sp.zeros(2, 1), source, T)
    _, new_d, new_m = frozen.amplitudes(drive, 0, T)
    first = (gains.T * base_m)[0]
    returns = (gains.T * new_m)[0] + extra
    observables = []
    for scale in (sp.S.One, Q(1, 2)):
        gram = fourth.integrate(scale * fourth.reflectance * shape**2)
        amp = gram * first / (1 - gram * returns)
        d = (base_d + new_d * amp).applyfunc(sp.cancel)
        moments = (base_m + new_m * amp).applyfunc(sp.cancel)
        c = source + old[2].reflectance * frozen.gain * frozen.total * sum(moments)
        # Fresh full system for four simultaneous moments, with no old response.
        rc = old[2].reflectance * frozen.gain * frozen.total
        mat = (sp.eye(2)).row_join(-(T * ab)).row_join(-(T * drive))
        mat = mat.col_join(
            sp.Matrix([[-rc, -rc, 1, 0], [-gram * gains[0], -gram * gains[1], 0, 1]])
        )
        if ripple:
            # In a fresh reference, keep each new transverse moment explicitly.
            mat = mat.row_join(sp.Matrix([[0, 0], [0, 0], [0, 0], [-gram, -gram]]))
            mat = mat.col_join(
                sp.Matrix(
                    [[0, 0, 0, -residual_grams[0], 1, 0], [0, 0, 0, -residual_grams[1], 0, 1]]
                )
            )
        lhs = sp.Matrix([*moments, c, amp] + ([g * amp for g in residual_grams] if ripple else []))
        supply = sp.zeros(len(lhs), 1)
        supply[2] = source
        assert (mat * lhs - supply).applyfunc(sp.cancel) == sp.zeros(len(lhs), 1)
        matrix, rhs = mat.to_DM().unify(supply.to_DM())
        nums, den = matrix.solve_den(rhs)
        reference = nums.to_Matrix() / matrix.domain.to_sympy(den)
        assert (lhs - reference).applyfunc(sp.cancel) == sp.zeros(len(lhs), 1)
        assert (d - ab * c - drive * amp).applyfunc(sp.cancel) == sp.zeros(2, 1)
        substitutions = {diag: frozen.optical_mass[0, 0], off: frozen.optical_mass[0, 1] / ab[0]}
        old_fields = frozen.recover(d.xreplace(substitutions), moments.xreplace(substitutions))
        old_fields = tuple(
            old_fields[i] + old[i].reflectance * residuals[i] * amp.xreplace(substitutions)
            for i in range(2)
        ) + (old_fields[2],)
        incident = sp.cancel((gains.T * moments)[0] + extra * amp).xreplace(substitutions)
        fourth_field = scale * fourth.reflectance * shape * incident
        # Use the same fourth-face expression on a screen patch wholly outside C.
        eye = Camera((Q(7, 5), Q(19, 16), Q(1, 2)), axes[0], (0, -1, 0))
        win = ((0, Q(1, 20)), (0, Q(1, 8)))
        projected = project_rectangle(
            fourth.geometry, fourth_field, eye, win, [f.geometry for f in old]
        )
        fixture = tuple(f.subs({x: Q(9, 8), y: Q(9, 8)}).evalf(12) for f in old_fields)
        observables.append(projected.integral)
        print(
            "transverse return",
            extra,
            "extra lobe gains",
            tuple(gains),
            "gain scale",
            scale,
            "old fields",
            fixture,
            "new-face clipped integral",
            projected.integral.evalf(16),
            flush=True,
        )
    return counts, observables


if __name__ == "__main__":
    check()
    _, base = check(matched_control=True)
    _, modulated = check(ripple=True)
    # Positive extra return increases the fourth-face field at each gain.
    print("change in both clip integrals", [sp.N(b - a, 14) for a, b in zip(base, modulated)])
