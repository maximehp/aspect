"""Analytic frequency coefficients for the paper cavity. No spatial transform samples.

All series amplitudes use the paper centre as origin. A period is a research
parameter whose extra light is bounded separately. Run from the repository root.
"""

import json
import math
import runpy
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import gammaln, jv, k1, spherical_jn

mom = runpy.run_path(Path(__file__).with_name("check-cavity-moments.py"))
cavity = mom["cavity"]
face = mom["face"]


def transfer(s):
    m = np.ones_like(s)
    np.multiply(s, k1(s, where=s > 0, out=np.zeros_like(s)), out=m, where=s > 0)
    return m


def frequencies(periods, orders):
    return [2 * np.pi * np.arange(-n, n + 1) / p for p, n in zip(periods, orders)]


def multiplier(k, h):
    return transfer(h * np.hypot(k[0][:, None], k[1]))


def sinc(x):
    return np.sinc(x / np.pi)


def aperture_projection(k_out, k_in, half, periods, coeff):
    x, y = [
        sinc((ko[:, None] - ki) * a) * (2 * a / p)
        for ko, ki, a, p in zip(k_out, k_in, half, periods)
    ]
    return (x @ coeff) @ y.T


def observe(k, coeff, offset):
    x, y = [np.exp(1j * d * freq) for d, freq in zip(offset, k)]
    return float((x @ coeff @ y).real)


def lamp_polynomial(rect, lamp, threshold):
    # Expand only the smooth authored point-source law on a physical lit aperture.
    center, half = face(rect)
    shift = center - lamp[:2]
    low = lamp[2] ** 2 + np.sum(np.maximum(abs(shift) - half, 0) ** 2)
    high = lamp[2] ** 2 + np.sum((abs(shift) + half) ** 2)
    mid = (low + high) / 2
    radius = (high - low) / (high + low)
    norm = lamp[2] / mid**1.5
    n, next_coeff = 0, 1.5
    # Successive coefficient ratios decrease to one.
    while True:
        ratio = radius * (1 + 0.5 / (n + 2))
        remainder = (
            norm * next_coeff * radius ** (n + 1) / (1 - ratio) if ratio < 1 else np.inf
        )
        if remainder <= threshold:
            break
        n += 1
        next_coeff *= 1 + 0.5 / (n + 1)
    size = 2 * n + 1
    term = np.zeros((size, size))
    term[0, 0] = 1
    coeff = norm * term
    for j in range(1, n + 1):

        def displacement(c, axis):
            return shift[axis] * c + half[axis] * mom["legendre_coordinate"](c, axis)

        D = lamp[2] ** 2 * term
        for axis in (0, 1):
            D += displacement(displacement(term, axis), axis)
        term = (1 + 0.5 / j) * (term - D / mid)
        coeff += norm * term
    return coeff, remainder


def transformed_lamp(paper, wall, h, lamp, periods, k):
    pc, _ = face(paper)
    shadow = mom["aperture"](paper, wall, h, lamp)
    out = np.zeros(tuple(map(len, k)), dtype=complex)
    rest = 0.0
    sizes = []
    for rect in mom["lit_parts"](wall, shadow):
        c, a = face(rect)
        poly, tail = lamp_polynomial(rect, lamp, 1e-12)
        sizes.append(len(poly) - 1)
        degree = np.arange(len(poly))
        factors = []
        for axis, freq in enumerate(k):
            argument = freq[:, None] * a[axis]
            # Explicit parity also handles older SciPy versions on negative arguments.
            b = spherical_jn(degree, abs(argument))
            b = np.where(argument < 0, b * (-1.0) ** degree, b)
            phase = np.exp(-1j * freq * (c[axis] - pc[axis]))
            factors.append(
                (2 * a[axis] / periods[axis])
                * phase[:, None]
                * b
                * ((-1j) ** degree * np.sqrt(2 * degree + 1))
            )
        out += (factors[0] @ poly) @ factors[1].T
        rest = max(rest, tail)
    return out, rest, sizes


def tail_l2(h, periods, orders, power):
    """Upper bound for sqrt(sum of m(s)^(2*power) outside a frequency box)."""
    step = 2 * np.pi * h / np.asarray(periods)
    limits = (np.asarray(orders) + 1) * step
    r = float(min(limits))
    if r < 2:
        raise ValueError("tail estimate needs guard radius >= 2")
    # m(s) <= (1+sqrt(pi*s/2))*exp(-s) <= C(r)*exp(-3*s/4).
    C = (1 + np.sqrt(np.pi * r / 2)) * np.exp(-r / 4)
    total = 0.0
    for i in (0, 1):
        a = 1.5 * power * step[i] * 0.96
        b = 1.5 * power * step[1 - i] * 0.28  # 0.96^2+0.28^2=1
        total += (
            2
            * np.exp(-a * (orders[i] + 1))
            / (-np.expm1(-a))
            * (1 + np.exp(-b))
            / (-np.expm1(-b))
        )
    return C**power * np.sqrt(total)


def image_density(paper, other, periods, h, legs):
    """Uniform density bound for unwanted translates, to multiply by true source mass."""
    pc, ph = face(paper)
    wc, wh = face(other)
    span = abs(pc - wc) + ph + wh
    J = 36
    n = np.arange(-J, J + 1)
    dist = [
        np.maximum(abs(pc[i] - wc[i] - n * periods[i]) - ph[i] - wh[i], 0)
        for i in (0, 1)
    ]
    r = np.hypot(dist[0][:, None], dist[1]).ravel()
    r = np.delete(r, len(r) // 2)
    if legs == 1:
        densities = h * h / (np.pi * (h * h + r * r) ** 2)
    else:
        densities = cavity["bulk_values"](r, h)
    effective = min(periods) - max(span) / (J + 1)
    assert effective > 0
    # For two legs at least one displacement is >= r/2. Its density is <= K(r/2).
    factor = 1 if legs == 1 else 32
    tail = 4 * factor * h * h / (np.pi * effective**4 * J**2)
    return float(sum(densities) + tail)


def parity_axes(k, odd):
    n = len(k) // 2
    idx = np.arange(1 if odd else 0, n + 1)
    weights = np.where(idx, np.sqrt(2.0), 1.0)
    return idx, k[n + idx], weights


def parity_projection(data, idx, odd, axis):
    data = np.moveaxis(data, axis, 0)
    n = len(data) // 2
    scale = np.where(idx, 1 / np.sqrt(2.0), 0.5)[:, None]
    out = (
        1j * (data[n + idx] - data[n - idx]) if odd else data[n + idx] + data[n - idx]
    ) * scale
    return np.moveaxis(out, 0, axis)


def expand_parity(data, idx, odd, axis, n):
    data = np.moveaxis(data, axis, 0)
    result = np.zeros((2 * n + 1, data.shape[1]), complex)
    scale = np.where(idx, 1 / np.sqrt(2.0), 0.5)[:, None]
    result[n + idx] += (-1j if odd else 1) * scale * data
    result[n - idx] += (1j if odd else 1) * scale * data
    return np.moveaxis(result, 0, axis)


def axis_family(k, odd, boundary):
    idx, freq, norm = parity_axes(k, odd)
    if boundary == "dirichlet":
        take = idx % 2 == (0 if odd else 1)
        return idx[take], freq[take], norm[take]
    return idx, freq, norm


def parity_solve(i, j, s, grams, rhs, gain, core):
    m = transfer(s[i, j])
    low = np.flatnonzero(s[i, j] <= core)
    high = np.flatnonzero(s[i, j] > core)

    def block(l, r):
        return (
            gain
            * m[l, None]
            * m[r]
            * grams[0][np.ix_(i[l], i[r])]
            * grams[1][np.ix_(j[l], j[r])]
        )

    M = -block(low, low)
    M.flat[:: len(M) + 1] += 1
    inputs = m * rhs[i, j]
    a = inputs[low].copy()
    if len(high):
        # On the high subspace the aperture compression has spectrum in [0,1].
        # Replace just that block by I/2, retaining the two cross blocks.
        C = block(low, high)
        diag = 1 - gain * m[high] ** 2 / 2
        weighted = C / diag
        M -= weighted @ C.T
        a += weighted @ inputs[high]
    factor = cho_factor(M, overwrite_a=True, check_finite=False)
    v = np.empty_like(m)
    v[low] = cho_solve(factor, a, check_finite=False)
    if len(high):
        v[high] = (inputs[high] + C.T @ v[low]) / diag
    return gain * m * v, len(low)


def reflected_series(
    k, h, half, periods, gain, forcing_moments, cutoff, core, boundary
):
    orders = [len(v) // 2 for v in k]
    total = np.zeros(tuple(map(len, k)), complex)
    blocks = []
    for ox, oy in ((False, False), (False, True), (True, False), (True, True)):
        rows = []
        grams = []
        for axis, odd in enumerate((ox, oy)):
            idx, freq, norm = axis_family(k[axis], odd, boundary)
            a, p = half[axis], periods[axis]
            if not np.array_equal(periods,2*half):
                minus = sinc(a * (freq[:, None] - freq))
                plus = sinc(a * (freq[:, None] + freq))
                grams.append(
                    (a / p) * norm[:, None] * norm * (minus - plus if odd else minus + plus)
                )
            rows.append((idx, freq))
        (ix, x), (iy, y) = rows
        rhs = parity_projection(
            parity_projection(forcing_moments, ix, ox, 0), iy, oy, 1
        )
        assert np.max(abs(rhs.imag)) < 1e-12
        s = h * np.hypot(x[:, None], y)
        i, j = np.where(s <= cutoff)
        co = np.zeros_like(rhs.real)
        if grams:
            co[i, j], nlow = parity_solve(i, j, s, grams, rhs.real, gain, core)
        else:
            weight = gain * transfer(s[i,j])**2
            co[i,j] = weight/(1-weight)*rhs.real[i,j]
            nlow = 0
        total += expand_parity(
            expand_parity(co, ix, ox, 0, orders[0]), iy, oy, 1, orders[1]
        )
        blocks.append([len(i), nlow])
    return total, blocks


def residual_on_guard(k, h, moments, returned, boundary, gain):
    total = 0.0
    for ox, oy in ((False, False), (False, True), (True, False), (True, True)):
        ix, x, wx = axis_family(k[0], ox, boundary)
        iy, y, wy = axis_family(k[1], oy, boundary)

        def project(data, ix=ix, ox=ox, iy=iy, oy=oy):
            return parity_projection(parity_projection(data, ix, ox, 0), iy, oy, 1)

        error = gain * transfer(h * np.hypot(x[:, None], y)) ** 2 * project(
            moments
        ) - project(returned)
        total += np.sum(wx[:, None] * wy * abs(error))
    return float(total)


def centre_slice(guard, orders):
    return tuple(slice(g - n, g + n + 1) for g, n in zip(guard, orders))


def plane_wave_polynomials(k, half):
    t = k[k >= 0] * half
    largest = float(t[-1])
    degree = max(1, math.ceil(largest))
    while True:
        j = degree + 1
        ratio = largest / (2 * (j + 1))
        tail = 2 * np.exp(j * np.log(largest / 2) - gammaln(j + 1)) / (1 - ratio)
        if tail < 1e-14:
            break
        degree += 1
    orders = np.arange(degree + 1)[:, None]
    b = jv(orders, t[None, :])
    negative = b[:, :0:-1] if t[0] == 0 else b[:, ::-1]
    b = np.column_stack(((-1.0) ** orders * negative, b))
    b[1:] *= 2
    return b * (1j**orders), tail


def cheb_terms(coeff, bases, tails, tolerance):
    # Jacobi-Anger converts each available plane wave by identity, before reduction.
    large = ((bases[0] @ coeff) @ bases[1].T).real
    transport_error = np.sum(abs(coeff)) * (sum(tails) + np.prod(tails))
    retain = []
    for axis in (0, 1):
        mass = np.sum(abs(large), axis=1 - axis)
        discarded = np.cumsum(mass[::-1])
        retain.append(
            len(mass) - int(np.searchsorted(discarded, tolerance / 6, side="right"))
        )
    nx, ny = np.maximum(retain, 1)
    crop = large[:nx, :ny]
    tail = np.sum(abs(large[nx:])) + np.sum(abs(large[:nx, ny:]))
    u, s, v = np.linalg.svd(crop, full_matrices=False)
    for r in range(1, len(s) + 1):
        a = np.round(u[:, :r].T * s[:r, None], 14)
        b = np.round(v[:r], 14)
        defect = np.sum(abs(crop - a.T @ b))
        if defect < tolerance / 2:
            break
    total = float(transport_error + tail + defect)
    assert total <= tolerance
    return {"x": a.tolist(), "y": b.tolist(), "uniform_compression_allowance": total}


def polynomial_at(field, point):
    x, y = [
        np.polynomial.chebyshev.chebval(t, np.asarray(field[axis]).T)
        for t, axis in zip(point, ("x", "y"))
    ]
    return float(x @ y)


def prepare_lamp(paper, wall, h, lamp, large, boundary, source_transform=None):
    orders = np.ceil(21 * large / (2 * np.pi * h)).astype(int)
    wide = frequencies(large, orders)
    if boundary == "dirichlet":
        # Alternating heat images on each axis equal absorption at +/-period/2
        # in displacement coordinates, with the source at zero.
        assert np.all(mom["max_displacements"](paper, wall) <= large / 2)
        wide = [f[:-1] + np.pi / p for f, p in zip(wide, large)]
    start = perf_counter()
    if source_transform is None:
        lamp_hat, law_error, degrees = transformed_lamp(
            paper, wall, h, lamp, large, wide
        )
        source_max = 1 / lamp[2] ** 2
        description = {"polynomial_degrees": degrees}
    else:
        lamp_hat, source_max, law_error, description = source_transform(boundary, large, wide)
    lamp_hat *= multiplier(wide, h)
    wall_area = 4 * face(wall)[1].prod()
    source_l2 = np.sqrt(wall_area / large.prod()) * (source_max + law_error)
    error = law_error + source_l2 * tail_l2(
        h, large, orders - (boundary == "dirichlet"), 1
    )
    _, half = face(paper)
    bases, tails = zip(*(plane_wave_polynomials(f, a) for f, a in zip(wide, half)))
    field = cheb_terms(lamp_hat, bases, tails, 5e-10)
    return (
        wide,
        lamp_hat,
        field,
        dict(
            periods=large.tolist(),
            orders=orders.tolist(),
            source_max=source_max,
            **description,
            uniform_law_error=law_error,
            uniform_series_error=error,
            build_seconds=perf_counter() - start,
        ),
    )


def physical_check(
    paper, wall, h, lamp, rp, rw, power, probes, settings, source_transform=None, box_scale=1.72, boundaries=("periodic","dirichlet")
):
    pc, half = face(paper)
    periods = 2 * half * box_scale
    # The killed heat kernel remains below the two-leg finite-wall kernel only if
    # the containing box fits inside the wall where the intermediate leg lands.
    assert np.all(pc - periods / 2 >= wall[::2]) and np.all(
        pc + periods / 2 <= wall[1::2]
    )
    normalized = (np.asarray(probes) - pc) / half
    field = {
        "paper": list(paper),
        "wall": list(wall),
        "gap": h,
        "lamp": lamp,
        "paper_reflectance": rp,
        "wall_reflectance": rw,
        "intensity": power,
        "sources": {},
        "sides": {},
    }
    runs = []
    for boundary in boundaries:
        wide, lamp_hat, source, lamp_info = prepare_lamp(
            paper, wall, h, lamp, np.array([12.0, 8.5]), boundary, source_transform
        )
        raw_lamp = np.array([observe(wide, lamp_hat, np.array(p) - pc) for p in probes])
        lamp_values = np.array([polynomial_at(source, z) for z in normalized])
        assert (
            max(abs(lamp_values - raw_lamp))
            <= source["uniform_compression_allowance"] + 1e-14
        )
        field["sources"][boundary] = source
        lattice = periods * (2 if boundary == "dirichlet" else 1)
        guard = np.ceil(13 * lattice / (2 * np.pi * h)).astype(int)
        guard_k = frequencies(lattice, guard)
        lamp_moments = aperture_projection(guard_k, wide, half, periods, lamp_hat)
        cases = []
        for cutoff, core in settings:
            start = perf_counter()
            orders = np.floor(cutoff * lattice / (2 * np.pi * h)).astype(int)
            k = frequencies(lattice, orders)
            keep = centre_slice(guard, orders)
            bases, tails = zip(*(plane_wave_polynomials(f, a) for f, a in zip(k, half)))
            channels, stored = [], []
            for p, w, intensity in zip(rp, rw, power):
                gain = p * w
                scale = gain * intensity
                tick = perf_counter()
                co, blocks = reflected_series(
                    k,
                    h,
                    half,
                    periods,
                    gain,
                    scale * lamp_moments[keep],
                    cutoff,
                    core,
                    boundary,
                )
                build = perf_counter() - tick
                moments = (
                    aperture_projection(guard_k, k, half, periods, co)
                    + scale * lamp_moments
                )
                returned = np.zeros_like(moments)
                returned[keep] = co
                residual = residual_on_guard(
                    guard_k, h, moments, returned, boundary, gain
                )
                source_error = lamp_info["uniform_series_error"]
                # The orthonormal standing waves on the box also have unit RMS
                # on their doubled period, so Parseval applies to the stored co.
                v_l2 = np.sqrt(4 * half.prod() / periods.prod()) * scale * (
                    lamp_info["source_max"] + source_error
                ) + np.linalg.norm(co)
                beyond = 2 * gain * v_l2 * tail_l2(h, lattice, guard, 2)
                compact = cheb_terms(co, bases, tails, 2e-7)
                value = (
                    np.array([polynomial_at(compact, z) for z in normalized])
                    + scale * lamp_values
                )
                uncompressed = (
                    np.array([observe(k, co, np.asarray(z) - pc) for z in probes])
                    + scale * raw_lamp
                )
                compression = (
                    scale * source["uniform_compression_allowance"]
                    + compact["uniform_compression_allowance"]
                )
                assert max(abs(value - uncompressed)) <= compression + 1e-12
                allowance = (scale * source_error + residual + beyond) / (
                    1 - gain
                ) + compression
                stored.append({"returned": compact, "allowance": float(allowance)})
                channels.append(
                    {
                        "gain": float(gain),
                        "values": value.tolist(),
                        "allowance": float(allowance),
                        "guard_residual": residual,
                        "unbounded_tail": beyond,
                        "compression_allowance": compression,
                        "rank": len(compact["x"]),
                        "degrees": [len(compact[c][0]) - 1 for c in ("x", "y")],
                        "total_and_factored_modes_per_parity": blocks,
                        "measured_material_solve_seconds": build,
                    }
                )
            cases.append(
                {
                    "cutoff": cutoff,
                    "core": core,
                    "channels": channels,
                    "seconds": perf_counter() - start,
                }
            )
        field["sides"][boundary] = stored
        runs.append(
            {
                "boundary": boundary,
                "guard_orders": guard.tolist(),
                "cases": cases,
                "lamp_transform": lamp_info,
                "first_effective_red": (
                    rp[0] * rw[0] * power[0] * lamp_values
                ).tolist(),
            }
        )
    return field, {
        "paper": paper,
        "wall": wall,
        "gap": h,
        "lamp": lamp,
        "probes": probes,
        "box_widths": periods.tolist(),
        "solves": runs,
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--field",
        type=Path,
        help="write the two continuous bounds for subsequent queries",
    )
    args = parser.parse_args()
    p, w, h, rp, rw, lamp, power = cavity["room"]()
    paper, wall = map(cavity["bbox"], (p, w))
    path = (
        Path(__file__).resolve().parents[1]
        / "benchmarks"
        / "finite-cavity-equilibrium.json"
    )
    baseline = json.loads(path.read_text())
    probes = baseline["reference_points"]
    field, result = physical_check(
        paper, wall, h, lamp, rp, rw, power, probes, [(3.8, 3.8), (7.2, 3.6)]
    )
    if args.field:
        import gzip

        data = (
            json.dumps(field, separators=(",", ":"), allow_nan=False) + "\n"
        ).encode()
        args.field.write_bytes(
            gzip.compress(data, mtime=0) if args.field.suffix == ".gz" else data
        )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
