"""Source-specific finite-paper and wall response to a known and an unknown input.

Both use the established finite-cavity elimination. The unknown input is solved
together with all other room coefficients when loading this research instrument.
"""

import argparse
import gzip
import json
import runpy
import subprocess
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[1]
study = runpy.run_path(root / "scripts/check-room-cavity-source.py")
freq = study["freq"]
query = runpy.run_path(root / "scripts/query-cavity.py")


def compile_wall(records, drives, paper, wall, h, rho):
    # The complete resolved paper polynomial is the input of the physical
    # single-leg transfer. Convert that result to a wall expression at compile
    # time, including the finite cutoff, period images and compression error.
    from scipy.special import spherical_jn

    pc, half = freq["face"](paper)
    wc, wh = freq["face"](wall)
    period = np.array([12.0, 8.5])
    orders = np.ceil(12 * period / (2 * np.pi * h)).astype(int)
    k = freq["frequencies"](period, orders)
    area = 4 * half.prod()
    tail = np.sqrt(area / period.prod()) * freq["tail_l2"](
        h, period, orders, 1
    ) + area * freq["image_density"](wall, paper, period, h, 1)
    multiplier = (
        freq["multiplier"](k, h)
        * np.exp(1j * k[0] * (wc[0] - pc[0]))[:, None]
        * np.exp(1j * k[1] * (wc[1] - pc[1]))
    )
    bases, tails = zip(*(freq["plane_wave_polynomials"](f, a) for f, a in zip(k, wh)))
    result = []
    for ch in range(3):
        amplitudes = [1.0, *drives[ch]]
        terms = [
            (scale, query["legendre_coefficients"](term))
            for rec, alpha in zip(records, amplitudes)
            for scale, term in [
                (alpha * rec["scale"][ch], rec["source"][ch]),
                (alpha, rec["returned"][ch]),
            ]
        ]
        size = np.maximum.reduce([U.shape for _, U in terms])
        U = np.zeros(size)
        for scale, t in terms:
            U[: len(t), : t.shape[1]] += scale * t
        factors = []
        for i, (a, f) in enumerate(zip(half, k)):
            deg = np.arange(U.shape[i])
            s = a * f[:, None]
            J = spherical_jn(deg, abs(s)) * np.where(s < 0, (-1.0) ** deg, 1.0)
            factors.append(J * ((-1j) ** deg * np.sqrt(2 * deg + 1)))
        hat = (
            rho[ch]
            * area
            / period.prod()
            * ((factors[0] @ U) @ factors[1].T)
            * multiplier
        )
        compact = freq["cheb_terms"](hat, bases, tails, 2e-7)
        error = (
            rho[ch]
            * (
                np.linalg.norm(U) * tail
                + sum(a * r["allowance"][ch] for a, r in zip(amplitudes, records))
            )
            + compact["uniform_compression_allowance"]
        )
        result.append(
            {
                "polynomial": compact,
                "allowance": float(error),
                "orders": orders.tolist(),
            }
        )
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--edits", default='{"slats":1}')
    args = cli.parse_args()
    descriptor = json.loads(
        subprocess.check_output(
            ["node", "scripts/studio-cavity-interface.mjs", args.edits],
            text=True,
            cwd=root,
        )
    )
    g = descriptor["geometry"]

    def bbox(s):
        x, y, _ = s["center"]
        u = s["axisU"]
        v = s["axisV"]
        if any([u[1], u[2], v[0], v[2]]) or min(u[0], v[1]) <= 0:
            raise ValueError(
                "The existing frequency elimination requires axis-aligned parallel charts."
            )
        return (x - u[0], x + u[0], y - v[1], y + v[1])

    paper, wall = map(bbox, [g["paper"], g["wall"]])
    h = g["paper"]["center"][2] - g["wall"]["center"][2]
    lamp = [*g["lamp"][:2], g["lamp"][2] - g["wall"]["center"][2]]
    rp, rw, power = g["paper"]["color"], g["wall"]["color"], g["intensity"]
    pc, half = freq["face"](paper)
    wall_terms = descriptor["inputs"]

    # Exact Fourier transform of the physical lower forcing on each support.
    # All terms are contracted together before the cavity is eliminated.
    def rectangle_transform(k, periods, weights):
        c = np.array([t["center"] for t in wall_terms])
        a = np.array([t["half"] for t in wall_terms])
        affine = np.array([t["affine"] for t in wall_terms])
        axes = []
        for i, axis in enumerate(k):
            z = axis[:, None] * a[:, i]
            sinc = np.sinc(z / np.pi)
            derivative = np.divide(
                np.cos(z) - sinc, z, out=np.zeros_like(z), where=abs(z) >= 1e-4
            )
            small = abs(z) < 1e-4
            derivative[small] = z[small] * (-1 / 3 + z[small] ** 2 / 30)
            phase = (2 * a[:, i] / periods[i]) * np.exp(
                -1j * axis[:, None] * (c[:, i] - pc[i])
            )
            axes.append((phase * sinc, 1j * phase * derivative))
        (X, dx), (Y, dy) = axes
        return (X * (weights * affine[:, 0]) + dx * (weights * affine[:, 1])) @ Y.T + (
            X * (weights * affine[:, 2])
        ) @ dy.T

    lamp_transform = (
        study["source_at_pose"](paper, lamp, descriptor["edits"])
        if any(power)
        else None
    )
    # All three channels share the fixed-lamp transform on this frequency box.
    lamp_cache = {}
    records = []
    for col in range(-1, len(descriptor["interface"]["vertices"])):
        record = {
            key: []
            for key in (
                "source",
                "scale",
                "returned",
                "allowance",
                "massLow",
                "massHigh",
                "momentLow",
            )
        }
        for ch in range(3):
            weights = np.array(
                [
                    t["base"][ch] if col < 0 else t["returned"][col][ch]
                    for t in wall_terms
                ]
            )
            bound = sum(
                weights[j]
                * (v["affine"][0] + abs(v["affine"][1]) + abs(v["affine"][2]))
                for j, v in enumerate(wall_terms)
            )
            lamp_power = power[ch] if col < 0 else 0.0
            normalization = bound + lamp_power / lamp[2] ** 2
            if not normalization:
                zero = {"x": [[0.0]], "y": [[1.0]]}
                for key, v in zip(record, (zero, 0.0, zero, 0.0, 0.0, 0.0, [0.0] * 4)):
                    record[key].append(v)
                continue

            def transform(boundary, periods, k):
                result = rectangle_transform(k, periods, weights)
                source_max = bound
                law_error = 0.0
                if lamp_power:
                    key = (boundary, tuple(periods), tuple(len(a) for a in k))
                    if key not in lamp_cache:
                        lamp_cache[key] = lamp_transform(boundary, periods, k)
                    raw, maximum, error, _ = lamp_cache[key]
                    result += lamp_power * raw
                    source_max += lamp_power * maximum
                    law_error += lamp_power * error
                return (
                    result / normalization,
                    source_max / normalization,
                    law_error / normalization,
                    {"wall_terms": len(weights)},
                )

            field, _ = freq["physical_check"](
                paper,
                wall,
                h,
                lamp,
                [rp[ch]],
                [rw[ch]],
                [1.0],
                [pc],
                [(6.5, 3.4)],
                transform,
                boundaries=("dirichlet",),
            )
            side = "dirichlet"
            source = field["sources"][side]
            out = field["sides"][side][0]
            coeff = query["legendre_coefficients"](source)
            U = query["outgoing_coefficients"](field, side, 0, coeff)
            mean = float(U[0, 0])
            low = np.zeros((2, 2))
            low[: min(2, U.shape[0]), : min(2, U.shape[1])] = U[:2, :2]
            # Integrals of the physical tensor corner weights in the normalized
            # Legendre measure. The area of each weight is one quarter of P.
            weighted = [
                mean
                + u * low[1, 0] / np.sqrt(3)
                + v * low[0, 1] / np.sqrt(3)
                + u * v * low[1, 1] / 3
                for u, v in descriptor["interface"]["chartCorners"]
            ]
            allowance = float(out["allowance"])
            returned = out["returned"]
            returned["x"] = (np.array(returned["x"]) * normalization).tolist()
            for key, v in zip(
                record,
                (
                    source,
                    normalization * rp[ch] * rw[ch],
                    returned,
                    allowance * normalization,
                    max(0.0, (mean - allowance) * 4 * half.prod() * normalization),
                    max(0.0, (mean + allowance) * 4 * half.prod() * normalization),
                    [
                        max(0.0, (value - allowance) * half.prod() * normalization)
                        for value in weighted
                    ],
                ),
            ):
                record[key].append(v)
        records.append(record)
    descriptor["responses"] = records
    drives = []
    for k in range(3):
        gain = np.array([r["momentLow"][k] for r in records[1:]]).T
        if np.max(gain.sum(axis=1)) >= 1 or np.min(gain) < 0:
            raise ValueError("The exterior moment system has no verified contraction")
        drives.append(
            np.linalg.solve(np.eye(len(gain)) - gain, records[0]["momentLow"][k])
        )
    descriptor["wallReturn"] = compile_wall(records, drives, paper, wall, h, rw)
    args.output.write_bytes(
        gzip.compress(
            json.dumps(descriptor, allow_nan=False, separators=(",", ":")).encode(),
            mtime=0,
        )
    )


if __name__ == "__main__":
    main()
