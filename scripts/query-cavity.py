"""Read the bounded isolated-cavity expression at a physical paper or wall point.

Examples (metres, pi-scaled outgoing linear RGB):
  python scripts/query-cavity.py paper 0.25 1.94
  python scripts/query-cavity.py wall 0.25 1.94
"""

import argparse
import gzip
import json
import runpy
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.special import spherical_jn

freq = runpy.run_path(Path(__file__).with_name("check-cavity-frequencies.py"))
mom = freq["mom"]
face = mom["face"]
ROOT = Path(__file__).resolve().parents[1]
DEFAULT = ROOT / "benchmarks" / "cavity-field.json.gz"


def load(path=DEFAULT):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as source:
        data = json.load(source)
    for name, polynomial in data["sources"].items():
        for item in [polynomial, *[c["returned"] for c in data["sides"][name]]]:
            for axis in ("x", "y"):
                item[axis] = np.asarray(item[axis])
    return data


def checked_point(rect, point):
    c, h = face(rect)
    p = np.asarray(point, dtype=float)
    if (
        p.shape != (2,)
        or not np.all(np.isfinite(p))
        or np.any(p < rect[::2])
        or np.any(p > rect[1::2])
    ):
        raise ValueError("point must be on the specified finite face")
    return (p - c) / h


def paper_at(field, point):
    t = checked_point(field["paper"], point)
    terms = [
        *field["sources"].values(),
        *[r["returned"] for side in field["sides"].values() for r in side],
    ]
    axes = [
        np.cos(
            np.arange(max(v[axis].shape[1] for v in terms))
            * np.arccos(np.clip(z, -1, 1))
        )
        for axis, z in zip(("x", "y"), t)
    ]

    def evaluate(term):
        x, y = [term[a] @ T[: term[a].shape[1]] for a, T in zip(("x", "y"), axes)]
        return float(x @ y)

    bounds = {}
    for side, label, sign in (("dirichlet", "lower", -1), ("periodic", "upper", 1)):
        source = evaluate(field["sources"][side])
        result = []
        for ch, data in enumerate(field["sides"][side]):
            q = field["paper_reflectance"][ch] * field["wall_reflectance"][ch]
            val = q * field["intensity"][ch] * source + evaluate(data["returned"])
            result.append(float(max(0, val + sign * data["allowance"])))
        bounds[label] = result
    return bounds


def chebyshev_to_legendre(n):
    # Columns are coefficients of T_j in probability-normalized Legendre functions.
    table = np.eye(n, 1)
    rows = [table]
    if n > 1:
        rows.append(mom["legendre_coordinate"](rows[0], 0))
    for _ in range(2, n):
        rows.append(2 * mom["legendre_coordinate"](rows[-1], 0) - rows[-2])
    return np.column_stack(rows)


def legendre_coefficients(field):
    x, y = [np.asarray(field[axis]) for axis in ("x", "y")]
    a, b = [chebyshev_to_legendre(f.shape[1]) @ f.T for f in (x, y)]
    return a @ b.T


def outgoing_coefficients(field, side, ch, source):
    ret = legendre_coefficients(field["sides"][side][ch]["returned"])
    p, w = field["paper_reflectance"][ch], field["wall_reflectance"][ch]
    both = np.zeros(np.maximum(ret.shape, source.shape))
    both[: len(ret), : ret.shape[1]] = ret
    both[: len(source), : source.shape[1]] += p * w * field["intensity"][ch] * source
    return both


def optical_return(field, points):
    """Transport the complete polynomial field from paper to arbitrary wall points."""
    paper, wall, h = field["paper"], field["wall"], field["gap"]
    pc, half = face(paper)
    wc, wh = face(wall)
    period = np.array([12.0, 8.5])
    orders = np.ceil(20 * period / (2 * np.pi * h)).astype(int)
    k = freq["frequencies"](period, orders)
    wave = freq["multiplier"](k, h)
    area, wall_area = 4 * half.prod(), 4 * wh.prod()
    norm = freq["tail_l2"](h, period, orders, 1)
    density = freq["image_density"](wall, paper, period, h, 1)
    corners = [complex(paper[i], paper[j]) for i, j in [(0, 2), (1, 2), (1, 3), (0, 3)]]
    pview = np.array(
        [
            freq["cavity"]["rectangle_gain"](
                corners, np.array([x]), np.array([y]), h
            ).item()
            for x, y in points
        ]
    )
    wall_test = [
        np.exp(1j * f * (c - p)) * freq["sinc"](f * w)
        for c, w, p, f in zip(wc, wh, pc, k)
    ]
    results = {}
    for side, label, sign in (("dirichlet", "lower", -1), ("periodic", "upper", 1)):
        source = legendre_coefficients(field["sources"][side])
        observed, mean, paper_power = [], [], []
        for ch, data in enumerate(field["sides"][side]):
            U = outgoing_coefficients(field, side, ch, source)
            factors = []
            for i, (axis, f) in enumerate(zip(half, k)):
                degree = np.arange(U.shape[i])
                t = axis * f[:, None]
                b = spherical_jn(degree, abs(t))
                b = np.where(t < 0, b * (-1.0) ** degree, b)
                factors.append(b * ((-1j) ** degree * np.sqrt(2 * degree + 1)))
            hat = (area / period.prod()) * ((factors[0] @ U) @ factors[1].T) * wave
            v = np.array([freq["observe"](k, hat, np.array(z) - pc) for z in points])
            # The first Legendre coefficient is the aperture mean. Its advance to
            # the wall retains all paper modes, including the two-axis correlations.
            l2 = np.linalg.norm(U)
            optical_error = l2 * (np.sqrt(area / period.prod()) * norm + area * density)
            rho = field["wall_reflectance"][ch]
            observed.append(
                np.maximum(
                    0, rho * (v + sign * (optical_error + data["allowance"] * pview))
                )
            )
            avg = float((wall_test[0] @ hat @ wall_test[1]).real)
            # Integral of the paper view factor over the wall is at most paper area.
            mean.append(
                float(
                    max(
                        0,
                        rho
                        * (
                            avg
                            + sign
                            * (optical_error + data["allowance"] * area / wall_area)
                        ),
                    )
                )
            )
            paper_power.append(
                float(max(0, area * (U[0, 0] + sign * data["allowance"])))
            )
        results[label] = {
            "returned": np.array(observed).T,
            "wall_mean_returned": mean,
            "integrated_paper": paper_power,
        }
    return results


def wall_at(field, points):
    for z in points:
        checked_point(field["wall"], z)
    lamp = field["lamp"]
    shadow = mom["aperture"](field["paper"], field["wall"], field["gap"], lamp)
    pts = np.asarray(points)
    lit = (
        np.ones(len(pts), dtype=bool)
        if shadow is None
        else (
            (pts[:, 0] < shadow[0])
            | (pts[:, 0] > shadow[1])
            | (pts[:, 1] < shadow[2])
            | (pts[:, 1] > shadow[3])
        )
    )
    radiance = lit * mom["lamp_density"](lamp, pts)
    direct = (
        radiance[:, None] * np.array(field["wall_reflectance"]) * field["intensity"]
    )
    waves = optical_return(field, pts)
    result = []
    for i, p in enumerate(pts):
        z = {"point": p.tolist(), "direct": direct[i].tolist()}
        for label, bound in waves.items():
            z[label] = (direct[i] + bound["returned"][i]).tolist()
            z[label + "_returned"] = bound["returned"][i].tolist()
        result.append(z)
    flux = {
        k: {j: v for j, v in value.items() if j != "returned"}
        for k, value in waves.items()
    }
    return result, flux


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("surface", choices=["paper", "wall"])
    parser.add_argument("x", type=float)
    parser.add_argument("y", type=float)
    parser.add_argument("--field", type=Path, default=DEFAULT)
    args = parser.parse_args()
    field = load(args.field)
    point = [args.x, args.y]
    start = perf_counter()
    result = (
        paper_at(field, point)
        if args.surface == "paper"
        else wall_at(field, [point])[0][0]
    )
    print(
        json.dumps(
            dict(
                surface=args.surface,
                point=point,
                **{k: v for k, v in result.items() if k != "point"},
                evaluation_seconds=perf_counter() - start,
            ),
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
