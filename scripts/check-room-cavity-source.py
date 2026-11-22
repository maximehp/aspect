"""Bound the actual room lamp entering the finite paper-wall cavity, at fresh poses."""

import json
import runpy
import subprocess
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec

freq = runpy.run_path(Path(__file__).with_name("check-cavity-frequencies.py"))
mom = freq["mom"]


def log_extrema(poly, lamp, tilt, origin):
    candidates = list(poly)
    light = np.array(lamp[:2])
    for p, q in zip(poly, np.roll(poly, -1, axis=0)):
        delta, offset = q - p, p - light
        slope = tilt @ delta
        roots = np.roots(
            [
                slope * (delta @ delta),
                2 * slope * (delta @ offset) + 3 * (delta @ delta),
                slope * (lamp[2] ** 2 + offset @ offset) + 3 * (delta @ offset),
            ]
        )
        candidates.extend(
            p + t.real * delta for t in roots if abs(t.imag) < 1e-12 and 0 < t.real < 1
        )
    for t in np.roots([tilt @ tilt, 3, lamp[2] ** 2]):
        if abs(t.imag) < 1e-12:
            p = light + t.real * tilt
            sides = np.roll(poly, -1, axis=0) - poly
            d = p - poly
            if min(sides[:, 0] * d[:, 1] - sides[:, 1] * d[:, 0]) >= -1e-12:
                candidates.append(p)
    z = np.asarray(candidates)
    logs = np.log(mom["lamp_density"](lamp, z)) - (z - origin) @ tilt
    return float(np.exp(min(logs))), float(np.exp(max(logs)))


def polygon_transform(poly, tilt, origin, center, k):
    # Green's formula for exp(b.x-i k.x), using the better-conditioned component.
    bx, by = tilt[0] - 1j * k[0][:, None], tilt[1] - 1j * k[1]
    use_x = abs(bx) >= abs(by)
    den = np.where(use_x, bx, by)
    result = np.zeros((len(k[0]), len(k[1])), complex)

    def phase(p):
        return (
            np.exp((p - origin) @ tilt)
            * np.exp(-1j * k[0] * (p[0] - center[0]))[:, None]
            * np.exp(-1j * k[1] * (p[1] - center[1]))
        )

    first = phase(poly[0])
    a = first
    for i, p in enumerate(poly):
        q = poly[(i + 1) % len(poly)]
        b = first if i + 1 == len(poly) else phase(q)
        dx, dy = q - p
        delta = bx * dx + by * dy
        small = abs(delta) < 1e-4
        integral = np.divide(b - a, delta, out=np.zeros_like(result), where=~small)
        t = delta[small]
        integral[small] = a[small] * (1 + t * (0.5 + t * (1 / 6 + t / 24)))
        result += np.where(use_x, dy, -dx) * integral
        a = b
    out=np.divide(result,den,out=np.zeros_like(result),where=den!=0)
    if np.any(den==0):
        out[den==0]=.5*(poly[:,0]@np.roll(poly[:,1],-1)-poly[:,1]@np.roll(poly[:,0],-1))
    return out


def source_at_pose(paper, lamp, edits):
    raw = json.loads(
        subprocess.check_output(
            ["node", "scripts/cavity-lamp-aperture.mjs", json.dumps(edits)], text=True
        )
    )
    pc, _ = freq["face"](paper)

    def transform(boundary, periods, k):
        lower = boundary == "dirichlet"
        polygons = [np.asarray(p) for p in raw["lower" if lower else "upper"]]
        result = np.zeros((len(k[0]), len(k[1])), complex)
        source_max = 0.0
        info = []
        for poly in polygons:
            center = poly.mean(axis=0)
            d = center - lamp[:2]
            tilt = -3 * d / (lamp[2] ** 2 + d @ d)
            lo, hi = log_extrema(poly, lamp, tilt, center)
            amplitude = lo if lower else hi
            result += (
                amplitude
                * polygon_transform(poly, tilt, center, pc, k)
                / periods.prod()
            )
            source_max = max(
                source_max, amplitude * np.exp(max((poly - center) @ tilt))
            )
            info.append({"vertices": len(poly), "minimum_to_maximum": lo / hi})
        return result, source_max, 0.0, {"exposed_polygons": info}

    return transform


def transform_check():
    poly = np.array([[-0.4, 0.12], [0.82, -0.23], [0.33, 0.78]])
    tilt = np.array([0.12, -0.21])
    origin = np.array([0.3, 0.2])
    k = [np.array([0.0, 0.75, 4.3, 25.0]), np.array([0.0, -1.2, 2.9, 21.0])]
    computed = polygon_transform(poly, tilt, origin, origin, k)
    u, v = poly[1] - poly[0], poly[2] - poly[0]
    det = abs(u[0] * v[1] - u[1] * v[0])

    def section(t):
        def point(s):
            z = poly[0] + t * u + s * v - origin
            return (
                det
                * np.exp(tilt @ z)
                * np.exp(-1j * (k[0][:, None] * z[0] + k[1] * z[1]))
            )

        return quad_vec(point, 0, 1 - t, epsabs=1e-13)[0]

    ref = quad_vec(section, 0, 1, epsabs=1e-13)[0]
    defect = float(np.max(abs(ref - computed)))
    assert defect < 1e-12
    return defect


def main():
    p, w, h, rp, rw, lamp, power = freq["cavity"]["room"]()
    paper, wall = map(freq["cavity"]["bbox"], (p, w))
    benchmark = Path(__file__).resolve().parents[1] / "benchmarks"
    previous = json.loads((benchmark / "cavity-handoff.json").read_text())
    results = []
    for item in previous["full_room_centre"]:
        edits = {"slats": item["slats"], "angle": float(np.deg2rad(item["angle"]))}
        points = [[0.25, 1.94], [-0.58, 0.99], [1.11, 1.94], [1.11, 2.92]]
        _, work = freq["physical_check"](
            paper,
            wall,
            h,
            lamp,
            rp,
            rw,
            power,
            points,
            [(6.5, 3.4)],
            source_at_pose(paper, lamp, edits),
        )
        bounds = {}
        for run in work["solves"]:
            lower = run["boundary"] == "dirichlet"
            channels = run["cases"][0]["channels"]
            bounds["lower" if lower else "upper"] = np.array(
                [
                    np.array(z["values"]) + (-1 if lower else 1) * z["allowance"]
                    for z in channels
                ]
            ).T
        sums = item["exitResponse"]["(inside)"]
        mean, se = np.array(sums["mean"]), np.array(sums["standardError"])
        assert np.all(bounds["lower"][0] <= mean + 5 * se) and np.all(
            bounds["upper"][0] >= mean - 5 * se
        )
        assert np.all(bounds["lower"] <= bounds["upper"])
        results.append(
            {
                "angle": item["angle"],
                "slats": item["slats"],
                "lower": bounds["lower"].tolist(),
                "upper": bounds["upper"].tolist(),
                "independent_centre_inside": sums,
                "details": work,
            }
        )
    print(
        json.dumps(
            {"triangle_transform_max_error": transform_check(), "poses": results},
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
