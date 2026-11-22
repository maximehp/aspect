"""Independent finite-cavity checks, full-room forcing attribution and floor inputs.

Run after check-cavity-frequencies.py --field benchmarks/cavity-field.json.gz.
The repository path tracer and numerical area integrations are verification only.
"""

import argparse
import json
import runpy
import subprocess
import tempfile
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.integrate import quad_vec

query = runpy.run_path(Path(__file__).with_name("query-cavity.py"))
mom = query["mom"]
cavity = mom["cavity"]
boundary = runpy.run_path(Path(__file__).with_name("check-composed-shadow.py"))[
    "boundary_weights"
]


def clip(poly, form):
    out = []
    for p, q in zip(poly, poly[1:] + poly[:1]):
        a, b = form(p), form(q)
        if a >= 0:
            out.append(p)
        if a * b < 0:
            out.append(p + (q - p) * a / (a - b))
    return out


def corners(rect):
    return [np.array([rect[i], rect[j]]) for i, j in [(0, 2), (1, 2), (1, 3), (0, 3)]]


def floor_input(surface, point, paper, floor, h):
    """Coefficients acting on an affine emitted floor field 1, world x, wall-relative z."""
    x, y = point
    if y <= 0:
        raise ValueError("floor contact requires a one-sided trace")
    xl, xr, near, far = floor
    a, b, c, d = paper

    def weights(poly):
        return sum(
            (
                boundary(("line", p, q), np.array([x, 0.0]), y)
                for p, q in zip(poly, poly[1:] + poly[:1])
                if np.any(q != p)
            ),
            start=np.zeros(3),
        )

    if surface == "paper":
        poly = corners((xl, xr, max(0.0, h - far), h - near)) if h > near else []
        v = weights(poly)
        return [v[0], v[1] + x * v[0], h * v[0] - v[2]]
    full = corners(floor)
    shadow = full[:]
    for test in (
        lambda p: p[1] - h,
        lambda p: h * (p[0] - x) - (a - x) * p[1],
        lambda p: (b - x) * p[1] - h * (p[0] - x),
        lambda p: (y - c) * p[1] - y * h,
        lambda p: (d - y) * p[1] + y * h,
    ):
        shadow = clip(shadow, test)
    v = weights(full) - weights(shadow)
    return [v[0], v[1] + x * v[0], v[2]]


def floor_reference(surface, point, paper, floor, h):
    x, y = point
    xl, xr, lo, hi = floor
    a, b, c, d = paper
    if surface == "paper":
        hi = min(hi, h)

    def section(z):
        axial = h - z if surface == "paper" else z
        intervals = [(xl, xr)]
        if surface == "wall" and z > h and c <= y * (1 - h / z) <= d:
            left, right = x + (a - x) * z / h, x + (b - x) * z / h
            intervals = [(xl, min(xr, left)), (max(xl, right), xr)]

        def integrand(t):
            den = y * y + axial**2 + (t - x) ** 2
            return np.array([1, t, z]) * axial * y / (np.pi * den**2)

        return sum(
            (quad_vec(integrand, l, r, epsabs=2e-13)[0] for l, r in intervals if l < r),
            start=np.zeros(3),
        )

    events = [
        h,
        *[h * y / (y - v) for v in (c, d) if y != v],
        *[h * (l - x) / (v - x) for l in (xl, xr) for v in (a, b) if v != x],
    ]
    return quad_vec(
        section, lo, hi, epsabs=2e-13, points=[v for v in events if lo < v < hi]
    )[0]


def path_probe(
    scene,
    surface,
    rect,
    point,
    count,
    angle=24,
    edits=None,
    exit_from=None,
    diffuse_source=None,
):
    a, b, c, d = rect
    u, v = (point[0] - a) / (b - a), (point[1] - c) / (d - c)
    req = {
        "region": [
            max(0, u - 1e-6),
            min(1, u + 1e-6),
            max(0, v - 1e-6),
            min(1, v + 1e-6),
        ]
    }
    if scene:
        req["sceneFile"] = str(scene)
    if exit_from:
        req["exitFrom"] = exit_from
    if diffuse_source:
        req["diffuseSource"] = diffuse_source
    args = [
        "node",
        "scripts/probe-light.mjs",
        surface,
        "0",
        "0",
        "back" if surface == "print-paper" else "front",
        str(angle),
        str(count),
        json.dumps(edits or {}),
        json.dumps(req),
    ]
    result = json.loads(subprocess.check_output(args, text=True))
    return {
        k: result[k]
        for k in ("reference", "standardError", "paths", "region", "exitResponse")
        if k in result
    }


def fine_reference(files=None):
    """Compare independently refined area solutions at the four published probe positions."""
    field = query["load"]()
    base = json.loads(
        (query["ROOT"] / "benchmarks/finite-cavity-equilibrium.json").read_text()
    )
    points = base["reference_points"]
    paper, wall, h, rp, rw, lamp, power = cavity["room"]()
    bounds = [query["paper_at"](field, point) for point in points]
    out = []
    for i, step in enumerate((0.0025, 0.002)):
        ref = (
            json.loads(Path(files[i]).read_text())
            if files
            else cavity["continuum_reference"](
                paper, wall, h, rp, rw, [complex(*p) for p in points], step, lamp, power
            )
        )
        failures = []
        for j, (v, box) in enumerate(zip(ref["lamp_paper_rgb"], bounds, strict=True)):
            for c, (x, lo, hi) in enumerate(
                zip(v, box["lower"], box["upper"], strict=True)
            ):
                if x < lo or x > hi:
                    failures.append(
                        dict(point=j, channel=c, distance=max(lo - x, x - hi))
                    )
        out.append(dict(step_metres=step, outside=failures, reference=ref))
    return dict(points=points, analytical_intervals=bounds, refinements=out)


def floor_density_reference():
    cases = json.loads(
        (query["ROOT"] / "benchmarks/floor-cavity-source.json").read_text()
    )
    room = json.loads(
        subprocess.check_output(
            [
                "node",
                "--input-type=module",
                "-e",
                "import {buildRoom} from './src/room.js';console.log(JSON.stringify(buildRoom()))",
            ],
            text=True,
        )
    )
    wall = next(s for s in room["rectangles"] if s["id"] == "north-wall")
    rect = query["load"]()["paper"]
    out = []
    for case in cases:
        x, y, z = case["floor_point"]
        source = dict(center=[x, y, z + wall["center"][2]], normal=[0, 1, 0])
        oracle = path_probe(
            None,
            "print-paper",
            rect,
            case["paper_probe"],
            1048576,
            exit_from=["north-wall", "print-paper"],
            diffuse_source=source,
        )
        mean, se = np.array(oracle["reference"]), np.array(oracle["standardError"])
        lo, hi = [np.array(case["settled_density"][k]) for k in ("lower", "upper")]
        out.append(
            dict(
                floor_point=case["floor_point"],
                paper_probe=case["paper_probe"],
                source=source,
                analytical=case["settled_density"],
                oracle={
                    k: oracle[k]
                    for k in ("reference", "standardError", "paths", "region")
                },
                compatible_at_five_standard_errors=bool(
                    np.all((mean >= lo - 5 * se) & (mean <= hi + 5 * se))
                ),
            )
        )
    return out


def main():
    field = query["load"]()
    root = query["ROOT"]
    base = json.loads((root / "benchmarks/finite-cavity-equilibrium.json").read_text())
    paper, wall, h = field["paper"], field["wall"], field["gap"]
    pts = base["reference_points"]
    room = json.loads(
        subprocess.check_output(
            [
                "node",
                "--input-type=module",
                "-e",
                "import {buildRoom} from './src/room.js';console.log(JSON.stringify(buildRoom()))",
            ],
            text=True,
        )
    )
    rows = {s["id"]: s for s in room["rectangles"]}
    f = rows["floor"]
    zz = f["center"][2] - rows["north-wall"]["center"][2]
    floor = [
        f["center"][0] - f["axisU"][0],
        f["center"][0] + f["axisU"][0],
        zz - f["axisV"][2],
        zz + f["axisV"][2],
    ]
    # The authored floor and wall meet. Remove roundoff from subtracting their world origins.
    assert abs(floor[2]) < 1e-14
    floor[2] = 0.0
    inputs = []
    for surf, points in (
        ("paper", pts),
        ("wall", [[0.25, 1.94], [-1.4, 3.2], [0.25, 0.8], [0.57, 2.92]]),
    ):
        for point in points:
            end = np.array(floor_input(surf, point, paper, floor, h))
            ref = floor_reference(surf, point, paper, floor, h)
            assert max(abs(end - ref)) < 3e-11
            inputs.append(
                {
                    "surface": surf,
                    "point": point,
                    "endpoint": end.tolist(),
                    "area_check": ref.tolist(),
                }
            )
    test_wall = [[0.25, 1.94], [-0.59, 1.1], [1.11, 2.92], [1.36, 1.61]]
    wall_points, flux = query["wall_at"](field, test_wall)
    names = ["print-paper", "north-wall"]
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as fixture:
        json.dump(
            {**room, "rectangles": [rows[k] for k in names], "roundedBoxes": []},
            fixture,
        )
        fixture.flush()
        checks = []
        for surf, rect, points in (
            (names[0], paper, [*pts, [-0.31, 1.172], [0.734, 2.621]]),
            (names[1], wall, test_wall),
        ):
            for i, point in enumerate(points):
                oracle = path_probe(fixture.name, surf, rect, point, 262144)
                if surf == names[0]:
                    bounds = query["paper_at"](field, point)
                    lo, hi = bounds["lower"], bounds["upper"]
                else:
                    lo, hi = (
                        wall_points[i][key]
                        for key in ("lower_returned", "upper_returned")
                    )
                # Probe-light averages a tiny rectangle. Each positive optical row
                # has |grad K|/K <= 2/h, including at a finite aperture boundary.
                patch = np.expm1(
                    2e-6 * np.hypot(rect[1] - rect[0], rect[3] - rect[2]) / h
                )
                mean, se = (
                    np.array(oracle["reference"]),
                    np.array(oracle["standardError"]),
                )
                assert np.all(np.array(lo) * (1 - patch) - 5 * se <= mean)
                assert np.all(np.array(hi) * (1 + patch) + 5 * se >= mean)
                checks.append(
                    {
                        "surface": surf,
                        "point": point,
                        "lower": lo,
                        "upper": hi,
                        "oracle": oracle,
                    }
                )
    full = []
    for angle, edits in ((24, {"slats": 1}), (-46, {"slats": 1}), (24, {})):
        oracle = path_probe(None, names[0], paper, pts[0], 1048576, angle, edits, names)
        e = oracle["exitResponse"]
        inside, external = [
            np.array(e[k]["mean"]) for k in ("(inside)", "(all outside)")
        ]
        assert np.max(abs(inside + external - oracle["reference"])) < 1e-12
        destinations = [
            v["mean"] for k, v in e.items() if not k.startswith("(") and " -> " not in k
        ]
        assert np.max(abs(np.sum(destinations, axis=0) - external)) < 1e-12
        edges = [v["mean"] for k, v in e.items() if " -> " in k]
        assert np.max(abs(np.sum(edges, axis=0) - external)) < 1e-12
        full.append(dict(angle=angle, slats=edits.get("slats", 9), **oracle))
    z = np.random.default_rng(20261120).uniform(paper[::2], paper[1::2], size=(500, 2))
    tick = perf_counter()
    for point in z:
        v = query["paper_at"](field, point)
        assert np.all(np.array(v["lower"]) <= v["upper"])
    seconds = perf_counter() - tick
    result = {
        "isolated_oracles": checks,
        "wall_outgoing": wall_points,
        "integrated_bounds": flux,
        "full_room_centre": full,
        "floor_extent": floor,
        "floor_affine_inputs": inputs,
        "query_count": len(z),
        "seconds_for_both_paper_bounds_rgb": seconds,
        "field_gzip_bytes": query["DEFAULT"].stat().st_size,
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--fine", action="store_true")
    group.add_argument("--floor-density", action="store_true")
    parser.add_argument(
        "--area-records",
        nargs=2,
        metavar=("2.5MM", "2MM"),
        help="use saved continuum_reference outputs for --fine",
    )
    args = parser.parse_args()
    if args.area_records and not args.fine:
        parser.error("--area-records requires --fine")
    if args.fine or args.floor_density:
        print(
            json.dumps(
                fine_reference(args.area_records)
                if args.fine
                else floor_density_reference(),
                indent=2,
                allow_nan=False,
            )
        )
    else:
        main()
