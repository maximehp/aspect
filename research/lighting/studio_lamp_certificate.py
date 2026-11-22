"""Whole-cone visibility for the actual authored studio lamp and compact wall apertures."""

import json
import subprocess
from dataclasses import dataclass
from fractions import Fraction as Fr
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


@dataclass(frozen=True)
class PlateInputs:
    center: tuple
    radius: Fr
    paper: tuple
    wall: tuple
    gap: Fr
    paper_gain: Fr
    wall_gain: Fr
    light: tuple
    height: Fr
    intensity: Fr


def scene(lamp_y_shift=0, *, angle_degrees=24):
    js = """
      import {buildRoom} from './src/room.js';
      import {sheetChart} from './src/sheet-geometry.js';
      import {exact} from './src/authored-scalar.js';
      import {compileIncidence,bindIncidence} from './src/optical-incidence.js';
      const r=buildRoom({slats:1,angle:Number(process.argv[2])*Math.PI/180});
      r.lightPosition=[...r.lightPosition];
      r.lightPosition[1]+=Number(process.argv[1]);
      const shapes=[...r.rectangles,...r.roundedBoxes];
      const {groups}=bindIncidence(compileIncidence(shapes),r.lightPosition);
      const out={lampDomains:groups.map(g=>({id:shapes[g.owner].id,...(g.sheet?{bound:g.bound}:{solid:g.solid})})),sheets:r.rectangles.map(s=>({id:s.id,...sheetChart(s),color:s.color.map(exact)})),
        boxes:r.roundedBoxes.map(s=>({id:s.id,center:s.center.map(exact),axes:s.axes.map(row=>row.map(exact)),
                                     half:s.halfSize.map(exact)})),
        lamp:r.lightPosition.map(exact),rgb:r.lampRGB.map(exact)};
      console.log(JSON.stringify(out,(_,v)=>typeof v==='bigint'?String(v):v));
    """

    def unpack(d):
        return Fr(int(d["n"]), int(d["d"])) if d.keys() == {"n", "d"} else d

    return json.loads(
        subprocess.check_output(
            ["node", "--input-type=module", "-e", js, "--", str(float(lamp_y_shift)),str(float(angle_degrees))], cwd=ROOT
        ),
        object_hook=unpack,
    )


def ranges(sheet):
    return tuple(
        (c - abs(u) - abs(v), c + abs(u) + abs(v))
        for c, u, v in zip(sheet["center"], sheet["axisU"], sheet["axisV"])
    )


def cross_section(vertices, axis, height):
    # The convex hull of the lamp and aperture rectangle cuts each coordinate
    # plane in the convex hull of all pairwise segment intersections.
    pts = [v for v in vertices if v[axis] == height]
    for p, q in combinations(vertices, 2):
        if min(p[axis], q[axis]) < height < max(p[axis], q[axis]):
            t = (height - p[axis]) / (q[axis] - p[axis])
            pts.append(tuple(a + t * (b - a) for a, b in zip(p, q)))
    return pts


def outside(pts, box):
    return not pts or any(
        max(p[i] for p in pts) < lo or min(p[i] for p in pts) > hi
        for i, (lo, hi) in enumerate(box)
    )


def rectangles(data, region, receiver="north-wall"):
    old = {s["id"]: s for s in data["sheets"]}
    wall = old[receiver]
    z = wall["center"][2]
    vertices = [tuple(data["lamp"]), *((a, b, z) for a, b in product(*region))]
    statuses = {}
    for s in data["sheets"]:
        box = ranges(s)
        assert all(sum(v != 0 for v in s[k]) == 1 for k in ("axisU", "axisV"))
        ax = next(i for i, (a, b) in enumerate(box) if a == b)
        pts = cross_section(vertices, ax, box[ax][0])
        if s is wall:
            result = "receiving endpoint"
        elif outside(pts, box):
            result = "clear"
        elif all(
            all(lo <= p[i] <= hi for i, (lo, hi) in enumerate(box)) for p in pts
        ) and (
            min(v[ax] for v in vertices[1:]) > box[ax][0] > vertices[0][ax]
            or max(v[ax] for v in vertices[1:]) < box[ax][0] < vertices[0][ax]
        ):
            result = "blocked"
        else:
            result = "needs clipping"
        statuses[s["id"]] = result
    for s in data["boxes"]:
        # The rotated outer cuboid encloses the exact fillet at this pose.
        # Increase its extent by 1 mm to cover the roundoff of the authored rotation axes.
        widths = [
            sum(abs(row[i]) * a for row, a in zip(s["axes"], s["half"])) + Fr(1, 1000)
            for i in range(3)
        ]
        box = tuple((c - d, c + d) for c, d in zip(s["center"], widths))

        def clear_ax(i, box=box):
            a, b = box[i]
            pts = (
                [v for v in vertices if a <= v[i] <= b]
                + cross_section(vertices, i, a)
                + cross_section(vertices, i, b)
            )
            return outside(pts, box)

        statuses[s["id"]] = (
            "clear" if any(clear_ax(i) for i in range(3)) else "needs clipping"
        )
    return statuses


def window_edge(data, region, receiver="north-wall"):
    sheets = {s["id"]: s for s in data["sheets"]}
    z = sheets[receiver]["center"][2]
    upper = ranges(sheets["window-above"])
    lamp = tuple(data["lamp"])
    pts = cross_section(
        [lamp, *((a, b, z) for a, b in product(*region))], 0, upper[0][0]
    )
    assert lamp[0] < upper[0][0] < region[0][0] and pts
    assert all(p[1] < upper[1][1] and upper[2][0] < p[2] < upper[2][1] for p in pts)
    return (upper[1][0] - lamp[1]) / (upper[0][0] - lamp[0])


def read(center=(Fr(-597, 1000), Fr(37, 20)), data=None, window_cut=False, channel=0):
    data = scene() if data is None else data
    sheets = {s["id"]: s for s in data["sheets"]}
    p, w = (sheets[k] for k in ("print-paper", "north-wall"))
    z = w["center"][2]
    R = Fr(9, 1000)

    def audit(c):
        return rectangles(data, tuple((v - R, v + R) for v in c))

    old = audit((center[0], Fr(2)))
    new = audit(center)
    assert old["window-above"] == "blocked"
    assert all(
        v in ("clear", "receiving endpoint")
        or (window_cut and k == "window-above" and v == "needs clipping")
        for k, v in new.items()
    ), new
    geometry = PlateInputs(
        center,
        R,
        ranges(p)[:2],
        ranges(w)[:2],
        p["center"][2] - z,
        p["color"][channel],
        w["color"][channel],
        tuple(data["lamp"][:2]),
        data["lamp"][2] - z,
        data["rgb"][channel],
    )
    return geometry, old, new


if __name__ == "__main__":
    g, old, new = read()
    print(
        "initial disk",
        [(k, v) for k, v in old.items() if v not in ("clear", "receiving endpoint")],
    )
    print(
        "exposed disk",
        len(new) - 1,
        "certified clear occluders",
        "gap",
        g.gap,
        "paper x",
        g.paper[0],
    )


class WallLamp:
    """Bind exact studio sheet cones and the rounded-box predicate to the whole wall chart."""

    def __init__(self, data):
        from math import lcm
        from runpy import run_path

        native = run_path(str(Path(__file__).with_name("curved-domain.py")))
        self.hit = native["blocked"]
        wall = next(r for r in data["sheets"] if r["id"] == "north-wall")
        self.region = ranges(wall)[:2]
        z = wall["center"][2]
        (x0, x1), (y0, y1) = self.region
        corners = tuple(product(*self.region))
        self.sheets = []
        self.solids = []

        def homogenize(coords):
            den = lcm(*(Fr(x).denominator for x in coords))
            return tuple(int(x * den) for x in coords) + (den,)

        tri = [homogenize(p) for p in ((x0, y0, z), (x1, y0, z), (x0, y1, z))]
        for row in data["lampDomains"]:
            if row["id"] == "north-wall":
                continue
            if "solid" in row:
                self.solids.append(
                    native["make_leg"](row["solid"], homogenize(data["lamp"]), tri)
                )
                continue
            b = row["bound"]
            assert not b.get("onPlane")
            tests = []
            blocked = True
            for strict, coeffs in [
                (True, b["behind"]),
                *((False, v) for v in b["sides"]),
            ]:
                a, e, f, c = map(int, coeffs)
                c += f * z
                values = [a * x + e * y + c for x, y in corners]
                if max(values) < 0 or (strict and max(values) == 0):
                    blocked = False
                    break
                if min(values) < 0 or (strict and min(values) == 0):
                    tests.append((a, e, c, strict))
            if blocked:
                self.sheets.append(tuple(tests))

    def visible(self, p):
        x, y = map(Fr, p)
        for row in self.sheets:
            if all(
                (a * x + b * y + c > 0 if strict else a * x + b * y + c >= 0)
                for a, b, c, strict in row
            ):
                return False
        (x0, x1), (y0, y1) = self.region
        u, v = (x - x0) / (x1 - x0), (y - y0) / (y1 - y0)
        return not any(self.hit(s, u, v) for s in self.solids)
