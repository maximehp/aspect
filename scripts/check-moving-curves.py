"""Verify signed moving-aperture expressions after clipping native silhouettes."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import argparse, json, runpy
from flint import arb, ctx

root = Path(__file__).resolve().parents[1] / "research/lighting"
geometry = runpy.run_path(root / "curved-domain.py")
moments = runpy.run_path(root / "curved-moments.py")


def integral(cells, solids, axis):
    total = [arb(0) for _ in range(3)]
    k = (axis + 1) % 3
    l = (k + 1) % 3
    for c in cells:
        vs = c["poly"]
        for i in range(1, len(vs) - 1):
            tri = [vs[0], vs[i], vs[i + 1]]
            xy = [[Q(int(p[j]), int(p[3])) for j in (k, l)] for p in tri]
            a, b = ([u - v for u, v in zip(point, xy[0])] for point in xy[1:])
            d = moments["ball"](abs(a[0] * b[1] - a[1] * b[0]) * c.get("weight", 1))
            if d.is_zero():
                continue
            if c["cuts"]:
                legs = [
                    geometry["make_leg"](solids[g["owner"]], g["eye"], tri)
                    for g in c["cuts"]
                ]
                domain, _ = geometry["aperture"](legs)
                T = moments["moment_table"](geometry, domain, 1)
                u, v, w = T[1][0], T[0][1], T[0][0]
            else:
                u = v = arb(1) / 6
                w = arb(1) / 2
            total[0] += w * d
            for j in range(2):
                total[j + 1] += d * (
                    moments["ball"](xy[0][j]) * w
                    + moments["ball"](a[j]) * u
                    + moments["ball"](b[j]) * v
                )
    return total


def check(t):
    row, solids = t
    with ctx.workprec(240):
        result = dict(
            source=row["source"], receiver=row["receiver"], p=row["p"], n=row["n"]
        )
        try:
            a, b = [
                integral(row[k], solids, row["axis"]) for k in ["cells", "reference"]
            ]
            if not all(x.overlaps(y) for x, y in zip(a, b)):
                raise ArithmeticError("Different physical area or first spatial moment")
            width = max(float(x.rad()) for x in a + b)
            if width > 1e-12:
                raise ArithmeticError("Unresolved moment precision")
            return dict(
                result,
                area=float(a[0]),
                firstMoments=[float(v) for v in a[1:]],
                maxRadius=width,
            )
        except (ValueError, ArithmeticError) as ex:
            return dict(result, unresolved=str(ex))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input", type=Path)
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    studies = []
    for s in json.loads(a.input.read_text()):
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            rows = list(pool.map(check, [(r, s["solids"]) for r in s["curvedRows"]]))
        studies.append(dict(study=s["study"], rows=rows))
    print(json.dumps(studies, indent=2, allow_nan=False))
    if any("unresolved" in r for s in studies for r in s["rows"]):
        raise SystemExit(1)
