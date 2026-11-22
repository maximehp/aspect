"""Certify a finite logarithmic edge expression against independent scalar series."""

from collections import Counter
import argparse, json, runpy, subprocess, time
from pathlib import Path
from flint import ctx, arb, arb_poly

root = Path(__file__).resolve().parents[1]
a = runpy.run_path(root / "research/lighting/exterior-aperture.py")
law = runpy.run_path(root / "research/lighting/rational-edge-period.py")


def check(W, P, power, count, kind):
    # The independent scalar expansion uses P>=W^2 on these physical arcs.
    t = time.perf_counter()
    out, method, bits = law["certified_log_moments"](W, P, power, count, arb(2) ** -50)
    elapsed = time.perf_counter() - t
    ref = a["scalar_moments"](W, P, power, count)
    if not all(
        v.overlaps(q) and v.rad() < arb(2) ** -50 for v, q in zip(out, ref, strict=True)
    ):
        raise ArithmeticError(
            "rational edge primitive and independent scalar series disagree"
        )
    return dict(
        kind=kind,
        method=method,
        bits=bits,
        seconds=elapsed,
        moments=count + 1,
        maxRadius=max(float(v.rad()) for v in out),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--graphs", type=Path, required=True)
    ap.add_argument(
        "--apertures",
        type=Path,
        help="Optional archived positive clipping reference in the same authored pose",
    )
    args = ap.parse_args()
    with ctx.workprec(288):
        graph = next(
            v for v in json.loads(args.graphs.read_text()) if v["name"] == "studio"
        )
        g = a["model"]["ExteriorExchange"](graph, 4)
        if args.apertures:
            d = json.loads(args.apertures.read_text())
        else:
            d = json.loads(
                subprocess.check_output(
                    [
                        "node",
                        "scripts/studio-exterior-apertures.mjs",
                        "studio",
                        g.wall[0],
                        str(g.wall[1]),
                    ],
                    cwd=root,
                )
            )
        assert d["sceneHash"] == graph["sceneHash"]
        rec = next(r for r in d["receivers"] if r.get("floorOffset") == 0)
        box = next(s["xb"] for s in g.bases if not s["axis"])
        rows = []
        for x, y, W, line, sg in a["contours"](g, d, rec, box):
            if line:
                pairs = [(p(-1) / W(-1), p(1) / W(1)) for p in (x, y)]
                x, y = [arb_poly([(a + b) / 2, (b - a) / 2]) for a, b in pairs]
                W = arb_poly([1])
            rows.append(
                check(W, x * x + y * y + W * W, 11, 24, "straight" if line else "conic")
            )
        p = arb_poly([2, 0, 1])
        for W, P, label in [
            (arb_poly([1]), arb_poly([1]), "constant"),
            (p, p * p, "shared repeated poles"),
            (arb_poly([1]), (p * p + arb(2) ** -70), "near collision"),
        ]:
            rows.append(check(W, P, 7, 16, label))
    print(
        json.dumps(
            dict(
                sceneHash=d["sceneHash"],
                position=rec["p"],
                counts=dict(Counter(r["kind"] for r in rows)),
                rows=rows,
            ),
            indent=2,
        )
    )
