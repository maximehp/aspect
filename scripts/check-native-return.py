"""Whole-room native Schur support, reciprocity and independent weighted checks."""

import argparse, json, math, runpy, time
from pathlib import Path
from fractions import Fraction as Q
from concurrent.futures import ProcessPoolExecutor
from flint import ctx, arb

base = Path(__file__).resolve().parents[1]
ref = runpy.run_path(base / "scripts/check-studio-native-source.py")
m = ref["native"]


def evaluate(job):
    pair, body, ports, measure = job
    a, b = [ports[pair[k]] for k in ["a", "b"]]
    record = dict(a=pair["a"], b=pair["b"], status=pair["status"])
    if pair["status"] != "natural charts":
        return record
    parts = []
    start = time.monotonic()
    for chart in m["charts"](body):
        z = m["chart_law"](
            chart, a["p"], b["p"], b["n"], a["cones"] + b["cones"], peer_normal=a["n"]
        )
        if not z:
            continue
        n = sum(len(s) for _, _, s in z[0])
        item = dict(signs=chart[0], spans=n)
        if measure:
            # Use reciprocity as an exact polynomial/domain identity before
            # comparing a numerical area integration of the actual density.
            rev = m["chart_law"](
                chart,
                b["p"],
                a["p"],
                a["n"],
                b["cones"] + a["cones"],
                peer_normal=b["n"],
            )
            assert (
                rev
                and rev[0] == z[0]
                and rev[1] == z[1]
                and rev[2] == (z[2][1], z[2][0], z[2][2])
            )
            direct = ref["physical_reference"](z, pair=True)
            f = m["series"](z, chart, body, a["p"], b["p"], pair=True)
            try:
                decided = False
                for prec, degree in [
                    (320, 2),
                    (512, 4),
                    (768, 6),
                    (1024, 8),
                    (1536, 12),
                ]:
                    with ctx.workprec(prec):
                        val = m["stieltjes_bounds"](z, f, degree)
                        if val.rad() < arb("1e-14") + abs(val) * arb("2e-4"):
                            low = math.nextafter(float(val.lower()), -math.inf)
                            high = math.nextafter(float(val.upper()), math.inf)
                            decided = True
                            break
                if not decided:
                    raise ArithmeticError(
                        "Finite diagnostic schedule did not certify the target width"
                    )
                assert low - 2e-17 <= direct <= high + 2e-17, (low, direct, high)
                item.update(lower=low, upper=high, degree=degree)
            except (ArithmeticError, ValueError, ZeroDivisionError) as e:
                item["unresolved"] = str(e)
            item["reference"] = direct
        parts.append(item)
    record.update(
        status="visible" if parts else "zero by empty aperture",
        charts=parts,
        seconds=time.monotonic() - start,
    )
    if measure and parts:
        factor = math.sqrt(
            math.prod(float(sum(Q(x) ** 2 for x in e["n"])) for e in (a, b))
        )
        record["unitReference"] = sum(p["reference"] for p in parts) / factor
        if all("lower" in p for p in parts):
            with ctx.workprec(160):
                scale = arb(1)
                for e in (a, b):
                    scale *= arb(m["rational"](sum(Q(x) ** 2 for x in e["n"]))).sqrt()
                out = sum(arb(p["lower"]).union(arb(p["upper"])) for p in parts) / scale
                record["unitKernel"] = [
                    math.nextafter(float(out.lower()), -math.inf),
                    math.nextafter(float(out.upper()), math.inf),
                ]
    return record


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input", type=Path)
    p.add_argument(
        "--inventory",
        type=Path,
        help="Uses a previous support inventory to select varied nonzero pairs for weighted testing",
    )
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    data = json.loads(args.input.read_text())
    prior = json.loads(args.inventory.read_text()) if args.inventory else None
    if prior and prior["sceneHash"] != data["sceneHash"]:
        raise ValueError("Stale pose")
    results = []
    for k, case in enumerate(data["cases"]):
        pairs = case["pairs"]
        if prior:
            actual = [
                r for r in prior["cases"][k]["results"] if r["status"] == "visible"
            ]
            # Select distinct diagonal/offdiagonal and flat/cylinder/sphere
            # feature combinations. This selection only controls verification.
            used = set()
            ids = set()
            for row in actual:
                kind = (
                    row["a"] == row["b"],
                    tuple(
                        sorted(
                            {sum(bool(x) for x in c["signs"]) for c in row["charts"]}
                        )
                    ),
                )
                if kind not in used:
                    used.add(kind)
                    ids.add((row["a"], row["b"]))
            pairs = [r for r in pairs if (r["a"], r["b"]) in ids]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = list(
                pool.map(
                    evaluate,
                    [(r, case["body"], case["ports"], bool(prior)) for r in pairs],
                    chunksize=1,
                )
            )
        results.append(
            {k: v for k, v in case.items() if k not in ("body", "ports", "pairs")}
            | dict(ports=[[p["owner"], p["side"]] for p in case["ports"]], results=rows)
        )
    print(
        json.dumps(
            dict(study=data["study"], sceneHash=data["sceneHash"], cases=results),
            indent=2,
            allow_nan=False,
        )
    )
    if prior and any("unitKernel" not in r for c in results for r in c["results"]):
        raise SystemExit(1)
