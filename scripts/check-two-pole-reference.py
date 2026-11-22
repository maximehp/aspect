"""Independently integrate the physical scattered field from each measured port."""

from pathlib import Path
import argparse, json, os, runpy, subprocess, tempfile

for key in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.stats import qmc
from flint import ctx

root = Path(__file__).resolve().parents[1]
m = runpy.run_path(root / "research/lighting/exterior-resolvent.py")


def check(graphs, file, exponent):
    data = json.loads(file.read_text())
    graph = next(a for a in graphs if a["name"] == data["study"])
    with ctx.workprec(320):
        g = m["ExteriorExchange"](graph, data["degree"])
    physical = runpy.run_path(root / "scripts/exterior-reference.py")[
        "PhysicalExterior"
    ](g, 18)
    state = physical.solve(0)
    xfield = physical.Xsource[:, 0] + float(g.rho[0]) * (
        physical.K @ (physical.wy * state)
    )
    ports = data["ports"]
    used = (
        range(len(ports))
        if data["mode"] == "all"
        else sorted({item["port"] for r in data["receivers"] for item in r["ports"]})
    )
    used = data.get("checkedPorts") or used
    for port in used:
        if port:
            i = port - 1
            s = g.faces[i]
            bounds = np.array(s["yb"], dtype=float)
        else:
            bounds = (
                np.array(g.rect[1:], dtype=float)
                - np.array(g.c[1:], dtype=float)[:, None]
            ) / float(g.scale)
        blocks = []
        for seed in range(8):
            uv = bounds[:, 0] + (bounds[:, 1] - bounds[:, 0]) * qmc.Sobol(
                2, scramble=True, seed=274268 + seed
            ).random_base2(exponent)
            pos = np.zeros((len(uv), 3))
            if port:
                pos[:, s["dims"]] = uv
                pos[:, s["axis"]] = float(s["d"])
                radiance = np.concatenate(
                    [
                        float(s["trace"]["color"][0])
                        * (
                            physical.kernel(physical.X, q, np.full(len(q), i)).T
                            @ (physical.wx * xfield)
                        )
                        for q in np.array_split(uv, max(1, len(uv) // 64))
                    ]
                )
            else:
                pos[:, 1:] = uv
                radiance = np.concatenate(
                    [
                        float(g.rho[0])
                        * physical.kernel(q, physical.Y, physical.indices)
                        @ (physical.wy * state)
                        for q in np.array_split(uv, max(1, len(uv) // 128))
                    ]
                )
            world = (pos * float(g.scale) + np.array(g.c, float)) @ np.array(
                g.frame, float
            )
            blocks.append(np.column_stack([world, radiance]))
        with tempfile.NamedTemporaryFile() as tmp:
            np.vstack(blocks).tofile(tmp)
            tmp.flush()
            node = [
                "node",
                "scripts/studio-exterior-apertures.mjs",
                data["study"],
                json.dumps(ports),
                str(port),
                tmp.name,
            ]
            refs = json.loads(subprocess.check_output(node, cwd=root))
        for r in data["receivers"]:
            ref = refs[r["index"]]
            if ref["owner"] != r["owner"] or ref["p"] != r["p"]:
                raise ValueError("Reference point mismatch")
            mean = float(np.mean(ref["blocks"]))
            se = float(np.std(ref["blocks"], ddof=1) / np.sqrt(8))
            entry = next((item for item in r["ports"] if item["port"] == port), None)
            if entry is None:
                if mean != 0:
                    raise AssertionError(
                        ("missing nonzero aperture", r["owner"], port, mean)
                    )
                continue
            if "unresolved" in entry:
                entry.update(independent=mean, scrambleSE=se, agreementWithin5SE=False)
                continue
            a, b = entry["radiance"]
            entry.update(independent=mean, scrambleSE=se)
            entry["agreementWithin5SE"] = (
                a <= b and max(a - mean, mean - b) <= 5 * se + 1e-9
            )
    data["samplesPerPort"] = 8 * (1 << exponent)
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--graphs", required=True, type=Path)
    p.add_argument("--input", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--samples-power", type=int, default=12)
    a = p.parse_args()
    result = check(json.loads(a.graphs.read_text()), a.input, a.samples_power)
    a.output.write_text(json.dumps(result, indent=2) + "\n")
    if any(
        not w["agreementWithin5SE"] for r in result["receivers"] for w in r["ports"]
    ):
        raise SystemExit(1)
