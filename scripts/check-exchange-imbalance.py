"""Global physical imbalance of the lamp field with the solved exchange block.

All other surfaces carry the exact supplied law. This lower comparison only
measures the remaining equations. It cannot publish or render a studio frame.
"""

import argparse, gzip, hashlib, json, math, runpy, subprocess
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from flint import ctx

root = Path(__file__).resolve().parents[1]
m = runpy.run_path(root / "research/lighting/exterior-resolvent.py")


def audit(graph, degree, withimage):
    g = m["ExteriorExchange"](graph, degree)
    S = m["PreparedExterior"](g)
    ports = [g.wall] + [(s["owner"], s["trace"]["side"]) for s in g.faces]
    path = root / "benchmarks"
    losses = next(
        t
        for t in json.loads((path / "studio-loss.json").read_text())["studies"]
        if t["study"] == graph["name"]
    )
    if losses["sceneHash"] != graph["sceneHash"]:
        raise ValueError("Stale transport certificate")
    bounds = []
    for k, data in enumerate(losses["perChannel"]):
        traces = data["traces"]
        # These recorded binary64 mass and capture ceilings were rounded outward
        # by adjoint-loss.js. No numerical image or ray participates in the proof.
        first = sum(
            Q(t["suppliedMassUpper"]) * Q(t["firstReturnUpper"]) for t in traces
        )
        residual = first
        error = Q(data["returnedSourceMassCeiling"])
        power = []
        for j, (owner, side) in enumerate(ports):
            t = next(
                t
                for t in traces
                if t["id"] == owner and t["side"] == (0 if side == 1 else 1)
            )
            # reflected_power encloses the physical isolated answer; the lower
            # endpoint is the outward lower bound on our physical subsolution.
            v = S.reflected_power(j - 1 if j else None, k)
            h = Q(math.nextafter(float(v.lower()), -math.inf))
            residual -= (1 - Q(t["firstReturnUpper"])) * h
            error -= h
            power.append(float(h))
        q = Q(data["qUpper"])
        bounds.append(
            dict(
                scatteredMassByPortLower=power,
                positiveResidualUpper=math.ceil(residual * 10**6) / 10**6,
                wholeAreaErrorUpper=math.ceil(error * 10**6) / 10**6,
                weightedContractionUpper=float(q),
            )
        )
    record = dict(
        study=graph["name"],
        degree=degree,
        ports=ports,
        channels=bounds,
        paperBackReflected=0,
    )
    if withimage:
        ref = json.loads((path / (graph["name"] + "-response.json")).read_text())
        raster = ref["referenceRaster"]
        compressed = (path / raster["file"]).read_bytes()
        if hashlib.sha256(compressed).hexdigest() != raster["sha256"]:
            raise ValueError("Reference checksum")
        physical = (
            np.frombuffer(gzip.decompress(compressed), dtype="<f4")
            .reshape(-1, 3, 2)[:, :, 0]
            .astype(float)
        )
        visible = json.loads(
            subprocess.check_output(
                [
                    "node",
                    "scripts/exchange-image-points.mjs",
                    graph["name"],
                    json.dumps(ports),
                ],
                cwd=root,
            )
        )
        if (
            visible["sceneHash"] != graph["sceneHash"]
            or len(physical) != visible["height"] * visible["width"]
        ):
            raise ValueError("Reference dimensions or pose")
        comparison = np.zeros_like(physical)
        for pixel, port, p in visible["hits"]:
            # The independent camera rounds its hit; put that observation back
            # on its actual owner before evaluating the continuous trial field.
            local = g.local(p)
            axis = g.faces[port - 1]["axis"] if port else 0
            local[axis] = g.c[axis] + (g.faces[port - 1]["d"] * g.scale if port else 0)
            wp = [sum(local[i] * g.frame[i][k] for i in range(3)) for k in range(3)]
            for k in range(3):
                if port:
                    s = g.faces[port - 1]
                    _, _, inc, c = S.models[k, -1]
                    row = g.at_face(port - 1, wp)
                    v = sum(
                        z * inc[s["offset"] + j, 0] for j, z in enumerate(row.entries())
                    ) * m["ball"](c * Q(s["trace"]["color"][k]))
                else:
                    v = sum(
                        (r * c)[0, 0]
                        for (_, r), c in zip(
                            g.wall_polynomials(wp), S.wallFields[k, -1]
                        )
                        if r is not None
                    )
                comparison[pixel, k] = float(v / m["ball"](1 + S.source_error))
        record["comparison"] = dict(
            size=[visible["width"], visible["height"]],
            blockPixels=len(visible["hits"]),
            mean=comparison.mean(axis=0).tolist(),
            reference=physical.mean(axis=0).tolist(),
            RGBRMSE=np.sqrt(((physical - comparison) ** 2).mean(axis=0)).tolist(),
            referenceSHA256=raster["sha256"],
        )
    return record


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--graphs", type=Path, required=True)
    p.add_argument("--degree", default=10, type=int)
    p.add_argument("--study", default="studio")
    p.add_argument("--image", action="store_true")
    a = p.parse_args()
    g = next(s for s in json.loads(a.graphs.read_text()) if s["name"] == a.study)
    with ctx.workprec(128 + 32 * a.degree):
        print(json.dumps(audit(g, a.degree, a.image), indent=2, allow_nan=False))
