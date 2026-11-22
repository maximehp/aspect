"""Verify moment primitives on complete physically clipped finite-source areas."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import json, math, os, runpy, sys
from flint import ctx
import mpmath as mp
from scipy.integrate import quad

kernel = runpy.run_path(
    Path(__file__).resolve().parents[1] / "research/lighting/curved-domain.py"
)
make_leg, aperture, blocked = (kernel[k] for k in ("make_leg", "aperture", "blocked"))
tables = runpy.run_path(
    Path(__file__).resolve().parents[1] / "research/lighting/curved-moments.py"
)
indices = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
numeric_x = kernel["branch_value"]


def test_pair(job):
    name, dst, row, solids = job
    covered = 0.0
    cells = checks = bands = active = 0
    largest = 0.0
    tests = 0
    area_error = 0.0
    for cell in [{"poly": p, "cuts": []} for p in row["cells"]] + row["curvedCells"]:
        vs = cell["poly"]
        for i in range(1, len(vs) - 1):
            tri = [vs[0], vs[i], vs[i + 1]]
            P = [[Q(int(v), int(p[3])) for v in p[:3]] for p in tri]
            du = [y - x for x, y in zip(P[0], P[1])]
            dv = [y - x for x, y in zip(P[0], P[2])]
            k = (row["normalAxis"] + 1) % 3
            j = (k + 1) % 3
            jac = abs(du[k] * dv[j] - du[j] * dv[k])
            if not jac:
                continue
            legs = [
                make_leg(solids[cut["owner"]], cut["eye"], tri) for cut in cell["cuts"]
            ]
            domain, n = aperture(legs)
            checks += n
            cells += 1
            bands += len(domain)
            active += sum(len(z) for _, _, z in domain)
            for bits in (160, 320, 640, 1280, 2560):
                with ctx.workprec(bits):
                    T = tables["moment_table"](kernel, domain, 2)
                    calculated = {ij: T[ij[0]][ij[1]] for ij in indices}
                    if all(
                        x.is_finite() and x.rad() < 1e-18 for x in calculated.values()
                    ):
                        break
            else:
                raise ArithmeticError("Area moment precision unresolved")
            area_error += float(jac) * float(calculated[(0, 0)].rad())
            approx = {ij: 0.0 for ij in indices}
            for lo, hi, spans in domain:
                for s, t in [
                    (Q(2, 7), Q(1, 11)),
                    (Q(5, 13), Q(3, 17)),
                    (Q(9, 11), Q(5, 7)),
                ]:
                    a = kernel["rational_root"](t)
                    if not lo < a < hi:
                        continue
                    u = (1 - t) * s

                    def side(branch):
                        for root, label in kernel["section"](branch[0], t):
                            if label == branch:
                                return root
                        raise ValueError("Lost branch before a projection event")

                    probe = kernel["rational_root"](u)
                    lit = any(side(l) < probe < side(r) for l, r in spans)
                    assert lit == (not any(blocked(leg, u, t) for leg in legs))
                    tests += 1
                # Independent quadrature of the moment on each extracted branch.
                z, w = map(float, (kernel["root_value"](lo), kernel["root_value"](hi)))
                if w == z:
                    continue
                for l, r in spans:
                    with mp.workdps(55):
                        for ij in indices:
                            k, h = ij

                            def fn(v):
                                v = mp.mpf(v)
                                return float(
                                    v**h
                                    * (
                                        numeric_x(r, v) ** (k + 1)
                                        - numeric_x(l, v) ** (k + 1)
                                    )
                                    / (k + 1)
                                )

                            approx[ij] += quad(fn, z, w, epsabs=1e-11, epsrel=1e-10)[0]
            dev = max(abs(approx[ij] - float(calculated[ij])) for ij in indices)
            assert dev < 5e-9, (name, row["source"], dst["id"], dev)
            largest = max(largest, dev)
            covered += float(jac) * float(calculated[(0, 0)])
    mc = row.get("reference")
    if mc:
        prob = covered / mc["sheetArea"]
        assert -1e-14 <= prob <= 1 + 1e-14
        expected = mc["samples"] * prob
        sigma = math.sqrt(max(0, expected * (1 - prob)))
        assert abs(expected - mc["hits"]) <= 7 * sigma + 2, (
            name,
            row["source"],
            dst["id"],
            covered,
            mc,
        )
    return {
        "source": row["source"],
        "receiver": dst["id"],
        "normal": dst["n"],
        "finiteArea": covered,
        "sumOfMomentRadiiTimesJacobian": area_error,
        "independentFullSheet": mc,
        "triangles": cells,
        "bands": bands,
        "visibleIntervals": active,
        "classificationChecks": checks,
        "additionalPointChecks": tests,
        "maxMomentDifference": largest,
    }


def main():
    data = json.loads(Path(sys.argv[1]).read_text())
    studies = []
    for record in data:
        jobs = [
            (record["name"], dst, row, record["solids"])
            for dst in record["receivers"]
            for row in dst["rows"]
            if row.get("curvedCells")
        ]
        if len(sys.argv) > 2 and record["name"] not in sys.argv[2:]:
            continue
        with ProcessPoolExecutor(max_workers=min(6, os.cpu_count() or 1)) as pool:
            measured = list(pool.map(test_pair, jobs))
        studies.append(
            {
                "name": record["name"],
                "sceneHash": record["sceneHash"],
                "measurements": measured,
            }
        )
    print(
        json.dumps(
            {
                "scope": "Finite physical aperture moments for the supplied lamp at fixed receivers. The coupled field remains open.",
                "studies": studies,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
