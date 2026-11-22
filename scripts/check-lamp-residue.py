"""Test the fixed-source residue on the actual physical lamp apertures."""

import argparse, json, runpy
from pathlib import Path
from fractions import Fraction as Q
import mpmath as mp

base = Path(__file__).resolve().parents[1]
law = runpy.run_path(base / "research/lighting/lamp-residue.py")


def real(x):
    x = Q(x)
    return mp.mpf(x.numerator) / x.denominator


def run(study):
    rows = []
    coaxial = 0
    lamp = list(map(Q, study["lamp"]))
    for receiver in study["receivers"]:
        eye = list(map(Q, receiver["p"]))
        n = list(map(Q, receiver["n"]))
        for row in receiver["rows"]:
            cells = [
                *(dict(poly=p) for p in row.get("cells", [])),
                *row.get("curvedCells", []),
            ]
            if not cells:
                continue
            axis = row["normalAxis"]
            P = cells[0]["poly"][0]
            level = Q(int(P[axis]), int(P[3]))
            h = lamp[axis] - level
            k = eye[axis] - level
            assert h * k > 0
            i = (axis + 1) % 3
            j = (axis + 2) % 3
            dx, dy = eye[i] - lamp[i], eye[j] - lamp[j]
            s2 = dx * dx + dy * dy
            if not s2:
                coaxial += 1
                continue
            H, K = h * h / s2, k * k / s2
            disc, t = law["branch_data"](H, K)
            # The square-free cubic (z-1) U(z) has three distinct finite
            # roots, with the fourth branch point at infinity.
            assert disc > 0 and K > 0 and H > 0
            ex = n[i] * dx + n[j] * dy
            ey = -n[i] * dy + n[j] * dx
            alpha = (real(ex) - 1j * real(ey)) / 2
            beta = mp.conj(alpha)
            gamma = -real(ex + k * n[axis])
            # Only a local derivative is tested; its gauge and analytic
            # continuation are independent of the physical amplitude claim.
            z = mp.mpc("0.37", "0.52")
            eta = mp.conj(z)
            f = (alpha * z + beta * eta + gamma) / (
                (z * eta + real(H)) ** mp.mpf("1.5")
                * ((z - 1) * (eta - 1) + real(K)) ** 2
            )
            val = mp.diff(
                lambda q: law["primitive"](z, q, real(H), real(K), alpha, beta, gamma),
                eta,
            )
            assert abs(val - f) < mp.mpf("1e-60") * max(1, abs(f))
            assert beta or gamma
            lam = (1 + real(t) / mp.sqrt(real(disc))) / 2
            rows.append(
                dict(
                    source=row["source"],
                    receiver=receiver["id"],
                    p=receiver["p"],
                    hasNativeCandidate=bool(row.get("curvedCells")),
                    modulus=float(lam),
                    logResidue="nonzero as rational function of z",
                )
            )
    return dict(
        study=study["name"],
        sceneHash=study["sceneHash"],
        noncoaxial=len(rows),
        coaxial=coaxial,
        rows=rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("apertures", type=Path)
    a = p.parse_args()
    law["verify_identity"]()
    with mp.workdps(85):
        results = [run(d) for d in json.loads(a.apertures.read_text())]
    print(json.dumps(results, indent=2, allow_nan=False))
