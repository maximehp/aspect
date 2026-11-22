"""Test native two-ended physical coupling through other native bodies."""

import json, runpy, argparse, math
from pathlib import Path
from fractions import Fraction as Q
from flint import arb, ctx
import numpy as np

base = Path(__file__).resolve().parents[1]
f = runpy.run_path(base / "scripts/check-native-visibility.py")
s = f["s"]
g = s["geo"]
D = s["domain"]
periods = runpy.run_path(base / "research/lighting/algebraic-aperture-moments.py")


def verify(data, record):
    case = next(c for c in data["cases"] if c["source"] == record["source"])
    a, b = (
        next(p for p in case["ports"] if p["p"] == record[k] and p["n"] == record[n])
        if n in record
        else next(p for p in case["ports"] if p["p"] == record[k])
        for k, n in [("first", "firstNormal"), ("second", "secondNormal")]
    )
    chart = next(c for c in g["charts"](case["body"]) if list(c[0]) == record["signs"])
    law = g["chart_law"](
        chart, a["p"], b["p"], b["n"], a["cones"] + b["cones"], peer_normal=a["n"]
    )
    bounds = g["bounds"](law[0], chart[-2])
    legs = {(i, tuple(e["p"])) for e in (a, b) for i in e["blockers"]}
    shadows = [s["prepare"](data["solids"][i], pos, chart, bounds) for i, pos in legs]
    arr = s["union_arrangement"](law, shadows)
    with ctx.workprec(512):
        T = periods["chart_moments"](s, arr, 2)
        # The positive Dirichlet moment system sees the actual joint domain.
        fun = g["series"](law, chart, case["body"], a["p"], b["p"], pair=True)
        value = None
        for n in [2, 4, 6, 8]:
            value = g["stieltjes_bounds"](
                law,
                fun,
                n,
                moment_table=lambda deg: periods["chart_moments"](s, arr, deg),
            )
            if value.rad() < arb("2e-14") + abs(value) * arb("2e-4"):
                break
        else:
            raise ArithmeticError("Joint kernel width unresolved")
        norm = arb(1)
        for e in (a, b):
            norm *= arb(g["rational"](sum(Q(k) ** 2 for k in e["n"]))).sqrt()
        value /= norm
        low = math.nextafter(float(value.lower()), -math.inf)
        high = math.nextafter(float(value.upper()), math.inf)
    # Independent numerical integral in original Euclidean coordinates.
    # The bound above uses no spatial integration. Here the independently
    # evaluated physical density includes both true cosines and chart area.
    _, Y, W, G, _, _, _, jac = chart
    YW = [*Y, W, *G]
    ders = [(v.derivative(0), v.derivative(1)) for v in [*Y, W]]

    def dens(x, y):
        def at(p):
            return sum(
                float(c) * x ** int(i) * y ** int(j)
                for (i, j), c in p.to_dict().items()
            )

        Y = [at(p) for p in YW]
        w = Y[3]
        p = np.array(Y[:3]) / w
        N = np.array(Y[4:])
        N /= np.linalg.norm(N)
        deriv = np.array([[at(z) for z in row] for row in ders])
        tangent = (deriv[:3] - p[:, None] * deriv[3]) / w
        measure = np.linalg.norm(np.cross(*tangent.T))
        d = measure
        for e in (a, b):
            ray = np.array(list(map(float, e["p"]))) - p
            ne = np.array(list(map(float, e["n"])))
            d *= (
                max(0, N @ ray)
                * max(0, -ne @ ray)
                / (math.pi * np.linalg.norm(ne) * (ray @ ray) ** 2)
            )
        return np.array([1, x, y, d])

    from scipy.integrate import quad_vec

    ref = np.zeros(4)
    for lo, hi, spans in arr[0]:
        l, h = [float(D["root_value"](v)) for v in (lo, hi)]
        for left, right in spans:

            def evaluate(key, y):
                p = periods["univariate"](arr[1][key[0]])
                coeff = [
                    np.polynomial.polynomial.polyval(y, [float(z) for z in v])
                    for v in p
                ]
                roots = sorted(
                    z.real
                    for z in np.polynomial.Polynomial(coeff).roots()
                    if abs(z.imag) < 1e-8 and -1e-11 < z.real < 1 + 1e-11
                )
                return roots[key[1]]

            ref += quad_vec(
                lambda y: quad_vec(
                    lambda x: dens(x, y),
                    evaluate(left, y),
                    evaluate(right, y),
                    epsabs=1e-15,
                )[0],
                l,
                h,
                epsabs=1e-15,
            )[0]
    assert (
        max(abs(np.array([float(T[0][0]), float(T[1][0]), float(T[0][1])]) - ref[:3]))
        < 1e-10
    )
    assert low - 1e-17 <= ref[3] <= high + 1e-17
    return dict(
        record,
        moments=ref[:3].tolist(),
        degree=n,
        unitKernel=[low, high],
        unitReference=ref[3],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("geometry", type=Path)
    p.add_argument("cases", type=Path)
    a = p.parse_args()
    print(
        json.dumps(
            [
                verify(json.loads(a.geometry.read_text()), r)
                for r in json.loads(a.cases.read_text())
            ],
            indent=2,
        )
    )
