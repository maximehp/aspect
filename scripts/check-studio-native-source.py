"""Independent verification of the actual lamp on natural curved source charts."""

import json
import math
import runpy
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.integrate import quad

root = Path(__file__).resolve().parents[1]
native = runpy.run_path(root / "research/lighting/native-source.py")
D = native["domain"]
spatial_check = runpy.run_path(root / "scripts/native-source-reference.py")["check"]


def physical_reference(law, *, pair=False):
    """Integrate the original physical density in the physical source chart."""
    bands, num, den = law

    def dense(p):
        a = np.zeros(tuple(k + 1 for k in p.degrees()))
        for (i, j), x in p.to_dict().items():
            a[i, j] = float(x)
        return a

    coeff = list(map(dense, [num, *den]))
    total = 0.0
    for low, high, spans in bands:
        v, w = [float(D["root_value"](r)) for r in (low, high)]
        if v == w:
            continue
        for left, right in spans:

            def line(t):
                import mpmath as mp

                with mp.workdps(65):
                    l, r = [
                        float(D["branch_value"](b, mp.mpf(t))) for b in (left, right)
                    ]
                N, A, B, G = [np.polynomial.polynomial.polyval(t, p.T) for p in coeff]

                def value(s):
                    n, a, b, g = [
                        np.polynomial.polynomial.polyval(s, p) for p in (N, A, B, G)
                    ]
                    return n / (
                        a ** (2 if pair else 1.5)
                        * b
                        * b
                        * math.sqrt(g)
                        * math.pi ** (2 if pair else 1)
                    )

                return quad(value, l, r, epsabs=1e-17, epsrel=2e-10)[0]

            total += quad(line, v, w, epsabs=1e-16, epsrel=3e-9)[0]
    return total


def check(data):
    study, dst, row, body, lamp, I = data
    results = []
    total = arb(0)
    analytic_total = arb(0)
    gain = max(x * y * z for x, y, z in zip(I, dst["color"], body["albedo"]))
    for chart in native["charts"](body):
        law = native["chart_law"](chart, lamp, dst["p"], dst["n"], row["cones"])
        if not law:
            continue
        f = native["series"](law, chart, body, lamp, dst["p"])
        x = physical_reference(law)
        with ctx.workprec(512):
            area = spatial_check(law, native, arb("1e-15"))
            assert area.lower() - 1e-15 <= x <= area.upper() + 1e-15, (
                chart[0],
                area,
                x,
            )
            total += area
        for bits in (512, 1024, 2048, 4096):
            try:
                with ctx.workprec(bits):
                    for degree in (2, 4, 6, 8, 10, 14, 18, 24, 32):
                        spectral = native["stieltjes_bounds"](law, f, degree)
                        if spectral.rad() * gain < arb("2e-9") + abs(
                            spectral
                        ) * gain * arb("1e-5"):
                            break
                    else:
                        raise ArithmeticError("Native lamp interval still too broad")
                    assert spectral.overlaps(area), (chart[0], spectral, area)
                    analytic_total += spectral
                break
            except (ArithmeticError, ZeroDivisionError):
                if bits == 4096:
                    raise

        results.append(
            dict(
                feature=chart[0],
                unitReference=x,
                seriesRatio=float(f[-1]),
                directedAreaRadius=float(area.rad()),
                spectralRadius=float(spectral.rad()),
                momentPairs=degree,
                precision=bits,
                activeBands=sum(bool(s) for _, _, s in law[0]),
            )
        )
    unit = sum(y["unitReference"] for y in results)
    with ctx.workprec(160):

        def report(v):
            rgb = [
                v * arb(x) * arb(y) * arb(z)
                for x, y, z in zip(I, dst["color"], body["albedo"])
            ]
            return [
                [0.0, 0.0]
                if x.is_zero()
                else [
                    max(0.0, math.nextafter(float(x.lower()), -math.inf)),
                    math.nextafter(float(x.upper()), math.inf),
                ]
                for x in rgb
            ]

        directed = report(total)
        analytic = report(analytic_total)
    return dict(
        directedAreaRGB=directed,
        spectralRGB=analytic,
        source=row["source"],
        receiver=dst["id"],
        position=dst["p"],
        normal=dst["n"],
        numericalFirstReturn=[
            unit * x * y * z for x, y, z in zip(I, dst["color"], body["albedo"])
        ],
        charts=results,
    )


def main():
    studies = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for d in json.loads(Path(sys.argv[1]).read_text()):
            jobs = [
                (d["name"], r, x, b, d["lamp"], d["intensity"])
                for r in d["receivers"]
                for x, b in zip(r["rows"], d["sources"])
                if x["status"] == "natural charts"
            ]
            results = list(pool.map(check, jobs))
            print(d["name"], len(results), file=sys.stderr, flush=True)
            studies.append(
                dict(name=d["name"], sceneHash=d["sceneHash"], values=results)
            )
    print(
        json.dumps(
            dict(
                scope="Actual curved-source fixed-lamp return from conic endpoint moments and spectral bounds. Two independent spatial area checks. Fixed receivers and direct forcing only.",
                studies=studies,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
