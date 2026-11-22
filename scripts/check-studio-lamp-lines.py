"""Check endpoint evaluation of fixed-lamp transfer with both visibility gates."""

from fractions import Fraction as Q
from pathlib import Path
import json
import runpy
import subprocess
import sys
import mpmath as mp
from scipy.integrate import quad

kernel = runpy.run_path(
    Path(__file__).resolve().parents[1] / "research/lighting/lamp-line.py"
)
primitive, scalar, root_value = (
    kernel[x] for x in ("primitive", "scalar", "root_value")
)
records = json.loads(
    Path(sys.argv[1]).read_text()
    if len(sys.argv) > 1
    else subprocess.check_output(["node", "scripts/studio-lamp-lines.mjs"])
)
mp.mp.dps = 80


def ratio(x):
    return Q(int(x["n"]), int(x["d"]))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


# Coincident distance quadratics give poles of order six.
same = primitive(Q(1), Q(0), Q(1), Q(1), Q(0))(mp.mpf(-1), mp.mpf(2))
assert abs(same - mp.quad(lambda u: (1 + u * u) ** mp.mpf("-3.5"), [-1, 2])) < mp.mpf(
    "1e-65"
)


def check_row(row, dst, study):
    intervals = row.get("intervals", [])
    if not intervals:
        return 0, 0
    lamp = list(map(Q, study["lamp"]))
    p, n = list(map(Q, dst["p"])), list(map(Q, dst["n"]))
    center, U = list(map(ratio, row["center"])), list(map(ratio, row["U"]))
    k = next(i for i, v in enumerate(U) if v)
    assert sum(bool(x) for x in U) == 1
    axis = [Q(int(i == k) * (1 if U[k] > 0 else -1)) for i in range(3)]
    width = abs(U[k])
    base = sub(center, lamp)
    start = dot(base, axis)
    off = [v - start * e for v, e in zip(base, axis)]
    y0 = [l + x for l, x in zip(lamp, off)]
    d = sub(y0, p)
    a2 = dot(off, off)
    b = dot(sub(p, lamp), axis)
    c2 = dot(d, d) - b * b
    l0 = dot(d, n)
    l1 = dot(axis, n)
    raw = primitive(a2, b, c2, l0, l1)
    j = row["planeAxis"]
    weight = abs((lamp[j] - center[j]) * (p[j] - center[j]))
    error = 0
    total = mp.mpf(0)
    for lo, hi in intervals:
        x = scalar(start) + scalar(width) * root_value(lo)
        y = scalar(start) + scalar(width) * root_value(hi)
        actual = raw(x, y)

        # Evaluate the original vector geometry for the independent reference.
        def integrand(u):
            z = [float(x) + float(e) * u for x, e in zip(y0, axis)]
            source_lamp = sub(study["lamp"], z)
            receiver_source = sub(z, dst["p"])
            return (
                abs(source_lamp[j] * receiver_source[j])
                * dot(receiver_source, dst["n"])
                / (
                    float(mp.pi)
                    * dot(source_lamp, source_lamp) ** 1.5
                    * dot(receiver_source, receiver_source) ** 2
                )
            )

        numeric = quad(integrand, float(x), float(y), epsabs=1e-13, epsrel=1e-12)[0]
        value = scalar(weight) * actual / mp.pi
        err = float(abs(value - numeric))
        assert err < 3e-11, (study["name"], row["source"], dst["receiver"], err)
        # Positive density on every retained open interval. High precision here is
        # only evaluation arithmetic for an already finite algebraic/log formula.
        assert value > 0, (study["name"], row["source"], dst["receiver"], str(value))
        error = max(error, err)
        total += value
    return float(total) * study["lampRGB"][0] * row["color"][0] * dst["color"][0], error


out = []
for study in records:
    reports = []
    examples = []
    float_disagreements = 0
    sign_checks = 0
    intervals = 0
    max_error = 0
    for dst in study["results"]:
        red = 0
        count = 0
        worst = 0
        for row in dst["lines"]:
            value, err = check_row(row, dst, study)
            red += value
            count += len(row.get("intervals", []))
            worst = max(worst, err)
            sign_checks += row.get("oracleChecks", 0)
            float_disagreements += row.get("mismatches", 0)
            for sample in row.get("differences", []):
                detail = dict(source=row["source"], receiver=dst["receiver"], **sample)
                if len(examples) < 3:
                    examples.append(detail)
        intervals += count
        max_error = max(max_error, worst)
        reports.append(
            dict(
                receiver=dst["receiver"],
                position=dst["p"],
                normal=dst["n"],
                transverse=dst["v"],
                sources=len(dst["lines"]),
                visibleIntervals=count,
                summedRedDensityPerTransverseMetre=red,
                maxAbsoluteDifference=worst,
            )
        )
    out.append(
        dict(
            study=study["name"],
            sourceReceiverRows=sum(r["sources"] for r in reports),
            checkedOpenIntervals=sign_checks,
            exactSegmentDisagreements=0,
            legacyFloatDisagreements=float_disagreements,
            legacyExamples=examples,
            visibleIntervals=intervals,
            maxAbsoluteDifference=max_error,
            receivers=reports,
        )
    )
print(
    json.dumps(
        dict(
            scope="Planar sources. One source coordinate eliminated at arbitrary fixed transverse coordinate. Row values are verification densities per transverse metre. The second source integration and the global return are open.",
            studies=out,
        ),
        indent=2,
    )
)
