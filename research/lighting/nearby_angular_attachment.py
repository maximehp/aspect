"""A near-wall opening preserves the old return while a later angular aperture couples strongly."""

from fractions import Fraction as Fr
from math import atan, pi, sqrt
from statistics import median

import numpy as np

from .conditional_paper_returns import Conditional, attach, cone_rectangle
from .independent_polynomial_reflector import Frozen
from .planar_gap_exchange import area2
from .polynomial_native_projection import polynomial_area
from .quadratic_polygon_exchange import reference
from .radial_hidden_paper import box, mids
from .rectangle_lamp_program import rectangle


def reference_cone(rect, p, h):
    from scipy.integrate import quad

    a, b, c, d = (float(t - v) for axis, v in zip(rect, p) for t in axis)
    h = float(h)
    R = 3 * h
    l, r = max(c, -R), min(d, R)
    if l >= r:
        return 0.0

    def row(y):
        A = h * h + y * y
        t = sqrt(max(0, R * R - y * y))

        def primitive(x):
            return (
                h * h * (x / (A * (A + x * x)) + atan(x / sqrt(A)) / A**1.5) / (2 * pi)
            )

        return (
            primitive(min(b, t)) - primitive(max(a, -t))
            if max(a, -t) < min(b, t)
            else 0.0
        )

    split = [
        v
        for x in (a, b)
        if abs(x) < R
        for v in (-sqrt(R * R - x * x), sqrt(R * R - x * x))
        if l < v < r
    ]
    return quad(row, l, r, points=split, epsabs=3e-15, epsrel=2e-12)[0]


def verify():
    import resource

    import mpmath as mp
    from flint import ctx

    from .curved_shadow_sources import fixture_geometry
    from .native_angular_strength import timed
    from .ordinary_bulb_wall_patch import solid

    with ctx.workprec(320), mp.workdps(65):
        S, _, r, N = fixture_geometry()
        near = box(("-.235", "-.217"), (".918", ".936"))
        oldslot = box(("1.62", "1.87"), (".12", ".32"))
        oldlaw = Conditional.compile(r, S, oldslot)
        law, native_ms = timed(Conditional.compile, r, S, near)
        assert (
            np.array_equal(law.frozen.paper.G, oldlaw.frozen.paper.G)
            and law.coeff == oldlaw.coeff
        )
        f = law.frozen
        h = f.cert.h
        for p in (
            (Fr("-.226"), Fr(".963")),
            (Fr("-.226"), Fr("1.049")),
            (Fr("-.115"), Fr(".963")),
            (Fr("-.106"), Fr(".963")),
            (Fr("-.226"), Fr("1.20")),
            mids(f.cert.P),
        ):
            value = cone_rectangle(near, p, h)
            assert np.isclose(value, reference_cone(near, p, h), rtol=2e-11, atol=3e-16)
        mount = f.install(N)
        old, freeze = timed(Frozen.publish, law, mount, 0.73)

        def poly(seq):
            return tuple(tuple(map(Fr, p)) for p in seq)

        triangle = poly((("-.234", ".920"), ("-.218", ".923"), ("-.227", ".935")))
        broad = poly(
            (("-.234", ".920"), ("-.220", ".919"), ("-.218", ".933"), ("-.233", ".935"))
        )
        sharp = rectangle(box(("-.234", "-.218"), (".9605", ".9765")))
        smooth = poly((("-.238", ".961"), ("-.211", ".965"), ("-.227", ".982")))
        viewbox = box(("-.232", "-.222"), (".921", ".933"))
        macro = rectangle(box((".983", ".998"), (".516", ".531")))
        probe = (Fr("-.226"), Fr(".968"))
        distant = (Fr(".48"), Fr("2.34"))
        mattep = tuple(sum(v) / len(N) for v in zip(*N))
        print(
            "near native preparation and old publication ms, removed cone mass at hidden probe",
            native_ms,
            freeze,
            cone_rectangle(near, probe, h),
        )
        for shape, E, taper in (
            (triangle, sharp, False),
            (broad, sharp, False),
            (broad, smooth, True),
        ):
            port, prep = timed(
                attach, old, shape, E, Fr(1), taper=taper, localized=True
            )
            assert port.old.response is old.response and port.capacity == 0
            # No direct native-to-first-matte lobe. Positive interaction through the old wall remains.
            expected = f.rp * np.array(
                [
                    polynomial_area(g * port.paper.aperture.paint, E, f.paper.frame) / u
                    for g, u in zip(f.paper.fields, (1, pi, 1))
                ]
            )
            assert np.allclose(expected, port.cross, rtol=3e-13, atol=0)
            G = np.block(
                [
                    [old.G, expected[:, None]],
                    [expected[None, :], np.array([[port.direct]])],
                ]
            )
            clip = port.project(viewbox)
            ret = 0
            for gain, rates, e, lamp in (
                (0.80, (30.0, 9.0, 0.0), 0.0, 0.0),
                (0.37, (5.0, 0.0, 12.0), 0.003, 0.0),
                (0.8, (0.0, 0.0, 0.0), 0.0, 30.0),
            ):
                s = port.settle(rates, e, lamp, gain)
                black = port.settle(rates, e, lamp, 0.0)
                d = f.actions @ rates
                d[2] = (
                    f.rw
                    * f.region.C
                    * (f.source_areas[1] - mount.omega)
                    * (rates[0] + rates[2])
                )
                direct = gain * float(port.b) * port.omega * (rates[0] + lamp)
                alpha = gain * float(port.a * area2(shape) / 2)
                A = np.r_[f.alpha, alpha]
                fresh = np.linalg.solve(
                    np.eye(4) - A[:, None] * G,
                    np.r_[d, direct] + e * A * np.r_[mount.face.v, 0.0],
                )
                assert np.allclose(
                    fresh, np.r_[s.T, s.new_coefficient], rtol=4e-14, atol=0
                )
                assert s.point(mattep) > black.point(mattep) and s.point(
                    distant
                ) > black.point(distant)
                assert s.point(probe) > black.point(probe)
                if lamp:
                    ret = alpha * port.feedback
                    assert np.isclose(1 - direct / s.new_coefficient, ret, rtol=1e-12)
                if rates[0] != 30:
                    continue
                normal = mids(viewbox)
                print(
                    "near shape / taper, postselection ms, aperture area, feedback fraction, hidden point before/after, old matte increment, wall/new clip",
                    len(shape),
                    taper,
                    prep,
                    float(area2(shape) / 2),
                    alpha * port.feedback,
                    black.point(probe),
                    s.point(probe),
                    s.point(mattep) - black.point(mattep),
                    s.wall(normal, normal),
                    s.projected_new(clip),
                    flush=True,
                )
                crop, cost = timed(s.ordinary_crop, macro)
                # Independent ordinary sensor row in source coordinates, including all returns.
                p, _ = f.paper.camera(macro, True)
                n, v = mount.face.camera(macro, True)
                ext = 0.0
                for domain, func in port.paper.pieces:
                    keys = tuple(func.to_dict())
                    ext += sum(
                        float(a) * b
                        for a, b in zip(
                            func.to_dict().values(),
                            reference(domain, macro, h, f.paper.frame, keys),
                        )
                    )
                bulb = r.pair.coatings[1].bulb.position
                wanted = f.rw * (
                    (rates[0] + rates[1]) * float(solid(macro, bulb, r.H))
                    + (f.rp * p + s.gain * n) @ s.T
                    + e * v
                    + f.rp * s.new_coefficient * ext
                )
                assert np.isclose(crop, wanted, rtol=4e-13, atol=0)
                print(
                    "complete macro crop/fresh time, cached relight and new clip ms",
                    crop,
                    cost,
                    median(
                        timed(port.settle, rates, e, lamp, gain)[1] for _ in range(51)
                    ),
                    median(timed(s.projected_new, clip)[1] for _ in range(51)),
                    flush=True,
                )
            assert ret > 1e-5
        print("peak process RSS", resource.getrusage(0).ru_maxrss)


if __name__ == "__main__":
    verify()
