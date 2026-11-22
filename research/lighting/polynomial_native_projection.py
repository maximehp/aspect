"""An exact whole ordinary-wall crop in the two-pole cavity with a patterned matte paper."""

from dataclasses import dataclass
from fractions import Fraction as Fr
from math import pi

import numpy as np
from flint import arb, ctx

from .ordinary_bulb_wall_patch import solid
from .planar_gap_exchange import area2, sides
from .projected_polygon_exchange import slope_moments
from .quadratic_polygon_exchange import affine, rational, whole_projection
from .shadowed_matte_port import cut
from .weighted_native_gram import chart


def local(point, frame):
    c, s = frame
    return tuple((u - v) / t for u, v, t in zip(point, c, s))


def exact_polynomial_area(func, poly, frame):
    if not poly:
        return rational(0)
    verts = tuple(local(p, frame) for p in poly)
    flux = func.integral(0)
    total = 0
    for a, b in sides(verts):
        if b[1] == a[1]:
            continue
        x, y = (affine((u, v - u, 0)) for u, v in zip(a, b))
        edge = flux.compose(x, y)
        total += rational(b[1] - a[1]) * sum(
            c / (k[0] + 1) for k, c in edge.to_dict().items()
        )
    return total * rational(frame[1][0] * frame[1][1])


def polynomial_area(func,poly,frame):
    return float(exact_polynomial_area(func,poly,frame))


def evaluated_pole(functions, poly, frame, w, h):
    """Act with the original K_w on each physical polynomial at its authored degree."""
    o, s = frame
    slope = tuple(tuple((v - z) / h for v, z in zip(p, w)) for p in poly)
    x = affine(((w[0] - o[0]) / s[0], h / s[0], 0))
    y = affine(((w[1] - o[1]) / s[1], 0, h / s[1]))
    with ctx.workprec(max(ctx.prec, 288)):
        m = slope_moments(slope)
        return [
            float(
                sum(arb(c) * m(*k) for k, c in f.compose(x, y).to_dict().items())
                / arb.pi()
            )
            for f in functions
        ]


@dataclass(frozen=True)
class Material:
    poles: tuple
    h: object
    normalizer: object
    gain: object

    def array(self):
        return np.array([float(self.gain)])

    def value(self, frame, p):
        value = self.gain / self.normalizer
        for o in self.poles:
            value *= (self.h**2 + sum((x - y) ** 2 for x, y in zip(p, o))) ** 2
        return float(value)


@dataclass(frozen=True)
class Surface:
    poly: tuple
    active: tuple
    frame: tuple
    poles: tuple
    h: object
    normalizer: object
    fields: tuple
    table: np.ndarray

    @classmethod
    def compile(cls, region, poly, active):
        frame = chart(poly)
        poles = tuple(c.o for c in region.pair.coatings)
        h = region.pair.coatings[0].geom.gap
        normalizer = 1
        qs = []
        for pole in poles:
            dx, dy = (v - z for v, z in zip(frame[0], pole))
            x = affine((dx, frame[1][0], 0))
            y = affine((dy, 0, frame[1][1]))
            qs.append((x * x + y * y + rational(h * h)) ** 2)
            normalizer *= (
                max(h * h + sum((v - z) ** 2 for v, z in zip(p, pole)) for p in poly)
                ** 2
            )
        # The first two field polynomials carry one additional common factor 1/pi.
        fields = tuple(f * rational(h * h / normalizer) for f in reversed(qs)) + (
            qs[0] * qs[1] / rational(normalizer),
        )
        G = np.zeros((3, 3))
        for j, w in enumerate(poles):
            vals = evaluated_pole(fields[: j + 1], poly, frame, w, h)
            for i, v in enumerate(vals):
                G[i, j] = G[j, i] = v / pi
            G[j, 2] = G[2, j] = polynomial_area(fields[j], active, frame) / pi
        G[2, 2] = polynomial_area(fields[2], active, frame)
        return cls(poly, active, frame, poles, h, normalizer, fields, G[None, :, :])

    def material(self, gain):
        if not 0 <= gain <= 1:
            raise ValueError("The physical matte gain must lie in the unit interval")
        return Material(self.poles, self.h, self.normalizer, gain)

    def wall_read(self, w):
        full = evaluated_pole(self.fields[:2], self.poly, self.frame, w, self.h)
        third = evaluated_pole(self.fields[2:], self.active, self.frame, w, self.h)[0]
        return np.array([[full[0] / pi, full[1] / pi, third]])

    def projection(self, box):
        p, a = cut(self.poly, box), cut(self.active, box)
        return np.array(
            [
                [
                    polynomial_area(f, dom, self.frame) / k
                    for f, dom, k in zip(self.fields, (p, p, a), (pi, pi, 1))
                ]
            ]
        ), float(area2(p) / 2)

    def wall_crop(self, poly, *, oracle=False):
        from .quadratic_polygon_exchange import reference

        result = []
        count = 0
        groups = (
            ((self.poly, self.fields),)
            if self.poly == self.active
            else ((self.poly, self.fields[:2]), (self.active, self.fields[2:]))
        )
        for dom, fields in groups:
            coeff = [f.to_dict() for f in fields]
            keys = tuple(sorted(set().union(*coeff)))
            if oracle:
                moments = reference(dom, poly, self.h, self.frame, keys)
            else:
                moments, n = whole_projection(dom, poly, self.h, self.frame, keys)
                count += n
            for c in coeff:
                result.append(
                    sum(float(c.get(k, 0)) * m for k, m in zip(keys, moments))
                )
        return np.array([result]) / np.array([pi, pi, 1]), count


def independent_gram(surface):
    """Independent integration of the original Lambertian albedo times the two native kernels."""
    from itertools import pairwise

    from scipy.special import roots_legendre

    from .rectangle_lamp_program import rectangle

    rule, w = roots_legendre(56)
    u, v = np.meshgrid((rule + 1) / 2, (rule + 1) / 2, indexing="ij")
    weights = np.outer(w, w) * (1 - u) / 4
    cells = [surface.poly]
    if surface.active != surface.poly:
        # Split only the independent area check at the material support and near the two poles.
        knots = []
        for i, axis in enumerate(zip(*surface.poly)):
            l, h = min(axis), max(axis)
            poles = [
                c[i] + k * surface.h for c in surface.poles for k in (-2, -1, 0, 1, 2)
            ]
            knots.append(
                sorted(
                    {
                        l,
                        h,
                        *(
                            x
                            for x in [*(z[i] for z in surface.active), *poles]
                            if l < x < h
                        ),
                    }
                )
            )
        cells = [
            rectangle((x, y)) for x in pairwise(knots[0]) for y in pairwise(knots[1])
        ]
    G = np.zeros((3, 3))
    h = float(surface.h)
    bounds = np.array(chart(surface.active), float)
    for cell in cells:
        pts = np.asarray(cell, float)
        for b, c in pairwise(pts[1:]):
            d, e = b - pts[0], c - pts[0]
            xy = pts[0] + u[:, :, None] * d + ((1 - u) * v)[:, :, None] * e
            qa, qb = (
                h * h + np.sum((xy - np.array(o, float)) ** 2, axis=2)
                for o in surface.poles
            )
            gain = (qa * qb) ** 2 / float(surface.normalizer)
            active = (
                np.ones_like(qa)
                if surface.poly == surface.active
                else np.all(abs(xy - bounds[0]) < bounds[1], axis=2)
            )
            g = np.array([h * h / (pi * qa**2), h * h / (pi * qb**2), active])
            G += np.einsum("aij,bij,ij->ab", g, g, gain * weights) * np.linalg.det(
                [d, e]
            )
    return G


def verify():
    import resource
    from statistics import median

    import mpmath as mp

    from .curved_shadow_sources import fixture
    from .native_angular_strength import timed
    from .patterned_native_material import Installed, Paper
    from .radial_hidden_paper import mids
    from .rectangle_lamp_program import rectangle

    with mp.workdps(55), ctx.workprec(290):
        (_, _, r, f, mount), fixture_ms = timed(fixture)
        # Prepare the paper's entire response before using the installed face geometry.
        P, pms = timed(Surface.compile, r, rectangle(f.old.old.box), rectangle(r.R))
        old = P.material(Fr(".83"))
        paper, eq = timed(Paper.freeze, f, P, old)
        N, nms = timed(Surface.compile, r, mount.poly, mount.poly)
        physical = [independent_gram(face) for face in (P, N)]
        for face, g in zip((P, N), physical):
            assert np.allclose(g, face.table[0], rtol=3e-12, atol=0), g / face.table[0]
        new = N.material(Fr(".73"))
        net, ins = timed(Installed.prepare, mount, paper, N, new)
        c = r.pair.coatings[1]

        def wall(u, v):
            return tuple(
                z + c.d * (Fr(u) * i + Fr(v) * j) for z, i, j in zip(c.o, c.u, c.v)
            )

        # The camera region lies wholly inside the true native macro patch.
        rec = tuple(
            wall(u, v)
            for u, v in (
                ("-.6", "-.8"),
                (".6", "-.67"),
                (".3", "-.15"),
                ("-.4", "-.24"),
            )
        )
        assert all(c.label(w) == "ordinary" and c.bulb.lit(w) for w in rec)
        assert max(p[1] for p in rec) < min(p[1] for p in (*P.poly, *N.poly))
        (pvec, pcount), pc = timed(P.wall_crop, rec)
        (nvec, ncount), nc = timed(N.wall_crop, rec)
        p_ref, _ = P.wall_crop(rec, oracle=True)
        n_ref, _ = N.wall_crop(rec, oracle=True)
        for got, ref in ((pvec, p_ref), (nvec, n_ref)):
            assert np.allclose(got, ref, rtol=3e-9, atol=0), (got, ref, got / ref)
        evec, count = whole_projection(N.poly, rec, N.h, N.frame, ((0, 0),))
        omega = float(solid(rec, c.bulb.position, r.H))
        print(
            "geometry/weighted paper/weighted mount/native & mount equilibrium ms",
            fixture_ms,
            pms,
            nms,
            eq,
            ins,
            flush=True,
        )
        print(
            "crop area, P/N/emission active vertex regions; P/N preparation ms",
            float(area2(rec) / 2),
            pcount,
            ncount,
            count,
            pc,
            nc,
            flush=True,
        )
        print(
            "original field terms and coefficients, crop rows",
            [(len(p.to_dict()), int(p.total_degree())) for p in P.fields],
            pvec,
            nvec,
        )
        q = mids(r.R)
        w = wall("0", "-.5")
        reader, read_time = timed(lambda: (P.wall_read(w), N.wall_read(w)))
        assert all(np.all(r > 0) for r in reader)
        ncenter = tuple(sum(row) / 3 for row in zip(*N.poly))

        def camera(state):
            values = state.installed
            return f.old.rw * (
                (state.rates[0] + state.rates[1]) * omega
                + state.emission * evec[0]
                + (values.paper.albedo.array() @ pvec + values.albedo.array() @ nvec)
                @ state.T
            )

        for rates, e, gain in (
            ((30.0, 9.0), 0.0, Fr(".73")),
            ((5.0, 2.0), 0.015, Fr(".32")),
            ((30.0, 0.0), 0.01, Fr(".91")),
        ):
            net = Installed.prepare(mount, paper, N, N.material(gain))
            state = net.settle(rates, e)
            direct = f.old.rw * r.actions @ rates
            direct[2] -= f.old.rw * r.C * (mount.removed @ rates)
            sing = np.linalg.solve(
                np.eye(3)
                - f.alpha[:, None]
                * (float(old.gain) * physical[0] + float(gain) * physical[1]),
                direct + f.alpha * e * mount.v,
            )
            assert np.allclose(state.T, sing, rtol=3e-13, atol=0)
            result = camera(state)
            ref = f.old.rw * (
                (rates[0] + rates[1]) * omega
                + e * evec[0]
                + (float(old.gain) * p_ref[0] + float(gain) * n_ref[0]) @ sing
            )
            assert np.isclose(result, ref, rtol=1e-13)
            indirect = f.old.rw * (
                e * evec[0]
                + (float(old.gain) * pvec[0] + float(gain) * nvec[0]) @ state.T
            )
            print(
                "rates/emission, P and N red, ordinary crop total/indirect",
                rates,
                e,
                state.point(q),
                state.point(ncenter),
                result,
                indirect,
                flush=True,
            )
        print(
            "point material paper o1, R, far corner",
            *[old.value(P.frame, p) for p in (P.poles[0], q, P.poly[-1])],
        )
        print(
            "fresh ordinary point endpoint ms, repeat cached ordinary crop ms, RSS",
            read_time,
            median(timed(camera, state)[1] for _ in range(101)),
            resource.getrusage(0).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
