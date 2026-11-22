"""Whole-region diffuse projection of a spatial quadratic between parallel physical polygons."""

from fractions import Fraction as Fr
from functools import cache
from itertools import combinations
from math import comb

import numpy as np
from flint import arb, arb_poly, ctx, fmpq, fmpq_mpoly_ctx

from .frozen_radial_endpoints import real
from .planar_gap_exchange import area2, cross, difference
from .projected_polygon_exchange import clip, halfplanes, slope_moments
from .weighted_native_gram import chart

BASIS = ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2))

RING = fmpq_mpoly_ctx.get(("x", "y"))


def rational(x):
    return fmpq(x.numerator, x.denominator)


def affine(terms):
    x, y = RING.gens()
    a, b, c = map(rational, terms)
    return a + b * x + c * y


def corners(poly):
    clean = tuple(p for i, p in enumerate(poly) if p != poly[i - 1])
    clean = tuple(
        p
        for i, p in enumerate(clean)
        if cross(
            difference(p, clean[i - 1]), difference(clean[(i + 1) % len(clean)], p)
        )
    )
    if len(clean) < 3 or any(
        cross(difference(b, a), difference(p, a)) < 0
        for i, a in enumerate(clean)
        for b in (clean[(i + 1) % len(clean)],)
        for p in clean
    ):
        raise ValueError(
            "Expected a convex counterclockwise polygon with positive area"
        )
    return clean


def vertex_domains(source,receiver,h,frame):
    h = Fr(h)
    source, receiver = (
        tuple(tuple(map(Fr, p)) for p in poly) for poly in (source, receiver)
    )
    if h <= 0:
        raise ValueError("The physical plane gap must be positive")
    source, receiver = corners(source), corners(receiver)
    origin, scale = frame or chart(source)

    def local(poly):
        return [tuple((p[k] - origin[k]) / scale[k] for k in range(2)) for p in poly]

    rows = [(n, (b, 0, 0)) for n, b in halfplanes(local(source))]
    rows += [
        (n, (b, -n[0] * h / scale[0], -n[1] * h / scale[1]))
        for n, b in halfplanes(local(receiver))
    ]
    lo, hi = (
        tuple(fn((w[k] - p[k]) / h for w in receiver for p in source) for k in range(2))
        for fn in (min, max)
    )
    box = (lo, (hi[0], lo[1]), hi, (lo[0], hi[1]))
    for left, right in combinations(rows, 2):
        (n, b), (m, c) = left, right
        det = cross(n, m)
        if not det:
            continue
        X = tuple((s * m[1] - t * n[1]) / det for s, t in zip(b, c))
        Y = tuple((t * n[0] - s * m[0]) / det for s, t in zip(b, c))
        poly = box
        for v, rhs in rows:
            row = tuple(t - v[0] * x - v[1] * y for t, x, y in zip(rhs, X, Y))
            if any(row):
                poly = clip(poly, row)
            if len(poly) < 3:
                break
        if len(poly) < 3 or not area2(poly):
            continue
        edges=[]
        for (n,rhs),sign in ((left,1 if det>0 else -1),(right,-1 if det>0 else 1)):
            if n[0]:
                edges.append((tuple(t/n[0] for t in rhs),-n[1]/n[0],sign))
        if edges:
            yield poly,Y,edges


def whole_projection(source, receiver, h, frame=None, basis=BASIS):
    """Integrate the supplied material monomials against the complete ordinary receiver."""
    basis = tuple((int(i), int(j)) for i, j in basis)
    frame=frame or chart(source)
    scale=frame[1]
    count = 0
    with ctx.workprec(max(ctx.prec, 240)):
        total = [arb(0) for _ in basis]
        for poly,Y,edges in vertex_domains(source,receiver,h,frame):
            count += 1
            moment = slope_moments(poly)

            @cache
            def power(L, k):
                return affine(L) ** k

            @cache
            def mixed(B, i, Y, j, moment=moment, power=power):
                polynomial = power(B, i) * power(Y, j)
                return sum(
                    arb(v) * moment(*key) for key, v in polynomial.to_dict().items()
                )

            # The incoming edge contributes its endpoint primitive positively.
            for intercept,slope,sign in edges:
                for pos, (i, j) in enumerate(basis):
                    total[pos] += sum(
                        real(sign * comb(i + 1, k) * slope**k / ((i + 1) * (j + k + 1)))
                        * mixed(intercept, i + 1 - k, Y, j + k + 1)
                        for k in range(i + 2)
                        if k == 0 or slope
                    )
        return np.array(
            [float(v * real(scale[0] * scale[1]) / arb.pi()) for v in total]
        ), count


def project_fields(source,receiver,h,frame,fields):
    """Compose whole polynomial edge primitives before applying the slope integral."""
    x,y=RING.gens()

    @cache
    def primitives(slope):
        return tuple(f.integral(0).compose(x+rational(slope)*y,y).integral(1) for f in fields)

    count=0
    with ctx.workprec(max(ctx.prec,272)):
        total=[arb(0) for _ in fields]
        for poly,Y,edges in vertex_domains(source,receiver,h,frame):
            count+=1
            end=affine(Y)
            sums=[RING.constant(0) for _ in fields]
            for B,slope,sign in edges:
                base=affine(B)
                for i,F in enumerate(primitives(slope)):
                    sums[i]+=sign*F.compose(base,end)
            moments=slope_moments(poly)
            for i,p in enumerate(sums):
                total[i]+=sum(arb(v)*moments(int(j),int(k)) for (j,k),v in p.to_dict().items())
        scale=real(frame[1][0]*frame[1][1])/arb.pi()
        return np.array([float(v*scale) for v in total]),count


def projected_fields(source,receiver,h,frame,fields):
    """Evaluate the exact polynomial flux in guarded real arithmetic, with exponent packing."""
    x,y=RING.gens()
    stride=max(int(p.total_degree()) for p in fields)+3

    @cache
    def primitives(slope):
        rows=[]
        for f in fields:
            raw=f.integral(0).compose(x+rational(slope)*y,y).integral(1)
            groups={}
            for (i,j),v in raw.to_dict().items():
                groups.setdefault(int(i),[]).append((int(j),arb(v)))
            rows.append(groups)
        return rows

    def packed(L):
        return arb_poly([real(L[0]),real(L[1])]+[0]*(stride-2)+[real(L[2])])

    count=0
    with ctx.workprec(max(ctx.prec,272)):
        total=[arb(0) for _ in fields]
        for poly,Y,edges in vertex_domains(source,receiver,h,frame):
            count+=1
            yp=[arb_poly([1])]
            yvar=packed(Y)
            sums=[arb_poly() for _ in fields]
            for B,slope,sign in edges:
                bvar=packed(B)
                for i,groups in enumerate(primitives(slope)):
                    val=arb_poly()
                    for k in reversed(range(max(groups,default=0)+1)):
                        val*=bvar
                        for j,v in groups.get(k,()):
                            while len(yp)<=j:
                                yp.append(yp[-1]*yvar)
                            val+=yp[j]*v
                    sums[i]+=val*sign
            moment=slope_moments(poly)
            for i,p in enumerate(sums):
                total[i]+=sum(v*moment(k%stride,k//stride) for k,v in enumerate(p) if not v.is_zero())
        scale=real(frame[1][0]*frame[1][1])/arb.pi()
        return np.array([float(v*scale) for v in total]),count


def project_polynomials(source,receiver,h,frame,fields):
    from .rectangle_field_projection import project_rectangles
    from .rectangle_lamp_program import rectangle
    if not any(fields):
        return np.zeros(len(fields))
    boxes=[]
    for poly in (source,receiver):
        b=tuple((min(axis),max(axis)) for axis in zip(*poly))
        if len(poly)!=4 or set(poly)!=set(rectangle(b)) or area2(poly)<=0:
            return projected_fields(source,receiver,h,frame,fields)[0]
        boxes.append(b)
    return project_rectangles(*boxes,h,frame,fields)


def reference(source, receiver, h, frame, basis=BASIS, *, functions=()):
    """Independent area check with an unweighted physical view of the second polygon."""
    from scipy.special import roots_legendre

    basis = tuple((int(i), int(j)) for i, j in basis)
    grid, weights = roots_legendre(64)
    u, v = np.meshgrid((grid + 1) / 2, (grid + 1) / 2, indexing="ij")
    rule = np.outer(weights, weights) * (1 - u) / 4
    src = np.array(source, float)
    rec = np.array(receiver, float)
    origin, scale = np.array(frame, float)
    total = np.zeros(len(functions) if functions else len(basis))
    for j in range(1, len(src) - 1):
        d, e = src[j] - src[0], src[j + 1] - src[0]
        p = src[0] + u[:, :, None] * d + ((1 - u) * v)[:, :, None] * e
        mass = 0.0
        for a, b in zip(rec, np.roll(rec, -1, axis=0)):
            edge = b - a
            length = np.linalg.norm(edge)
            t = np.einsum("ijk,k->ij", a - p, edge) / length
            off = ((a - p)[:, :, 0] * edge[1] - (a - p)[:, :, 1] * edge[0]) / length
            z = np.hypot(float(h), off)
            mass += off / z * np.arctan2(length * z, z * z + t * (t + length))
        x, y = np.moveaxis((p - origin) / scale, 2, 0)
        total += (
            np.array([np.sum(rule * mass * v) for v in (
                (f(x,y) for f in functions) if functions else (x**i*y**k for i,k in basis)
            )])
            * np.linalg.det([d, e])
            / (2 * np.pi)
        )
    return total


def verify():
    from time import perf_counter_ns

    from .planar_gap_exchange import exchange, sides

    def points(*rows):
        return tuple(tuple(map(Fr, row)) for row in rows)

    triangle = points(("-1", "-.7"), ("1.2", "-.4"), (".25", "1.4"))
    A = points(("-1", "-.4"), ("-.3", "-.4"), ("1", "-.4"), ("1", ".8"), ("-1", ".8"))
    B = points(("-.7", "-.8"), (".9", "-.9"), ("1.2", ".4"), ("-.5", ".6"))
    for p, w, h in (
        (A, B, Fr(".55")),
        (triangle, A, Fr("1.2")),
        (B, triangle, Fr(".8")),
        (A, A, Fr(".75")),
    ):
        frame = chart(p)
        start = perf_counter_ns()
        result, count = whole_projection(p, w, h, frame)
        ms = (perf_counter_ns() - start) / 1e6
        direct = reference(corners(p), corners(w), h, frame)
        ref = exchange(sides(corners(p)), sides(corners(w)), h)
        delta = np.max(abs(result - direct)) / result[0]
        print(
            "active vertex regions, all six area exchanges, ms, scaled discrepancy",
            count,
            result,
            ms,
            delta,
            flush=True,
        )
        assert delta < 2e-12 and abs(ref - result[0]) < 5e-13
    print("process peak RSS", __import__("resource").getrusage(0).ru_maxrss)


if __name__ == "__main__":
    verify()
