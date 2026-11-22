"""Cubically depth-weighted ordinary polygon exchange through exact projected slice areas."""

from functools import cache
from itertools import combinations
from math import comb

from flint import acb, arb, ctx

from .planar_gap_exchange import area2, cross, difference, sides
from .tilted_polygon_exchange import dot, real


def clip(poly, row):
    if not poly:
        return ()
    c, a, b = row

    def value(p):
        return c + a * p[0] + b * p[1]

    result = []
    for p, q in sides(poly):
        left, right = value(p), value(q)
        if left >= 0:
            result.append(p)
        if left * right < 0:
            t = left / (left - right)
            result.append(tuple(x + t * (y - x) for x, y in zip(p, q)))
    return tuple(result)


def halfplanes(poly):
    return [((q[1] - p[1], p[0] - q[0]), cross(p, q)) for p, q in sides(poly) if p != q]


def slope_moments(poly):
    """All polynomial degrees from radial dilation, a gradient, and straight-edge moments."""
    rows=[]
    base=arb(0)
    for p,q in sides(poly):
        u=difference(q,p)
        if not any(u):
            continue
        length=real(dot(u,u)).sqrt()
        d=real(cross(p,q))/length
        l,r=(real(dot(z,u))/length for z in (p,q))
        A=(1+d*d).sqrt()
        c0=((r/A).atan()-(l/A).atan())/(A*length)
        if cross(p,q):
            D=abs(d)
            eta=1/(A+D)**2
            def log_end(t,D=D,eta=eta,A=A):
                theta=(t/D).atan()
                v=acb(0,2*theta).exp()
                return (2*theta*(A+D).log()-(-eta*v).polylog(2).imag+(-v).polylog(2).imag)/D
            base+=d*(log_end(r)-log_end(l))/2
        j=int(abs(u[1])>abs(u[0]))
        slope=u[1-j]/u[j]
        intercept=p[1-j]-slope*p[j]
        a,b,c=map(real,(1+slope*slope,2*slope*intercept,1+intercept*intercept))
        x,y=real(p[j]),real(q[j])
        dx=real(u[j])
        c1=((real(1+dot(q,q))/real(1+dot(p,p))).log()/dx-b*c0)/(2*a)
        rows.append((real(u[1]),real(-u[0]),real(cross(p,q)),j,real(slope),real(intercept),a,b,c,x,y,dx,[c0,c1]))

    @cache
    def edge(k,i,j):
        _,_,_,_,s,t,a,b,c,x,y,dx,seq=rows[k]
        if j:
            return s*edge(k,i+1,j-1)+t*edge(k,i,j-1)
        while len(seq)<=i:
            n=len(seq)
            seq.append(((y**(n-1)-x**(n-1))/((n-1)*dx)-b*seq[-1]-c*seq[-2])/a)
        return seq[i]

    @cache
    def boundary(component,i,j):
        return sum(row[component]*edge(k,j if row[3] else i,i if row[3] else j) for k,row in enumerate(rows))

    @cache
    def first(i,j):
        return (boundary(2,i,j)-2*moment(i,j))/(i+j) if i+j else base

    @cache
    def moment(i,j):
        i,j=int(i),int(j)
        if min(i,j)<0:
            raise ValueError("Expected nonnegative monomial degrees")
        if i:
            return (((i-1)*first(i-2,j) if i>1 else 0)-boundary(0,i-1,j))/2
        if j:
            return (((j-1)*first(0,j-2) if j>1 else 0)-boundary(1,0,j-1))/2
        return boundary(2,0,0)/2

    return moment


def weighted_exchange(plane, source, region):
    """Integral of (z0/z)^3 times the ordinary source view on a convex region."""
    p3 = tuple(plane.world(t) for t in region)
    if any(w[2] != 0 or plane.f(w[:2]) <= 0 for w in source) or any(
        t[2] <= 0 for t in p3
    ):
        raise ValueError(
            "Expected mutually front-facing regions above a planar source at zero height"
        )
    o = plane.origin[:2]
    z0 = plane.origin[2]
    nx, ny, nz = plane.n
    dist = nz * z0
    src = tuple(difference(p[:2], o) for p in source)
    proj = tuple(tuple(v / p[2] for v in difference(p[:2], o)) for p in p3)
    if area2(src) <= 0 or area2(proj) <= 0 or dist <= 0:
        raise ValueError(
            "Expected counterclockwise source and receiver with positive projective depth"
        )
    # A row stores a fixed normal in the projected receiver chart and an affine RHS in slope u.
    rows = [(n, (b, 0, 0)) for n, b in halfplanes(proj)]
    for n, b in halfplanes(src):
        rows.append(
            (
                (dist * n[0] - b * nx, dist * n[1] - b * ny),
                (b * nz, -dist * n[0], -dist * n[1]),
            )
        )
    us = tuple(tuple((w[k] - t[k]) / t[2] for k in (0, 1)) for w in source for t in p3)
    xl, xr = min(v[0] for v in us), max(v[0] for v in us)
    yl, yr = min(v[1] for v in us), max(v[1] for v in us)
    box = ((xl, yl), (xr, yl), (xr, yr), (xl, yr))
    axis = next(
        (1, k) for k in range(len(rows) + 1) if all(n[1] - k * n[0] for n, _ in rows)
    )
    total = 0
    with ctx.workprec(144):
        for (n, b), (m, c) in combinations(rows, 2):
            det = cross(n, m)
            if not det:
                continue
            X = tuple((B * m[1] - C * n[1]) / det for B, C in zip(b, c))
            Y = tuple((C * n[0] - B * m[0]) / det for B, C in zip(b, c))
            polygon = box
            for h, rhs in rows:
                line = tuple(s - h[0] * x - h[1] * y for s, x, y in zip(rhs, X, Y))
                if any(line):
                    polygon = clip(polygon, line)
                if len(polygon) < 3:
                    break
            if len(polygon) < 3 or area2(polygon) == 0:
                continue
            # Tangents point into both active halfplanes.
            R = (-n[1], n[0])
            T = (-m[1], m[0])
            if dot(R, m) > 0:
                R = tuple(-v for v in R)
            if dot(T, n) > 0:
                T = tuple(-v for v in T)
            gain = abs(cross(R, T)) / (2 * dot(R, axis) * dot(T, axis))
            s = tuple(x + axis[1] * y for x, y in zip(X, Y))
            monomials = ((0, 0), (1, 0), (0, 1))
            coeff = {}
            for (i, j), a in zip(monomials, s):
                for (k, l), b0 in zip(monomials, s):
                    for (x, y), v in zip(monomials, (nz, -nx, -ny)):
                        key = (i + k + x, j + l + y)
                        coeff[key] = coeff.get(key, 0) + gain * a * b0 * v
            moment = slope_moments(polygon)
            total += sum(real(v) * moment(*key) for key, v in coeff.items() if v)
        return float(total * real(z0**3 / dist) / arb.pi())
