"""A finite rational-and-logarithmic endpoint law for a moving boundary arc.

The poles depend only on the low-degree geometry factors W and P, including
their multiplicities. There is no integration rule or number of spatial nodes.
Arithmetic failure leaves this evaluator unresolved.
"""

from flint import acb, acb_poly, acb_series, arb, arb_poly, arb_series, ctx, fmpq_poly


def factor_roots(W, P, power):
    factors = [(W, 1), (P, power)]
    if all(c.is_exact() for f, _ in factors for c in f):
        # Factor the small geometric polynomials separately so squareful and
        # coincident factors retain their actual multiplicities.
        powers = {}
        for f, m in factors:
            if f.degree() <= 0:
                continue
            _, rows = fmpq_poly([c.fmpq() for c in f]).factor()
            for row, exp in rows:
                key = tuple((row / row.leading_coefficient()).coeffs())
                powers[key] = powers.get(key, 0) + m * exp
        factors = [(arb_poly(list(key)), m) for key, m in powers.items()]
    factors = [(acb_poly(f), exp) for f, exp in factors if f.degree() > 0]
    roots = []
    for f, m in factors:
        tol = arb(2) ** (-ctx.prec + 24)
        # Enclosing coefficients at algebraic endpoints can impose a larger
        # root radius. Isolation itself suffices; all radii propagate.
        try:
            rs = f.roots(tol=tol, maxprec=ctx.prec * 2)
        except ValueError:
            rs = f.roots(maxprec=ctx.prec * 2)
        for a in rs:
            if any(a.overlaps(b) for b, _ in roots):
                raise ArithmeticError("Unseparated algebraic pole clusters")
            if a.imag.contains(0) and a.real.lower() <= 1 and a.real.upper() >= -1:
                raise ArithmeticError("Pole may meet the arc")
            roots.append((a, m))
    return roots


def moments(W, P, power, count):
    """Exact real expression evaluated by outward complex arithmetic."""
    if not W[0] > 0 or not P[0] > 0:
        raise ValueError("Expected positive geometric denominators")
    roots = factor_roots(W, P, power)
    degree = W.degree() + power * P.degree()
    leading = acb(W[W.degree()] * P[P.degree()] ** power)
    if sum(m for _, m in roots) != degree:
        raise ArithmeticError("Edge degree is unresolved")
    vals = [acb(0) for _ in range(count + 1)]
    cap = ctx.cap
    try:
        for i, (a, m) in enumerate(roots):
            ctx.cap = m
            denominator = acb_series([leading])
            for j, (b, k) in enumerate(roots):
                if j != i:
                    denominator *= acb_series([a - b, 1]) ** k
            # Taylor coefficients of log((z-1)/(z+1)) at the pole.
            # The quotient fixes the real branch for poles left of the interval.
            phi = [((a - 1) / (a + 1)).log()]
            for j in range(1, m):
                phi.append((-1) ** (j - 1) * ((a - 1) ** (-j) - (a + 1) ** (-j)) / j)
            residues = acb_series(phi) / denominator
            # Shifted Taylor monomials evaluate all residues of t^k at once.
            shifted = acb_series([1])
            t = acb_series([a, 1])
            for k in range(count + 1):
                vals[k] += sum(
                    shifted[j] * residues[m - j - 1] for j in range(min(k + 1, m))
                )
                shifted *= t
        # The polynomial part contributes only at infinity. Its first
        # count-degree+1 reversed coefficients suffice for every monomial.
        if count >= degree:
            ctx.cap = count - degree + 1
            rev = (
                acb_series(list(reversed(W.coeffs())))
                * acb_series(list(reversed(P.coeffs()))) ** power
            )
            q = rev.inv()
            for k in range(degree, count + 1):
                vals[k] += sum(
                    q[k - degree - j] * arb(2) / (j + 1)
                    for j in range(0, k - degree + 1, 2)
                )
    finally:
        ctx.cap = cap
    if any(not v.is_finite() or not v.imag.contains(0) for v in vals):
        raise ArithmeticError("Unresolved real edge period")
    return [v.real for v in vals]


def projective(poly, d, l, r):
    # Homogenize exactly, retaining infinity roots even if the polynomial
    # loses degree when an arc becomes straight or shrinks to a point.
    return sum((poly[j] * l**j * r ** (d - j) for j in range(len(poly))), arb_poly([]))


def outside(f, r):
    bound = abs(f[f.degree()]) * r ** f.degree() - sum(
        abs(f[k]) * r**k for k in range(f.degree())
    )
    if bound > 0 or not f.degree():
        return bound
    # The reciprocal Schur recursion is both a disk test and a lower
    # bound for |f| on its circle. No individual geometric roots are isolated.
    coeff = [f[k] * r**k for k in range(len(f))]
    gain = arb(1)
    while len(coeff) > 1:
        a, b = coeff[-1], coeff[0]
        if not abs(a) > abs(b):
            return arb(0)
        gain *= abs(a) + abs(b)
        coeff = [a * u - b * v for u, v in zip(coeff[1:], reversed(coeff[:-1]))]
    return abs(coeff[0]) / gain


def quotient_log(W, P, power, count):
    """One logarithm of a finite polynomial quotient algebra for every moment.

    A verified disk evaluates the principal log, even across coalescing poles.
    Failure to isolate such a disk does not establish a geometric singularity.
    """
    wd, pd = W.degree(), P.degree()
    d = wd + pd * power
    D = max(d, count + 2)
    options = []
    for a in [arb(1), arb(2), arb(4), arb(1) / 2]:
        L = arb_poly([1 + a, -a])
        R = arb_poly([1 - a, a])
        w = projective(W, wd, L, R)
        p = projective(P, pd, L, R)
        for rad in [
            arb(1) / 8,
            arb(1) / 4,
            arb(1) / 2,
            arb(3) / 4,
            arb(7) / 8,
            arb(15) / 16,
        ]:
            lo = outside(w, rad)
            hi = outside(p, rad)
            lin = outside(R, rad)
            if not (lo > 0 and hi > 0 and (d == D or lin > 0)):
                continue
            lower = lo * hi**power * (lin ** (D - d) if D > d else 1)
            A = abs(1 + a) + a * rad
            B = abs(1 - a) + a * rad
            numer = max(B ** (D - 2), A**count * B ** (D - count - 2))
            # Cauchy residue bound for the log Taylor tail on |v|=rad.
            C = 2 * a * rad * numer / (lower * (1 - rad))
            tol = arb(2) ** (-ctx.prec // 2)
            import math

            N = max(1, math.ceil(float((tol / C).log() / rad.log())))
            err = C * rad ** (N + 1) / (N + 1)
            while not err < tol:
                N += 1
                err = C * rad ** (N + 1) / (N + 1)
            options.append((N, a, rad, L, R, w, p, err))
            break
        # a=1 puts every would-be pole at infinity at the expansion centre.
        if options and options[0][0] < ctx.prec:
            break
    if not options:
        raise ArithmeticError("No certified logarithm disk")
    N, a, rad, L, R, w, p, err = min(options, key=lambda t: t[0])
    den = w * p**power * R ** (D - d)
    target = arb_poly([0] + [-arb(1) / j for j in range(1, N + 1)])
    quotient, raw = divmod(target, den)
    mid = lambda f: arb_poly([c.mid() for c in f])
    ell = mid(raw)
    if not all(z.is_finite() for z in ell):
        raise ArithmeticError("Unresolved polynomial logarithm")
    # Certify polynomial division by its residual on the same circle. Wide
    # intermediate coefficient balls otherwise grow exponentially at a cluster.
    residual = target - ell - mid(quotient) * den
    circle = sum(abs(c) * rad**j for j, c in enumerate(residual))
    lo = outside(w, rad)
    hi = outside(p, rad)
    lin = outside(R, rad)
    lower = lo * hi**power * (lin ** (D - d) if D > d else 1)
    A = abs(1 + a) + a * rad
    B = abs(1 - a) + a * rad
    err += (
        circle
        * 2
        * a
        * rad
        * max(B ** (D - 2), A**count * B ** (D - count - 2))
        / lower
    )
    # The sum of all finite residues of v^k ell/den is its 1/v
    # coefficient at infinity. One short series gives this functional on
    # the entire quotient, even for multiple or algebraically uncertain roots.
    cap = ctx.cap
    try:
        ctx.cap = D
        rr = arb_series([ell[D - 1 - k] for k in range(D)]) / arb_series(
            list(reversed(den.coeffs()))
        )
        vals = []
        for k in range(count + 1):
            n = L**k * R ** (D - k - 2)
            value = -2 * a * sum(rr[i] * n[i] for i in range(len(n)))
            vals.append(value + arb(0, err.abs_upper()))
        return vals
    finally:
        ctx.cap = cap


def positive_midpoint(poly):
    exact = fmpq_poly([c.mid().fmpq() for c in poly])
    deviation = sum((c.rad() for c in poly), arb(0))
    mid = arb_poly(exact)
    bounds = [mid(-1), mid(1)]
    if exact.degree() > 1:
        for z, _ in exact.derivative().complex_roots():
            if z.imag.contains(0) and z.real.overlaps(arb(0, 1)):
                bounds.append(mid(z.real.intersection(arb(0, 1))))
    low = min(x.lower() for x in bounds) - deviation
    if not low > 0:
        raise ArithmeticError("Positive real edge denominator is unresolved")
    return exact, deviation, low.lower()


def certified_log_moments(W, P, power, count, tolerance):
    """Evaluate the quotient logarithm to absolute scalar tolerance.

    Midpoint polynomials only choose arithmetic inputs. The derivative bound
    over their complete coefficient balls is retained in every result.
    """
    w, dw, lo = positive_midpoint(W)
    p, dp, hi = positive_midpoint(P)
    perturb = 2 * (dw / lo + power * dp / hi) / (lo * hi**power)
    if not perturb < tolerance / 2:
        raise ArithmeticError("Arc coefficients need greater precision")
    bits = ctx.prec
    while True:
        with ctx.workprec(bits):
            wm, pm = arb_poly(w), arb_poly(p)
            for method in (quotient_log, moments):
                try:
                    values = method(wm, pm, power, count)
                except (ArithmeticError, ValueError, ZeroDivisionError):
                    continue
                if all(v.is_finite() and v.rad() + perturb < tolerance for v in values):
                    return (
                        [v + arb(0, perturb.abs_upper()) for v in values],
                        method.__name__,
                        bits,
                    )
        bits *= 2
