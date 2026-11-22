"""Oriented solid angle of regular rational quadratic wall arcs in the physical metric."""

import mpmath as mp


def real_axis_rj(x, y, z, pole):
    """Carlson RJ for nonnegative real radicands and a pole off the negative cut."""
    if pole.real > 0:
        return mp.elliprj(x, y, z, pole, integration=0)
    if not pole.imag:
        raise ValueError("A real pole on the integration cut needs a boundary value")
    # Continue the principal-value transformation DLMF 19.20.14 from the
    # negative real axis. Its two analytic boundary values differ by the residue.
    x, y, z = sorted((x, y, z))
    q = -pole
    shifted = z - (z - x) * (z - y) / (z + q)
    product = shifted * q
    pv = (shifted - z) * mp.elliprj(x, y, z, shifted, integration=0) - 3 * mp.elliprf(
        x, y, z
    )
    if x:
        pv += (
            3
            * mp.sqrt(x * y * z)
            / mp.sqrt(x * y + product)
            * mp.elliprc(x * y + product, product)
        )
    jump = (
        3
        * mp.pi
        * mp.j
        * mp.sign(pole.imag)
        / (2 * mp.sqrt(x + q) * mp.sqrt(y + q) * mp.sqrt(z + q))
    )
    return pv / (z + q) - jump


def _quartic_moments(coefficients, poles, *, roots=None, include_branches=False):
    """Integrals of 1 and 1/(t-z) divided by the positive quartic root on [0,1]."""
    # These are the four algebraic roots of a fixed degree polynomial. Extra
    # arithmetic precision separates the near-coincident native corner roots.
    if roots is None:
        roots = mp.polyroots(coefficients[::-1], extraprec=180, maxsteps=500)
    upper = [z for z in roots if z.imag > 0]
    if len(upper) != 2 or upper[0] == upper[1]:
        raise ValueError("This endpoint chart needs two distinct conjugate root pairs")
    p, q = upper
    selected = list(poles)
    if include_branches:
        selected.extend((p, p.conjugate(), q, q.conjugate()))
    if p.real == q.real:
        center = p.real
        intervals = [(-center, 1 - center)]
        heights = (p.imag, q.imag)
        scale = 1 / mp.sqrt(coefficients[-1])
        transformed = [(0, 1, z - center) for z in selected]
    else:
        # The circle through the two upper roots, orthogonal to the real
        # axis, is mapped to the imaginary axis by v=(t-a)/(b-t).
        center = (abs(q) ** 2 - abs(p) ** 2) / (2 * (q.real - p.real))
        radius = abs(p - center)
        a, b = center - radius, center + radius

        def mobius(t):
            return (t - a) / (b - t)

        heights = (mobius(p).imag, mobius(q).imag)
        scale = (b - a) / mp.sqrt(mp.polyval(coefficients[::-1], b))
        if 0 < b < 1:
            intervals = [(mobius(0), mp.inf), (-mp.inf, mobius(1))]
        else:
            intervals = [
                (-mp.inf if b == 0 else mobius(0), mp.inf if b == 1 else mobius(1))
            ]
        transformed = [
            (1 / (b - z), (b - a) / (b - z) ** 2, mobius(z)) for z in selected
        ]

    k, h = sorted(heights)

    def endpoint(v):
        if mp.isinf(v):
            s, c2, w = mp.sign(v), 0, 1
        else:
            s = v / mp.hypot(k, v)
            c2 = (k / mp.hypot(k, v)) ** 2
            w = mp.hypot(k, v) / mp.hypot(h, v)
        d2 = c2 + (k * s / h) ** 2
        primitive = s * mp.elliprf(c2, d2, 1) / h
        return s, c2, d2, w, primitive

    values = [mp.mpf(0)] * (1 + len(selected))
    for lo, hi in intervals:
        ends = [endpoint(lo), endpoint(hi)]
        base = ends[1][-1] - ends[0][-1]
        values[0] += scale * base
        for i, (constant, residue, z) in enumerate(transformed, 1):
            if i > len(poles):
                # At a branch point the linear-pole integral is a second-kind
                # elliptic endpoint. Select its known conjugate pair by ordering.
                pair = (i - len(poles) - 1) // 2
                c, d = heights[pair], heights[1 - pair]
                z = mp.j * mp.sign(selected[i - 1].imag) * c

                def branch(v, c=c, d=d, z=z):
                    if mp.isinf(v):
                        s, c2, w = mp.sign(v), 0, 1
                    else:
                        s = v / mp.hypot(c, v)
                        c2 = (c / mp.hypot(c, v)) ** 2
                        w = mp.hypot(d, v) / mp.hypot(c, v)
                    D = c2 + (c * s / d) ** 2
                    even = (
                        s * mp.elliprf(c2, D, 1) - s**3 * mp.elliprd(c2, D, 1) / 3
                    ) / (d * c * c)
                    return w / (c * c - d * d) + z * even

                values[i] += scale * (
                    constant * base + residue * (branch(hi) - branch(lo))
                )
                continue
            n = 1 + (k / z) ** 2
            even = 0
            for sign, (s, c2, d2, _, prim) in zip((-1, 1), ends):
                arg = 1 - n * s**2
                even -= (
                    sign
                    * (prim + (n - 1) * s**3 * real_axis_rj(c2, d2, 1, arg) / (3 * h))
                    / z**2
                )
            # For the odd term use w=sqrt((v²+k²)/(v²+h²)).
            w0, w1 = ends[0][3], ends[1][3]
            A = h * h + z * z
            root = mp.sqrt((k * k + z * z) / A)
            odd = (
                mp.log((w1 - root) / (w0 - root)) - mp.log((w1 + root) / (w0 + root))
            ) / (2 * A * root)
            values[i] += scale * (constant * base + residue * (z * even + odd))
    return values


def conic_flux(num, den, light, height):
    """Angular area of the oriented fan between this projected arc and the wall normal."""
    if den[0] < 0:
        num = [-c for c in num]
        den = [-c for c in den]
    W = [*den, *([0] * (3 - len(den)))]
    N = [(num[i] if i < len(num) else 0) - light * W[i] for i in range(3)]
    if not N[2] or not W[2]:
        raise ValueError("This native conic chart requires quadratic homogeneous data")
    zeros = mp.polyroots(N[::-1], extraprec=70)
    if any(z.imag == 0 for z in zeros):
        raise ValueError("The azimuth has a real pole and needs a rotated gauge")
    poly = [
        sum(
            (N[j] * N[n - j].conjugate()).real + height**2 * W[j] * W[n - j]
            for j in range(max(0, n - 2), min(2, n) + 1)
        )
        for n in range(5)
    ]
    base, *terms = _quartic_moments(poly, zeros)
    azimuth = sum(mp.log((1 - z) / (-z)).imag for z in zeros)
    moment = W[2] * sum(zeros) * base + sum(
        mp.polyval(W[::-1], z) * m for z, m in zip(zeros, terms)
    )
    return azimuth - height * moment.imag


def solid_angle(edges, light, height):
    from .disk_return_moments import val

    lamp = mp.mpc(*map(val, light))
    H = val(height)
    if H <= 0:
        raise ValueError("Use the chart facing the source")
    total = 0
    for num, den in edges:
        if len(num) <= 2 and len(den) == 1:
            a = num[0] / den[0] - lamp
            b = sum(num) / den[0] - lamp
            ra, rb = mp.hypot(H, abs(a)), mp.hypot(H, abs(b))
            total += 2 * mp.atan2(
                (a.conjugate() * b).imag,
                ra * rb + H * (ra + rb + H) + (a.conjugate() * b).real,
            )
        else:
            total += conic_flux(num, den, lamp, H)
    return total


def first_moments(edges, light, height):
    """Complex first area moment of the physical lamp about its projected position."""
    from .disk_return_moments import val

    H = val(height)
    lamp = mp.mpc(*map(val, light))
    total = 0
    for num, den in edges:
        if len(den) == 1 and len(num) <= 2:
            z = num[0] / den[0] - lamp
            step = num[1] / den[0]
            tangent = step / abs(step)
            local = z * tangent.conjugate()
            dist = mp.hypot(H, local.imag)
            total += tangent * (
                mp.asinh((local.real + abs(step)) / dist) - mp.asinh(local.real / dist)
            )
            continue
        # dz/R = (N'W-NW')/(W sqrt(P)) dt on the real oriented arc.
        sign = mp.sign(den[0])
        W = [d * sign for d in den]
        N = [n * sign - lamp * w for n, w in zip(num, W)]
        z = mp.polyroots(W[::-1], extraprec=80)
        if len(z) != 2 or z[0] == z[1] or any(not v.imag for v in z):
            raise ValueError(
                "This conic moment chart requires two simple nonreal weight poles"
            )
        P = [
            sum(
                (N[j] * N[n - j].conjugate()).real + H**2 * W[j] * W[n - j]
                for j in range(max(0, n - 2), min(2, n) + 1)
            )
            for n in range(5)
        ]
        base, *parts = _quartic_moments(P, z)
        # The quotient has constant polynomial part. Residue at z is -N(z).
        total += (N[2] * W[1] - N[1] * W[2]) / W[2] * base - sum(
            mp.polyval(N[::-1], v) * f for v, f in zip(z, parts)
        )
    return 1j * H * total


def verify():
    import tracemalloc
    from statistics import median
    from time import perf_counter_ns

    from flint import ctx

    from .disk_return_moments import val
    from .native_wall_outline import compact_edges
    from .studio_lamp_certificate import scene

    data = scene()
    light = mp.mpc(*map(val, data["lamp"][:2]))
    wall = next(s for s in data["sheets"] if s["id"] == "north-wall")
    height = val(data["lamp"][2] - wall["center"][2])
    edges = compact_edges()
    arcs = [(n, d) for n, d in edges if len(d) > 1]
    assert len(arcs) == 3
    for shear, stretch in ((0, 1), (mp.mpf(".35"), mp.mpf("1.7"))):
        errors, determinants = [], []
        for num, den in arcs:
            num = tuple(mp.mpc(z.real + shear * z.imag, stretch * z.imag) for z in num)
            N = [z - w * light for z, w in zip(num, den)]

            def ray(t, N=N, den=den):
                z = mp.polyval(N[::-1], t) / mp.polyval(den[::-1], t)
                return mp.matrix([z.real, z.imag, height]) / mp.hypot(height, abs(z))

            a = ray(0)
            determinants.append(
                mp.det(
                    mp.matrix(
                        [
                            [x for x in ray(t) - a]
                            for t in (mp.mpf(".25"), mp.mpf(".5"), 1)
                        ]
                    )
                )
            )

            def density(t, N=N, den=den):
                z, dz = mp.polyval(N[::-1], t, derivative=True)
                w = mp.polyval(den[::-1], t)
                r = mp.hypot(abs(z), height * w)
                return (z.conjugate() * dz).imag / (r * (r + height * w))

            ref = mp.quad(
                density, [0, 1]
            )  # Independent physical flux, verification only.
            errors.append(abs(conic_flux(num, den, light, height) - ref))
        assert max(errors) < mp.mpf("1e-53")
        assert min(map(abs, determinants)) > mp.mpf("1e-45")
        print(
            "shear / stretch, max flux error, minimum four-ray noncoplanarity",
            shear,
            stretch,
            mp.nstr(max(errors), 7),
            mp.nstr(min(map(abs, determinants)), 7),
        )
    print(
        "complete native solid angle",
        mp.nstr(
            solid_angle(edges, data["lamp"][:2], data["lamp"][2] - wall["center"][2]),
            55,
        ),
    )
    with ctx.workprec(180), mp.workdps(45):
        elapsed = []
        for _ in range(3):
            start = perf_counter_ns()
            solid_angle(edges, data["lamp"][:2], data["lamp"][2] - wall["center"][2])
            elapsed.append((perf_counter_ns() - start) / 1e6)
        tracemalloc.start()
        solid_angle(edges, data["lamp"][:2], data["lamp"][2] - wall["center"][2])
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print("21 full endpoints / median ms / traced bytes", median(elapsed), peak)


if __name__ == "__main__":
    from flint import ctx

    with ctx.workprec(360), mp.workdps(85):
        verify()
