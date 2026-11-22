"""R21 native four-edge spectral research fixture. No surface illumination lattice.

From the repository root, with one BLAS thread, run
uv run --with scipy --with numpy --with finufft research/lighting/cavity-native-fourier.py
Use --cutoff 17 --degree 26 --channels rgb to reproduce the finer published run.
The optical-kernel FFT integrates prescribed displacement data. The NUFFT
integrates the independently supplied source on the original curved domains.
"""

import argparse
import json
import resource
import subprocess
import sys
import time
from math import comb, factorial

import numpy as np
from finufft import nufft2d1
from scipy import fft, special

JS = r"""
import {buildRoom} from './src/room.js';
import {shadowVolume} from './src/visibility.js';
import {projectedFillet,intersectionBoundary} from './src/conic-aperture.js';
import {projectedFootprint,partitionReceiver} from './research/lighting/aperture-partition.js';
const room=buildRoom({slats:1,angle:Number(process.argv[1])*Math.PI/180});
const wall=room.rectangles.find(s=>s.id==='north-wall');
const planar=room.rectangles.filter(s=>s!==wall).map(s=>projectedFootprint(wall,shadowVolume(s,room.lightPosition))).filter(Boolean);
const masks=room.roundedBoxes.map(s=>projectedFillet(wall,s,room.lightPosition));
if(masks.some(m=>!m)) throw Error('Rounded source projection unavailable');
const lit=partitionReceiver(planar).filter(p=>p.lit);
const rows=lit.map(({uv})=>{
 const arcs=intersectionBoundary(uv,masks);
 if(!arcs) throw Error('Rounded boundary unavailable');
 return {uv,arcs:arcs.map(({x,y,w})=>[x,y,w])};
});
const probeCoordinates=[[.25,1.94],[-.65,.92]];
const directVisible=probeCoordinates.map(([x,y])=>{
  const q=[(x-wall.center[0])/wall.axisU[0],(y-wall.center[1])/wall.axisV[1]];
  const inside=lit.some(({uv})=>uv.every((a,i)=>{
    const b=uv[(i+1)%uv.length];
    return (b[0]-a[0])*(q[1]-a[1])-(b[1]-a[1])*(q[0]-a[0])>=0;
  }));
  return inside && !masks.some(m=>m.contains(...q));
});
const paper=room.rectangles.find(s=>s.id==="print-paper"), floor=room.rectangles.find(s=>s.id==="floor");
console.log(JSON.stringify({rows, center:wall.center, axes:[wall.axisU,wall.axisV],lamp:room.lightPosition,
    paper:paper.center, paperAxes:[paper.axisU,paper.axisV], paperRGB:paper.color, wallRGB:wall.color,
    floorRGB:floor.color,lampRGB:room.lampRGB,probeCoordinates,directVisible}));
"""


def source_nodes(angle, kmax):
    scene = json.loads(
        subprocess.check_output(
            ["node", "--input-type=module", "-e", JS, "--", str(angle)]
        )
    )
    center = np.array(scene["center"][:2])
    scale = np.array([scene["axes"][0][0], scene["axes"][1][1]])
    lamp = np.array(scene["lamp"])
    chunks = []
    total = 0.0
    areas = []

    def gauss(n, lo, hi):
        x, w = special.roots_legendre(n)
        return (lo + hi + (hi - lo) * x) / 2, w * (hi - lo) / 2

    for row in scene["rows"]:
        uv = np.asarray(row["uv"])
        vertices = uv * scale + center
        origin = vertices.mean(axis=0)
        perimeters = []
        for a, b in zip(uv, np.roll(uv, -1, axis=0)):
            perimeters.append(
                (
                    1,
                    np.stack([(a + b) / 2, (b - a) / 2, np.zeros_like(a)], axis=1),
                    [1, 0, 0],
                )
            )
        for x, y, w in row["arcs"]:
            perimeters.append((-1, np.array([x, y]), w))
        regionarea = 0.0
        for sign, numer, den in perimeters:
            den = np.asarray(den)

            def curve(s, numer, den):
                coef = np.array([np.ones_like(s), s, s * s])
                dcoef = np.array([0 * s, np.ones_like(s), 2 * s])
                w = den @ coef
                uv = numer @ coef / w
                du = (numer @ dcoef - uv * (den @ dcoef)) / w
                return uv.T * scale + center, du.T * scale

            test, der = curve(np.linspace(-1, 1, 17), numer, den)
            # Gauss evaluates a known emitter only, on the exact rational arc fans.
            tang = np.max(np.sum(abs(der), axis=1))
            radial = np.max(np.sum(abs(test - origin), axis=1))
            ns = max(12, int(1.65 * kmax * tang) + 22)
            nt = max(12, int(0.82 * kmax * radial) + 22)
            s, ws = gauss(ns, -1, 1)
            t, wt = gauss(nt, 0, 1)
            edge, de = curve(s, numer, den)
            d = edge - origin
            cross = d[:, 0] * de[:, 1] - d[:, 1] * de[:, 0]
            X = origin[0] + d[:, 0, None] * t
            Y = origin[1] + d[:, 1, None] * t
            weight = sign * (ws * cross)[:, None] * (wt * t)
            regionarea += weight.sum()
            h = lamp[2] - scene["center"][2]
            supply = h / (h * h + (X - lamp[0]) ** 2 + (Y - lamp[1]) ** 2) ** 1.5
            chunks.append((X.ravel(), Y.ravel(), (weight * supply).ravel()))
        areas.append(regionarea)
        total += regionarea
    return (
        *[np.concatenate([b[i] for b in chunks]) for i in range(3)],
        total,
        len(areas),
        scene,
    )


def interval(k, left, right):
    return (
        (right - left)
        * np.exp(1j * (right + left) * k / 2)
        * np.sinc((right - left) * k / (2 * np.pi))
    )


def plateau(x, exact_range, period, degree=14):
    margin = 0.98 * period / 2 - exact_range
    if margin <= 0:
        raise ValueError("The Fourier extension must cover all physical displacements.")
    t = np.clip((np.abs(x) - exact_range) / margin, 0.0, 1.0)
    v = degree * np.minimum(t, 1 - t)
    cdf = sum(
        (-1) ** j * comb(degree, j) * np.maximum(v - j, 0.0) ** degree
        for j in range(degree // 2 + 1)
    ) / factorial(degree)
    return np.where(t < 0.5, 1 - cdf, cdf)


def physical_multiplier(nx, ny, tx, ty, h, extent_x, extent_y):
    # Only the known optical kernel is evaluated on this integration rule.
    # No surface radiance samples enter either this FFT or the subsequent Gram actions.
    sx, sy = fft.next_fast_len(2 * nx), fft.next_fast_len(2 * ny)
    x = fft.fftfreq(sx) * tx
    y = fft.fftfreq(sy) * ty
    px, py = plateau(x, extent_x, tx), plateau(y, extent_y, ty)
    optical = (
        h
        * h
        / np.pi
        / (h * h + x[:, None] ** 2 + y[None, :] ** 2) ** 2
        * px[:, None]
        * py
    )
    coeff = fft.fft2(optical)
    ix = (np.arange(nx) - nx // 2) % sx
    iy = (np.arange(ny) - ny // 2) % sy
    return coeff[np.ix_(ix, iy)].real * (tx * ty / (sx * sy))


def camera_moment_test(weighted_density, kx, ky, paper, degree=28):
    """Cache native area moments once for whole-paper pinhole poses with arbitrary two-axis tilt."""
    start = time.perf_counter()

    def interval_powers(k, lo, hi):
        argument = k * (hi - lo) / 2
        center_phase = (hi - lo) * np.exp(1j * k * (lo + hi) / 2)
        rows = []
        for n in range(degree + 1):
            rows.append(
                center_phase
                * (1j) ** n
                * np.where(argument < 0, (-1) ** n, 1)
                * special.spherical_jn(n, np.abs(argument))
            )
        expansion = np.zeros((degree + 1, degree + 1))
        expansion[0, 0] = 1.0
        for n in range(degree):
            for j in range(n + 1):
                coefficient = expansion[n, j] / (2 * j + 1)
                expansion[n + 1, j + 1] += (j + 1) * coefficient
                if j:
                    expansion[n + 1, j - 1] += j * coefficient
        return expansion @ np.array(rows)

    mx = interval_powers(kx, *paper[:2])
    my = interval_powers(ky, *paper[2:])
    moments = (mx @ weighted_density @ my.T).real
    i, j = np.indices(moments.shape)
    n = i + j
    keep = n <= degree
    i, j, n = i[keep], j[keep], n[keep]
    coeff = moments[keep] * (-1.0) ** n * (n + 1) * (n + 2) / 2 * special.comb(n, i)
    cached = time.perf_counter() - start
    for sx, sy in ((0.005, 0.0), (0.0035, 0.0021)):
        start = time.perf_counter()
        normal = np.sqrt(1 - sx * sx - sy * sy)
        bx = sx * (paper[1] - paper[0]) / (0.04 * normal)
        by = sy * (paper[3] - paper[2]) / (0.04 * normal)
        value = (coeff @ (bx**i * by**j)) / normal**3
        elapsed = time.perf_counter() - start
        # Independent all-frequency, scalar Laplace moments on the same density.
        nodes, weights = special.roots_genlaguerre(32, 2)
        cx = (paper[0] + paper[1]) / 2
        cy = (paper[2] + paper[3]) / 2
        reference = 0j
        for t, w in zip(nodes, weights):
            ax = interval(kx + 1j * sx * t / 0.02, *paper[:2])
            ay = interval(ky + 1j * sy * t / 0.02, *paper[2:])
            reference += (
                0.5
                * w
                * np.exp(-t * (normal - 1 - (cx * sx + cy * sy) / 0.02))
                * (ax @ (weighted_density @ ay))
            )
        print(
            "cached full paper camera",
            sx,
            sy,
            value,
            "tilted Laplace delta",
            abs(value - reference.real),
            "shared native moments seconds",
            cached,
            "camera seconds",
            elapsed,
            "coefficients",
            len(coeff),
        )
        assert abs(value - reference.real) < 3e-12


def main(cutoff, tx, ty, angle, degree, window, channels, camera_moments):
    start = time.perf_counter()
    # In this fixture the native gap selects the requested source resolution.
    # The actual geometry below supplies every optical and material parameter.
    xs, ys, sw, area, poly, scene = source_nodes(angle, cutoff / 0.04)
    h = scene["paper"][2] - scene["center"][2]
    wall_center, paper_center = scene["center"], scene["paper"]

    def bounds(center, axes):
        return (
            center[0] - axes[0][0],
            center[0] + axes[0][0],
            center[1] - axes[1][1],
            center[1] + axes[1][1],
        )

    wall = bounds(wall_center, scene["axes"])
    paper = bounds(paper_center, scene["paperAxes"])
    dx, dy = 2 * np.pi / tx, 2 * np.pi / ty
    nx, ny = 2 * int(cutoff / (h * dx)) + 1, 2 * int(cutoff / (h * dy)) + 1
    x = dx * (np.arange(nx) - nx // 2)
    y = dy * (np.arange(ny) - ny // 2)
    rad = h * np.hypot(x[:, None], y)
    m = np.ones_like(rad)
    nonzero = rad > 0
    m[nonzero] = rad[nonzero] * special.kv(1, rad[nonzero])
    weight = 1 / (tx * ty)

    def extent(a, b):
        return max(abs(a[0] - b[1]), abs(a[1] - b[0]))

    true_m = (
        physical_multiplier(
            nx, ny, tx, ty, h, extent(paper[:2], wall[:2]), extent(paper[2:], wall[2:])
        )
        if window
        else m
    )
    eps = np.max(np.abs(true_m - m))
    f = nufft2d1(
        xs * dx, ys * dy, sw.astype(complex), (nx, ny), eps=3e-12, isign=-1, nthreads=1
    )
    print(
        "shape",
        nx,
        ny,
        "area",
        area,
        "source red flux",
        sw.sum() * scene["wallRGB"][0] * scene["lampRGB"][0],
        "source quadrature",
        len(xs),
        "polygons",
        poly,
        "shared setup",
        time.perf_counter() - start,
        flush=True,
    )
    del xs, ys, sw

    def gram(rect):
        def lag(n, delta, a, b):
            length = fft.next_fast_len(2 * n - 1)
            v = np.arange(length)
            v = np.where(v < n, v, v - length)
            return fft.fft(interval(-delta * v, a, b))

        X = lag(nx, dx, *rect[:2])
        Y = lag(ny, dy, *rect[2:])

        def apply(f):
            normal = fft.ifft(
                fft.fft(weight * f, n=len(X), axis=0) * X[:, None], axis=0
            )[:nx]
            return fft.ifft(fft.fft(normal, n=len(Y), axis=1) * Y, axis=1)[:, :ny]

        return apply

    gp, gw = gram(paper), gram(wall)
    for channel in channels:
        channel_start = time.perf_counter()
        ci = "rgb".index(channel)
        rp, rw, intensity, floor_gain = [
            scene[name][ci] for name in ("paperRGB", "wallRGB", "lampRGB", "floorRGB")
        ]
        q = rp * rw
        bulk = q * m * m / (1 - q * m * m)
        negative = q * (2 + eps) * eps / (1 - q)
        print("channel", channel, flush=True)

        def error(f, bulk, q):
            p = gp(f)
            return bulk * p - q * true_m * gw(true_m * (p + gp(bulk * p)))

        gain = q / (1 - q)
        mid = (gain - negative) / 2
        span = (gain + negative) / 2
        root = np.sqrt((1 + gain) * (1 - negative))
        tau = span / (1 + mid + root)
        drive = rp * rw * intensity * true_m * f
        t0 = drive
        t1 = (error(t0, bulk, q) - mid * t0) / span
        total = t0 - 2 * tau * t1
        for j in range(2, degree + 1):
            t2 = 2 * (error(t1, bulk, q) - mid * t1) / span - t0
            total += 2 * (-tau) ** j * t2
            t0, t1 = t1, t2
        z = total / root
        c = z + bulk * gp(z)
        paper_moment = gp(c)
        wall_diffuse = rw * true_m * paper_moment
        opttime = time.perf_counter() - channel_start

        def point(c, px, py):
            return np.real(np.exp(1j * x * px) @ ((weight * c) @ np.exp(1j * y * py)))

        pvals = [
            point(c, *p)
            for p in [(0.25, 1.94), (-0.58, 0.99), (-0.609, 0.961), (1.11, 2.92)]
        ]

        def projected(density, tilt=0.005):
            t, w = special.roots_genlaguerre(32, 2)
            moment = sum(
                0.5
                * a
                * np.exp(-s * (np.sqrt(1 - tilt**2) - 1 - 0.25 * tilt / 0.02))
                * interval(x + 1j * (tilt / 0.02) * s, *paper[:2])
                for s, a in zip(t, w)
            )
            return (moment @ ((weight * density) @ interval(y, *paper[2:]))).real

        paper_area = (
            interval(x, *paper[:2]) @ ((weight * c) @ interval(y, *paper[2:]))
        ).real
        lamp = scene["lamp"]
        height = lamp[2] - scene["center"][2]
        wallpoints = []
        for (px, py), visible in zip(scene["probeCoordinates"], scene["directVisible"]):
            direct_lit = (
                rw
                * intensity
                * height
                / (height**2 + (px - lamp[0]) ** 2 + (py - lamp[1]) ** 2) ** 1.5
                if visible
                else 0.0
            )
            wallpoints.append(direct_lit + point(wall_diffuse, px, py))
        print(
            "native optical paper",
            list(map(float, pvals)),
            "area",
            paper_area,
            "tilted camera",
            projected(c),
            "wall",
            list(map(float, wallpoints)),
            "build",
            opttime,
            "total",
            time.perf_counter() - start,
            flush=True,
        )
        camstart = time.perf_counter()
        new_view = projected(c, -0.003)
        print(
            "second native camera",
            new_view,
            "seconds",
            time.perf_counter() - camstart,
            flush=True,
        )
        wc = weight * c
        if camera_moments and channel == "r":
            camera_moment_test(wc, x, y, paper)
        floorstart = time.perf_counter()
        # Integrate the receiver-normal dependence of all prepared paper atoms together.
        tangent, tw = special.roots_legendre(88)
        rn, rwts = special.roots_legendre(14)
        omega, radial_weights = [], []
        for lo, hi in zip(
            [0.0, 0.5, 2.0, 6.0, 12.0, 23.0, 40.0],
            [0.5, 2.0, 6.0, 12.0, 23.0, 40.0, 64.0],
        ):
            omega.extend(lo + (1 + rn) * (hi - lo) / 2)
            radial_weights.extend(rwts * (hi - lo) / 2)
        omega, radial_weights = np.array(omega), np.array(radial_weights)
        z = 1j * y[:, None] - omega
        delta = paper[3] - paper[2]
        em = np.expm1(delta * z)
        vy = np.exp(z * paper[2]) * (
            paper[2] * em / z + ((z * delta - 1) * em + z * delta) / z**2
        )
        normal_moments = wc @ vy
        xi = omega[:, None] * tangent
        rates = omega[:, None] * np.sqrt(1 - tangent**2)
        moment = np.empty_like(xi, complex)
        left_phase = np.exp(1j * x * paper[0])
        right_phase = np.exp(1j * x * paper[1])
        for i, frequencies in enumerate(xi):
            difference = x[None, :] - frequencies[:, None]
            near = abs(difference) < 1e-4
            numerator = (
                np.exp(-1j * frequencies * paper[1])[:, None] * right_phase
                - np.exp(-1j * frequencies * paper[0])[:, None] * left_phase
            )
            factors = np.divide(
                numerator, 1j * difference, out=np.zeros_like(numerator), where=~near
            )
            factors[near] = interval(difference[near], *paper[:2])
            moment[i] = factors @ normal_moments[:, i]
        floor_weights = (
            floor_gain
            * radial_weights[:, None]
            * omega[:, None]
            * tw
            * moment
            / (4 * np.pi)
        )
        port_time = time.perf_counter() - floorstart

        def floor_region(u0, u1, t0, t1, xi, rates, density):
            return np.sum(
                interval(xi, u0, u1)
                * (special.j0(t0 * rates) - special.j0(t1 * rates))
                * density
            ).real

        camstart = time.perf_counter()
        floor_point = np.sum(
            floor_weights * np.exp(-0.5j * xi) * rates * special.j1(0.02 * rates)
        ).real
        floor_area = floor_region(-3.4, 3.4, 0, h, xi, rates, floor_weights)
        extra_area = floor_region(-0.9, 0.1, 0.005, 0.035, xi, rates, floor_weights)
        print(
            "prepared grazing-floor density",
            floor_weights.size,
            "atoms, bytes",
            floor_weights.nbytes + rates.nbytes + xi.nbytes,
            "source preparation seconds",
            port_time,
        )
        print(
            "floor point, whole strip and clipped subregion",
            floor_point,
            floor_area,
            extra_area,
            "consumer seconds",
            time.perf_counter() - camstart,
            flush=True,
        )
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
            1 if sys.platform == "darwin" else 1024
        )
        print("peak resident bytes", rss)
        physical_drive = drive + q * true_m * gw(true_m * paper_moment) - c
        print(
            "same-rule physical residual at center and corner",
            point(physical_drive, 0.25, 1.94),
            point(physical_drive, -0.609, 0.961),
            "density bytes",
            c.nbytes,
            "mu correction",
            eps,
            "spectral lower bound",
            -negative,
            flush=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cutoff", type=float, default=13.0)
    p.add_argument("--period", nargs=2, type=float, default=[12.0, 8.0])
    p.add_argument("--angle", type=float, default=24.0)
    p.add_argument("--degree", type=int, default=22)
    p.add_argument("--periodic-control", action="store_true")
    p.add_argument("--channels", choices=["r", "rgb"], default="r")
    p.add_argument("--camera-moments", action="store_true")
    args = p.parse_args()
    main(
        args.cutoff,
        *args.period,
        args.angle,
        args.degree,
        not args.periodic_control,
        args.channels,
        args.camera_moments,
    )
