import { axialDarkSupport } from './axial-shadow-support.js';
import { movingShutterWidth } from './moving-shutter-width.js';
import { finiteSourceQuantiles } from './finite-source-quantiles.js';
// Finite, uniform emitter through a rectangular pane and rounded extrusions.
// Azimuth along a shared extrusion is unrestricted only after proving that
// every source chord crosses its axial core. Outside this domain the cap has
// a different (small-circle) limb and this operation declines the binding.
import { dot, sub, scale, at, cross, unit } from './geometry.js';
import { displacementKernel } from './displacement-source-kernel.js';
import { floorSourceMeasure } from './continuous-shadow-measure.js';
import { pencilEnvelope } from './pencil-envelope.js';
import { sourceMoments, clippedMoments } from './source-moment-field.js';
const mag = (v) => Math.hypot(...v),
  pad = 2e-10;
const range = (xs) => [Math.min(...xs), Math.max(...xs)];
const corners = (box) => Array.from({ length: 8 }, (_, i) => box.map((v, k) => v[(i >> k) & 1]));
function extent(s, n) {
  if (s.vertices) return range(s.vertices.map((v) => dot(v, n)));
  const half = s.axes ? s.axes.reduce((z, a, i) => z + Math.abs(dot(a, n)) * s.halfSize[i], 0) : s.radius;
  return [dot(s.center, n) - half, dot(s.center, n) + half];
}
const outside = (a, b) => a[1] < b[0] - pad || a[0] > b[1] + pad;
const interior = (a, b) => a[0] > b[0] + pad && a[1] < b[1] - pad;
function insideRect(s, p) {
  return s.sides.every((a, k) => dot(a, sub(p, s.vertices[k])) >= -1e-12);
}
// Certify the finite source-to-floor pencil independently of any representation
// of radiance. Consumers of the exact aperture can reuse its physical operands.
export function compileAxialSourceGeometry(g, {floor, gate, lamp, box, axis, travel, shutterMotion}, work = {}) {
  const fail = reason => { work.decline = reason; };
  if (
    !floor?.vertices ||
    floor.m.kind !== 'diffuse' ||
    floor.profile ||
    gate?.m.kind !== 'thinGlass' ||
    !lamp?.le ||
    box?.length !== 3 ||
    box.some((b) => b?.length !== 2 || !b.every(Number.isFinite) || b[1] < b[0]) ||
    axis?.length !== 3 ||
    !axis.every(Number.isFinite) ||
    travel?.length !== 2 ||
    !travel.every(Number.isFinite) ||
    travel[1] < travel[0]
  )
    return fail('invalid input');
  const P = corners(box),
    Q = lamp.vertices.flatMap((q) => travel.map((t) => at(q, axis, t)));
  if (!P.every((p) => Math.abs(dot(sub(p, floor.center), floor.n)) < 1e-11 && insideRect(floor, p)))
    return fail('outside floor');
  const A = scale(gate.n, Math.sign(dot(gate.n, sub(lamp.center, floor.center)))),
    B = scale(floor.n, Math.sign(dot(floor.n, sub(lamp.center, floor.center)))),
    Z = cross(A, B);
  if (
    Math.abs(dot(A, B)) > 1e-13 ||
    !gate.sides.every((s) => Math.abs(dot(s, B)) > 1 - 1e-13 || Math.abs(dot(s, Z)) > 1 - 1e-13)
  )
    return fail('pane not aligned with floor');
  const px = range(P.map((p) => dot(p, A))),
    qx = range(Q.map((p) => dot(p, A))),
    G = dot(gate.center, A);
  if (
    !(px[1] < G - pad && G < qx[0] - pad) ||
    !P.every((p) => Q.every((q) => dot(sub(q, p), B) > pad && dot(sub(q, p), lamp.n) < -pad))
  )
    return fail('source crossing or horizon');
  const air = g.regions.filter((r) => !r.ball && !r.facets);
  if (
    !air.every(
      (r) =>
        [...P, ...gate.vertices].every((p) =>
          p.every((v, k) => Math.abs(v - r.center[k]) <= r.half[k] + 1e-12),
        ) && Math.abs(dot(r.center, A) + r.half.reduce((s, x, k) => s + x * Math.abs(A[k]), 0) - G) < 1e-12,
    )
  )
    return fail('nonuniform air on source leg');
  const sigma = [0, 1, 2].map((k) => air.reduce((z, r) => z + r.sigma[k], 0));
  const directions = P.flatMap((p) =>
    Q.map((q) => {
      const d = sub(q, p),
        x = dot(d, A);
      return { p, x: dot(p, A), y: dot(p, B), z: dot(p, Z), sy: dot(d, B) / x, sz: dot(d, Z) / x };
    }),
  );
  function section(x) {
    // At fixed depth the perspective ordinate is linear-fractional in
    // either endpoint separately. Extremes on both convex boxes occur
    // at their corners. Linearity in depth covers the whole slab.
    const coord = (v, s) => range(directions.flatMap((d) => x.map((t) => d[v] + (t - d.x) * d[s])));
    return [coord('y', 'sy'), coord('z', 'sz')];
  }
  const slide = shutterMotion?.range,
    index = shutterMotion?.blocker;
  if (
    shutterMotion &&
    (!Number.isInteger(index) ||
      !g.shapes[index]?.fillet ||
      slide?.length !== 2 ||
      !slide.every(Number.isFinite) ||
      slide[0] > 0 ||
      slide[1] < 0 ||
      slide[0] >= slide[1])
  )
    return fail('invalid shutter range');
  const [gy, gz] = section([G, G]),
    gateY = extent(gate, B),
    gateZ = extent(gate, Z);
  if (!interior(gz, gateZ)) return fail('finite pane side enters family');
  const hull = pencilEnvelope([...P, ...Q]);
  const gateActive = !interior(gy, gateY),
    slats = [];
  for (const s of g.shapes) {
    if (s === floor || s === gate || s === lamp) continue;
    work.bodies = (work.bodies ?? 0) + 1;
    if (s.vertices) {
      const hs = [...P, ...Q].map((p) => dot(s.n, sub(p, s.center)));
      if (Math.min(...hs) > pad || Math.max(...hs) < -pad) continue;
    }
    const X = extent(s, A);
    if (X[1] < px[0] - pad || X[0] > qx[1] + pad) continue;
    const ey = extent(s, B),
      ez = extent(s, Z);
    const moving = shutterMotion && s.index === index;
    if (moving) {
      ey[0] += slide[0];
      ey[1] += slide[1];
    }
    const heights = directions.flatMap((d) => ey.map((y) => d.x + (y - d.y) / d.sy));
    const slab = [
      Math.max(px[0], X[0], Math.min(...heights) - pad),
      Math.min(qx[1], X[1], Math.max(...heights) + pad),
    ];
    if (slab[0] > slab[1]) continue;
    const [Y, z] = section(slab);
    if (outside(Y, ey) || outside(z, ez)) continue;
    if (
      hull.some(
        ([a, b, c, h]) =>
          extent(s, [a, b, c])[0] + (moving ? Math.min(...slide.map((v) => v * dot(B, [a, b, c]))) : 0) >
          h + pad,
      )
    )
      continue;
    // Coplanar surrounds of a window have disjoint relative interiors.
    if (
      s.vertices &&
      Math.max(Math.abs(X[0] - G), Math.abs(X[1] - G)) < 1e-12 &&
      (ey[1] <= gateY[0] + 1e-13 ||
        ey[0] >= gateY[1] - 1e-13 ||
        ez[1] <= gateZ[0] + 1e-13 ||
        ez[0] >= gateZ[1] - 1e-13)
    )
      continue;
    if (!s.fillet || s.m.kind !== 'diffuse') return fail('intervening ' + s.index);
    const longitudinal = s.axes.findIndex((a) => Math.abs(dot(a, Z)) > 1 - 1e-13);
    if (
      longitudinal < 0 ||
      !(X[0] > px[1] + pad && X[1] < qx[0] - pad) ||
      !interior(z, [ez[0] + s.fillet, ez[1] - s.fillet])
    )
      return fail('finite rounded end ' + s.index);
    const ax = s.axes
      .map((v, i) => ({ v, h: s.halfSize[i] - s.fillet }))
      .filter((_, i) => i !== longitudinal);
    const core = [-1, 1].flatMap((a) =>
      [-1, 1].map((b) => at(at(s.center, ax[0].v, a * ax[0].h), ax[1].v, b * ax[1].h)),
    );
    const rr = s.fillet;
    const candidates = core.map((v) => {
      const xs = P.map((p) => {
        const a = dot(v, A) - dot(p, A),
          b = dot(v, B) - dot(p, B),
          z = a * a - rr * rr,
          h = rr * Math.sqrt(z + b * b);
        return [(a * b - h) / z, (a * b + h) / z];
      });
      return [range(xs.map((q) => q[0])), range(xs.map((q) => q[1]))];
    });
    const bestLo = Math.min(...candidates.map((c) => c[0][1])),
      bestHi = Math.max(...candidates.map((c) => c[1][0]));
    const kept = core.filter(
      (_, i) => candidates[i][0][0] <= bestLo + 1e-10 || candidates[i][1][1] >= bestHi - 1e-10,
    );
    slats.push({ core, kept: moving ? core : kept, r: rr, id: s.index, moving });
  }
  if (shutterMotion && (slats.length !== 1 || !slats[0].moving || gateActive))
    return fail('unsupported shutter sweep');
  return { P, Q, A, B, G, px, qx, directions, gateY, gateActive, slats, air, sigma, slide, index };
}

export function compileFloorLight(
  g,
  {
    floor,
    gate,
    lamp,
    box,
    axis,
    travel,
    order = 3,
    smoothDomain = 'receiver',
    smoothTravel = travel,
    shutterMotion,
  },
  work = {},
  savedKernel,
) {
  const start = performance.now(),
    fail = (reason) => {
      work.decline = reason;
    };
  const geometry = compileAxialSourceGeometry(g, {floor, gate, lamp, box, axis, travel, shutterMotion}, work);
  if (!geometry) return;
  const { P, Q, A, B, G, px, qx, directions, gateY, gateActive, slats, air, sigma, slide, index } = geometry;
  const dimensions = box.map(([l, h], i) => (h > l ? i : -1)).filter((i) => i >= 0);
  if (dimensions.length > 2) return fail('receiver box is not planar');
  const half = box.map(([l, h]) => (h - l) / 2),
    mid = box.map(([l, h]) => (l + h) / 2),
    tMid = (travel[0] + travel[1]) / 2,
    tHalf = (travel[1] - travel[0]) / 2;
  const U = sub(lamp.vertices[1], lamp.vertices[0]),
    V = sub(lamp.vertices[3], lamp.vertices[0]);
  const key = JSON.stringify([
    order,
    box,
    axis,
    travel,
    sigma,
    A,
    B,
    G,
    lamp.vertices,
    lamp.n,
    gate.m.ior,
    gate.m.transmittance,
    floor.m.color,
  ]);
  let reuse = !!savedKernel && savedKernel.key === key;
  function buildKernel() {
    const J = sourceMoments(order),
      { constant: C, add, scale: times, mul, series } = J;
    const diff = (a, b) => add(a, times(b, -1)),
      square = (a) => mul(a, a),
      inv = (a) => series(a, -1),
      divide = (a, b) => mul(a, inv(b));
    const X = mid.map((m, k) =>
      half[k] ? add(C(m), times(J.variable(2 + dimensions.indexOf(k)), half[k])) : C(m),
    );
    const t = add(C(tMid), times(J.variable(4), tHalf));
    const D = lamp.vertices[0].map((q, k) =>
      add(
        diff(C(q), X[k]),
        add(times(t, axis[k]), add(times(J.variable(0), U[k]), times(J.variable(1), V[k]))),
      ),
    );
    const proj = (a, n) => a.reduce((s, x, k) => add(s, times(x, n[k])), C(0));
    let kernels;
    try {
      const l2 = D.reduce((s, x) => add(s, square(x)), C(0)),
        il = series(l2, -0.5),
        cs = mul(proj(D, A), il),
        ior = gate.m.ior;
      const ct = series(add(C(1 - 1 / ior ** 2), times(square(cs), 1 / ior ** 2)), 0.5);
      const rs = divide(diff(cs, times(ct, ior)), add(cs, times(ct, ior))),
        rp = divide(diff(times(cs, ior), ct), add(times(cs, ior), ct));
      const R = times(add(square(rs), square(rp)), 0.5),
        pane = divide(diff(C(1), R), add(C(1), R));
      const projected = times(
        mul(mul(proj(D, B), proj(D, lamp.n)), square(inv(l2))),
        -mag(cross(U, V)) / Math.PI,
      );
      const path = divide(diff(C(G), proj(X, A)), cs),
        common = mul(projected, pane);
      kernels = sigma.map((s, k) =>
        times(mul(common, series(times(path, -s), 'exp')), floor.m.color[k] * gate.m.transmittance[k]),
      );
    } catch (e) {
      if (e instanceof RangeError) return fail(e.message);
      throw e;
    }
    const terms = J.powers
      .map(([i, j, x, y, t], n) => ({ i, j, x, y, t, c: kernels.map((f) => f.c[n]) }))
      .filter((q) => q.c.some((x) => x));
    return { kernels, terms, stats: J.stats };
  }
  let physical;
  if (!['receiver', 'surface', 'local'].includes(smoothDomain)) return fail('unknown smooth domain');
  if (
    smoothTravel?.length !== 2 ||
    !smoothTravel.every(Number.isFinite) ||
    smoothTravel[0] > travel[0] ||
    smoothTravel[1] < travel[1]
  )
    return fail('smooth sweep excludes source domain');
  if (smoothDomain !== 'local') {
    try {
      physical = displacementKernel(
        {
          points: smoothDomain === 'surface' ? floor.vertices : P,
          emitters:
            smoothTravel === travel
              ? Q
              : lamp.vertices.flatMap((q) => smoothTravel.map((t) => at(q, axis, t))),
          activePoints: smoothDomain === 'surface' ? P : undefined,
          activeEmitters: Q,
          U,
          V,
          A,
          B,
          G,
          lamp,
          gate,
          floor,
          sigma,
          order,
        },
        savedKernel,
      );
    } catch (e) {
      if (!(e instanceof RangeError)) throw e;
    }
    if (!physical && smoothDomain === 'surface') return fail('physical displacement expansion unsupported');
    if (physical) reuse = physical.reused;
  }
  const kernel = physical?.value ?? (reuse ? savedKernel.value : buildKernel());
  if (!kernel) return;
  if (savedKernel && !physical) {
    savedKernel.key = key;
    savedKernel.value = kernel;
  }
  const { kernels, terms } = kernel,
    E = kernel.errors ?? kernels.map((k) => k.error),
    le = lamp.le.slice();
  const scaleG = 1 + Math.max(...[...P, ...Q, ...slats.flatMap((v) => v.core)].flat().map(Math.abs));
  const run = Math.min(G - px[1], ...slats.flatMap((s) => s.core.map((c) => dot(c, A) - s.r - px[1])));
  const slopeMax = Math.max(...directions.map((d) => Math.abs(d.sy))) + 1;
  const gx = dot(A, U),
    gDepth = dot(A, V),
    hx = dot(B, U),
    hy = dot(B, V);
  const gradient =
    Math.abs(gx) + Math.abs(gDepth) > 0
      ? Math.abs(gx * hy - gDepth * hx) / (Math.abs(gx) + Math.abs(gDepth))
      : Math.max(Math.abs(hx), Math.abs(hy));
  if (!(run > pad && gradient > 1e-12)) return fail('ill-conditioned aperture');
  const slopeSlack = (256 * Number.EPSILON * scaleG * (1 + slopeMax) ** 2) / run;
  const areaRound =
    3e-11 +
    ((slats.length * 2 + Number(gateActive) * 2) *
      4 *
      (slopeSlack * (qx[1] - px[0]) + 128 * Number.EPSILON * scaleG * (1 + slopeMax))) /
      gradient;
  if (!(areaRound < 1e-4)) return fail('source limb precision');
  function limb({ kept, r, moving }, x, y, shift = 0) {
    let lo = Infinity,
      hi = -Infinity;
    for (const v of kept) {
      const a = dot(v, A) - x,
        b = dot(v, B) - y + (moving ? shift : 0),
        z = a * a - r * r,
        h = r * Math.sqrt(z + b * b);
      lo = Math.min(lo, (a * b - h) / z);
      hi = Math.max(hi, (a * b + h) / z);
    }
    return [lo, hi];
  }
  function subtractInterval(open, lo, hi) {
    if (!(hi > lo)) return;
    const kept = [];
    for (const [l, h] of open) {
      if (lo > l) kept.push([l, Math.min(lo, h)]);
      if (hi < h) kept.push([Math.max(hi, l), h]);
    }
    open.splice(0, open.length, ...kept);
  }
  // Transport each direction slope of the finite source to a common
  // reference receiver. Slopes of the corner disks have extrema at the
  // endpoints of this planar receiver's depth interval.
  function areaRange(region, times, shift = 0) {
    const pts = corners(region),
      c = region.map(([l, h]) => (l + h) / 2),
      tc = (times[0] + times[1]) / 2;
    const src = at(lamp.vertices[0], axis, tc),
      D = sub(src, c),
      su = dot(A, U),
      sv = dot(A, V),
      bu = dot(B, U),
      bv = dot(B, V);
    const d = dot(A, D),
      h = dot(B, D),
      smax = Math.max(
        ...[0, 1].flatMap((u) => [0, 1].map((v) => Math.abs((h + bu * u + bv * v) / (d + su * u + sv * v)))),
      );
    const offsets = pts.flatMap((p) => times.map((t) => sub(at(c, axis, t - tc), p)));
    const drift =
      Math.max(...offsets.map((v) => Math.abs(dot(B, v)) + smax * Math.abs(dot(A, v)))) /
        (Math.min(d, d + su, d + sv, d + su + sv) + Math.min(...offsets.map((v) => dot(A, v)))) +
      4e-12;
    const gateSlope = (i) => pts.map((p) => (gateY[i] - dot(p, B)) / (G - dot(p, A)));
    const limbs = slats.map((s) => pts.map((p) => limb(s, dot(p, A), dot(p, B), shift)));
    const measure = (m) =>
      m === -Infinity ? 1 : m === Infinity ? 0 : clippedMoments(h - m * d, bu - m * su, bv - m * sv, 0)[0][0];
    return [0, 1].map((side) => {
      const outer = side === 1,
        low = outer ? Math.min : Math.max,
        high = outer ? Math.max : Math.min,
        move = outer ? -drift : drift;
      const open = gateActive
        ? [[low(...gateSlope(0)) + move, high(...gateSlope(1)) - move]]
        : [[-Infinity, Infinity]];
      for (const ends of limbs)
        subtractInterval(open, high(...ends.map((v) => v[0])) - move, low(...ends.map((v) => v[1])) + move);
      const v = open.reduce((z, [l, h]) => z + (h > l ? measure(l) - measure(h) : 0), 0);
      return Math.max(0, Math.min(1, v + (outer ? areaRound : -areaRound)));
    });
  }
  function read(p, wo, t, spectrum = le, w, shift = 0) {
    if (
      p?.length !== 3 ||
      !p.every((v, k) => v >= box[k][0] && v <= box[k][1]) ||
      !(t >= travel[0] && t <= travel[1]) ||
      wo?.length !== 3 ||
      !wo.every(Number.isFinite) ||
      spectrum?.length !== 3 ||
      !spectrum.every((x) => Number.isFinite(x) && x >= 0)
    )
      return;
    const zero = () => ({ rgb: [0, 0, 0], error: [0, 0, 0], area: 0 });
    if (dot(wo, B) <= 0) return zero();
    const x = dot(p, A),
      y = dot(p, B),
      lx = G - x,
      open = [[gateActive ? (gateY[0] - y) / lx : -Infinity, gateActive ? (gateY[1] - y) / lx : Infinity]];
    for (const slat of slats) {
      const [lo, hi] = limb(slat, x, y, shift);
      if (w) w.roots = (w.roots ?? 0) + slat.kept.length;
      subtractInterval(open, lo, hi);
    }
    const source = at(lamp.vertices[0], axis, t),
      S = sub(source, p),
      a = dot(A, S),
      b = dot(B, S),
      X = dot(A, U),
      Y = dot(B, U),
      Z = dot(A, V),
      W = dot(B, V);
    const cutoff = (m) => {
      if (m === Infinity) return;
      return m === -Infinity
        ? clippedMoments(1, 0, 0, order)
        : clippedMoments(b - m * a, Y - m * X, W - m * Z, order);
    };
    const slopes = [b / a, (b + Y) / (a + X), (b + W) / (a + Z), (b + Y + W) / (a + X + Z)];
    if (
      !open.some(([l, h]) => Math.min(...slopes) <= h + slopeSlack && Math.max(...slopes) >= l - slopeSlack)
    )
      return zero();
    const M = Array.from({ length: order + 1 }, () => new Float64Array(order + 1));
    let ops = 0;
    for (const [l, h] of open) {
      const low = cutoff(l),
        high = cutoff(h);
      ops += 1 + Number(!!high);
      for (let i = 0; i <= order; i++)
        for (let j = 0; i + j <= order; j++) M[i][j] += low[i][j] - (high?.[i][j] ?? 0);
    }
    if (w) w.momentPrimitives = (w.momentPrimitives ?? 0) + ops;
    const area = Math.min(1, Math.max(0, M[0][0]));
    const s = dimensions.map((k) => (p[k] - mid[k]) / half[k]),
      tn = tHalf ? (t - tMid) / tHalf : 0,
      rgb = physical ? kernel.evaluate(M, S, lx) : [0, 0, 0];
    if (!physical)
      for (const q of terms) {
        const v = M[q.i][q.j] * (s[0] ?? 0) ** q.x * (s[1] ?? 0) ** q.y * tn ** q.t;
        for (let k = 0; k < 3; k++) rgb[k] += q.c[k] * v;
      }
    if (w) {
      w.polynomialTerms = (w.polynomialTerms ?? 0) + terms.length;
      w.translatedMomentTerms = (w.translatedMomentTerms ?? 0) + (kernel.stats.translatedMomentTerms ?? 0);
    }
    return {
      area,
      rgb: rgb.map((v, k) => v * spectrum[k]),
      error: E.map((v, k) => (v * area + areaRound * kernels[k].norm) * spectrum[k]),
    };
  }
  Object.assign(work, {
    activeSlats: slats.length,
    slatIds: slats.map((s) => s.id),
    gateActive,
    terms: terms.length,
    order,
    setupMs: performance.now() - start,
    kernelReuse: reuse,
    areaRound,
    products: reuse ? 0 : kernel.stats.products,
    coefficientProducts: reuse ? 0 : kernel.stats.coefficientProducts,
    remainderProducts: reuse ? 0 : kernel.stats.remainderProducts,
    normAdds: reuse ? 0 : kernel.stats.normAdds,
    layoutProductBytes: kernel.stats.layoutProductBytes,
    physicalVariables: physical ? 3 : 5,
    binomialProducts: reuse ? 0 : (kernel.stats.binomialProducts ?? 0),
    restrictedSmoothTerms: kernel.restrictedTerms ?? 0,
    numericKernelBytes: kernel.coefficientBytes ?? 3 * kernels[0].c.byteLength,
    uniformError: E.map((v, k) => (v + areaRound * kernels[k].norm) * le[k]),
  });
  function bound(region, interval, shift = 0) {
    if (
      region.some(([l, h], i) => l < box[i][0] || h > box[i][1] || h < l) ||
      interval[0] < travel[0] ||
      interval[1] > travel[1] ||
      interval[1] < interval[0]
    )
      return;
    const area = areaRange(region, interval, shift);
    return [0, 1].map((side) =>
      kernels.map((f) => {
        const spread = f.norm - Math.abs(f.c[0]) + f.error + 1e-13 * f.norm;
        return area[side] * (side ? f.c[0] + spread : Math.max(0, f.c[0] - spread));
      }),
    );
  }
  const unitRange = bound(box, travel);
  const measure = shutterMotion
    ? movingShutterWidth({ slat: slats[0], box, A, B, axis, travel, slide, lamp, U, V, kernels })
    : floorSourceMeasure({
        slats,
        gateActive,
        box,
        axis,
        travel,
        A,
        B,
        U,
        V,
        lamp,
        kernels,
        order,
      });
  if (shutterMotion && !measure) return fail('shutter tangent changes core vertex');
  const smooth = [0, 1].map((side) =>
    kernels.map((f) => {
      const e = f.norm - Math.abs(f.c[0]) + f.error + 2e-12 * f.norm;
      return Math.max(0, f.c[0] + (side ? e : -e));
    }),
  );
  const quantiles =
    measure && !gateActive && slats.length === 1
      ? (t, count, shift = 0) =>
          finiteSourceQuantiles(
            {
              A,
              B,
              depth: px,
              y: dot(floor.center, B),
              limb: (x) => limb(slats[0], x, dot(floor.center, B), shift),
              lamp,
              U,
              V,
              axis,
              travel,
              smooth,
              areaRound,
            },
            t,
            count,
          )
      : undefined;
  const donorSupport = (shift = 0) =>
    axialDarkSupport({ box, A, B, slats, lamp, axis, travel, shapes: g.shapes }, shift);
  function exposedSides(t, shift = 0) {
    const q = at(lamp.vertices[0], axis, t);
    const y = dot(floor.center, B);
    return [0, 1].map((side) => {
      const x = px[side],
        m = limb(slats[0], x, y, shift)[1 - side],
        sign = side ? -1 : 1;
      const a = sign * (dot(q, B) - y - m * (dot(q, A) - x));
      const max = a + Math.max(0, sign * (hx - m * gx)) + Math.max(0, sign * (hy - m * gDepth));
      const slack = slopeSlack * (qx[1] - px[0]) + 128 * Number.EPSILON * scaleG * (1 + slopeMax);
      return max >= -slack;
    });
  }
  work.setupMs = performance.now() - start;
  const field = {
    read,
    bound,
    measure,
    // The support fraction is the same at every axial position and the
    // two smooth-kernel bounds are uniform there. This license is needed
    // before factoring a depth integral out of a weighted axial integral.
    donorSupport: () => donorSupport(),
    axialUniformSupport: !!(measure && !gateActive && slats.length === 1),
    work,
    quantiles,
    exposedSides: quantiles && exposedSides,
    depthAxis: quantiles && A,
    // Pure vertical translation changes every emitter point's height in
    // the same sense at fixed depth. Both exposed fractions are monotone
    // in the lamp translation at every floor position.
    monotoneHeight: quantiles && Math.hypot(...cross(axis, B)) === 0,
    smoothRange: smooth,
    areaRound,
    unitRange,
    box: box.map((b) => b.slice()),
    travel: travel.slice(),
    normal: B,
    sigma,
    air,
    floor,
  };
  if (shutterMotion) {
    field.shutter = { index, axis: B, range: slide.slice(), origin: g.shapes[index].center.slice() };
    field.ownsGeometry = (scene) => scene === g;
    const swept = g.shapes[index].center.map((_, k) => {
      const n = [0, 0, 0];
      n[k] = 1;
      return extent(g.shapes[index], n).map(
        (v, j) => v + (j ? Math.max : Math.min)(...slide.map((s) => s * B[k])),
      );
    });
    const emitterSweep = lamp.center.map((_, k) => range(Q.map((p) => p[k])));
    field.sweepClear = (ball, receiverBox) =>
      [swept, emitterSweep].every((body) =>
        body.some(
          ([l, h], k) =>
            l > Math.max(box[k][1], ball.center[k] + ball.radius, receiverBox[k][1]) + pad ||
            h < Math.min(box[k][0], ball.center[k] - ball.radius, receiverBox[k][0]) - pad,
        ),
      );
    // Authored source translation and spectrum are live arguments. Verify
    // its four translated vertices separately before reusing the snapshot.
    const lampOrigin = lamp.center.slice(),
      lampVertices = lamp.vertices.map((v) => v.slice());
    const identity = (scene) =>
      JSON.stringify([
        scene.shapes.map((a, i) => [
          a.m,
          i === lamp.index ? null : a.le,
          i === lamp.index ? null : a.vertices,
          i === index || i === lamp.index ? null : a.center,
          a.radius,
          a.fillet,
          a.axes,
          a.halfSize,
        ]),
        scene.regions.map((r) => [r.center, r.half, r.sigma, r.scattering, r.facets?.map((f) => f.index)]),
      ]);
    const originalKey = identity(g);
    field.shutter.keyBytes = 2 * originalKey.length;
    field.forGeometry = (next) => {
      const body = next?.shapes[index];
      if (!body?.center) return;
      const delta = sub(body.center, field.shutter.origin),
        s = dot(delta, B);
      if (
        s < slide[0] ||
        s > slide[1] ||
        !delta.every((x, k) => Math.abs(x - s * B[k]) <= 2e-13) ||
        identity(next) !== originalKey
      )
        return;
      const emitter = next.shapes[lamp.index],
        length2 = dot(axis, axis);
      if (
        !emitter?.le?.every((x) => Number.isFinite(x) && x >= 0) ||
        emitter.le.length !== 3 ||
        emitter.vertices?.length !== lampVertices.length
      )
        return;
      const move = sub(emitter.center, lampOrigin),
        t = length2 ? dot(move, axis) / length2 : 0;
      if (
        t < travel[0] ||
        t > travel[1] ||
        !emitter.vertices.every((p, i) =>
          p.every((x, k) => Math.abs(x - lampVertices[i][k] - t * axis[k]) <= 2e-13),
        )
      )
        return;
      const posed = field.atSlat(s);
      posed.floor = next.shapes[floor.index];
      posed.ownsGeometry = (scene) => scene === next;
      posed.sourceDisplacement = t;
      posed.authoredSpectrum = emitter.le.slice();
      posed.read = (p, d, u = t, rgb = posed.authoredSpectrum, w) => read(p, d, u, rgb, w, s);
      return posed;
    };
    field.atSlat = (s) => {
      if (!(s >= slide[0] && s <= slide[1])) return;
      return {
        ...field,
        shutter: undefined,
        forGeometry: undefined,
        shutterFamily: field,
        displacement: s,
        donorSupport: () => donorSupport(s),
        measure: { stats: measure.stats, at: (t) => measure.at(t, s) },
        read: (p, d, t, rgb, w) => read(p, d, t, rgb, w, s),
        bound: (region, t) => bound(region, t, s),
        quantiles: (t, count) => quantiles(t, count, s),
        exposedSides: (t) => exposedSides(t, s),
        unitRange: [[0, 0, 0], smooth[1]],
      };
    };
  }
  return field;
}
