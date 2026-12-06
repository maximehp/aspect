// A finite source, an opening and a matte carrier define a bundle q -> x -> p -> r.
// The gate point x is the integration coordinate. The area/solid-angle
// Jacobian cancels the incident floor cosine and the source-floor distance.
// This bound is for the whole bundle, for all q, x, r and lamp translations.
import { parallelBand } from './parallel-aperture-band.mjs';
import { projectedReturnEdge } from './projected-return-edge.mjs';
import { returnMomentBound } from './aperture-return-moments.mjs';
import { paneTransmission } from '../../src/optical-operations.js';
import { dot, sub, cross, at } from '../../src/mixed/geometry.js';

const eps = Number.EPSILON;
function interval(a, b = a) {
  const pad = 32 * eps * (1 + Math.max(Math.abs(a), Math.abs(b)));
  return [a - pad, b + pad];
}
const add = (a, b) => interval(a[0] + b[0], a[1] + b[1]);
const neg = (a) => [-a[1], -a[0]];
const diff = (a, b) => add(a, neg(b));
function product(a, b) {
  const z = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]];
  return interval(Math.min(...z), Math.max(...z));
}
const divide = (a, b) => (b[0] * b[1] <= 0 ? undefined : product(a, interval(1 / b[1], 1 / b[0])));
const scalar = (a, x) => product(a, [x, x]);
const point = (p) => p.map((x) => [x, x]);
const minus = (a, b) => a.map((v, k) => diff(v, b[k]));
const linear = (p, n) => p.reduce((s, a, k) => add(s, scalar(a, n[k])), [0, 0]);
const abs = (a) => [a[0] * a[1] <= 0 ? 0 : Math.min(...a.map(Math.abs)), Math.max(...a.map(Math.abs))];
const nonnegative = (a) => a.map((x) => Math.max(0, x));
const norm2 = (p) =>
  p.reduce(
    (s, a) => {
      const v = abs(a);
      return add(s, interval(v[0] ** 2, v[1] ** 2));
    },
    [0, 0],
  );
function hull(points) {
  return points[0].map((_, j) =>
    interval(Math.min(...points.map((p) => p[j])), Math.max(...points.map((p) => p[j]))),
  );
}
function surfaceBox(s) {
  if (s.vertices) return { axes: [s.n, s.u, s.v], low: [0, ...s.min], high: [0, ...s.max], center: s.center };
  const h = s.halfSize ?? [s.radius, s.radius, s.radius];
  return {
    axes: s.axes ?? [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ],
    low: h.map((x) => -x),
    high: h,
    center: s.center,
  };
}
// All segments a+t*v in the requested range miss the bounding slab if
// any of the three projected parameter intervals are disjoint.
function misses(a, v, t, shape, end) {
  const p = minus(a, point(shape.center));
  let lo = t[0],
    hi = t[1];
  for (let k = 0; k < 3; k++) {
    const h = linear(p, shape.axes[k]),
      d = linear(v, shape.axes[k]);
    if (end) {
      const q = linear(minus(end, point(shape.center)), shape.axes[k]);
      if (Math.max(h[1], q[1]) < shape.low[k] - 1e-8 || Math.min(h[0], q[0]) > shape.high[k] + 1e-8)
        return true;
    }
    const bound = diff([shape.low[k] - 1e-8, shape.high[k] + 1e-8], h);
    const line = add(h, product([lo, hi], d));
    if (line[1] < shape.low[k] - 1e-8 || line[0] > shape.high[k] + 1e-8) return true;
    const cut = divide(bound, d);
    if (cut) {
      lo = Math.max(lo, cut[0]);
      hi = Math.min(hi, cut[1]);
      if (lo > hi) return true;
    }
  }
  return false;
}
function missesFace(a, b, s) {
  if (!s.sides) return false;
  const side = linear(minus(a, point(s.center)), s.n),
    opposite = linear(minus(b, point(s.center)), s.n);
  const sign = side[0] > 1e-8 && opposite[1] < -1e-8 ? 1 : side[1] < -1e-8 && opposite[0] > 1e-8 ? -1 : 0;
  if (!sign) return false;
  for (const [k, n] of s.sides.entries()) {
    const left = linear(minus(a, point(s.vertices[k])), n),
      right = linear(minus(b, point(s.vertices[k])), n);
    // Signed edge distance at the crossing, multiplied by positive height.
    const height = scalar(diff(product(side, right), product(opposite, left)), sign);
    if (height[1] < -1e-8 * (1 + Math.max(...side.map(Math.abs), ...opposite.map(Math.abs)))) return true;
  }
  return false;
}
function onFace(p, s) {
  return s.sides.every((n, k) => linear(minus(p, point(s.vertices[k])), n)[0] >= 1e-8);
}
function covered(a, d, t, s, end) {
  let n = s.n,
    center = s.center,
    axes,
    limits;
  if (s.fillet) {
    if (!['diffuse', 'glossy'].includes(s.m.kind)) return false;
    // An inscribed central section of the real rounded body. Rays on an
    // exposed cylindrical/spherical limb cannot be proved dark by this test.
    const k = s.halfSize.indexOf(Math.min(...s.halfSize));
    n = s.axes[k];
    axes = [(k + 1) % 3, (k + 2) % 3];
    limits = axes.map((i) => s.halfSize[i] - 0.31 * s.fillet);
  } else if (!s.vertices || s.le || !['diffuse', 'glossy'].includes(s.m.kind)) return false;
  // The shadow of a convex panel beyond either endpoint is convex. If every
  // corner pair crosses its strict interior, every segment between boxes does.
  const vertices = (b) => Array.from({ length: 8 }, (_, j) => b.map((v, k) => v[(j >> k) & 1]));
  const left = vertices(a),
    right = vertices(end);
  const ha = left.map((p) => dot(sub(p, center), n)),
    hb = right.map((p) => dot(sub(p, center), n));
  if (
    (ha.every((v) => v > 1e-7) && hb.every((v) => v < -1e-7)) ||
    (ha.every((v) => v < -1e-7) && hb.every((v) => v > 1e-7))
  ) {
    if (
      left.every((p, i) =>
        right.every((q, j) => {
          const z = at(p, sub(q, p), ha[i] / (ha[i] - hb[j]));
          return axes
            ? axes.every((k, m) => Math.abs(dot(sub(z, center), s.axes[k])) < limits[m] - 1e-7)
            : s.sides.every((a, m) => dot(a, sub(z, s.vertices[m])) > 1e-7);
        }),
      )
    )
      return true;
  }
  const h = divide(linear(minus(point(center), a), n), linear(d, n));
  if (!h || h[0] <= 1e-8 || h[1] >= t[0] - 1e-8) return false;
  const p = a.map((v, k) => add(v, product(h, d[k])));
  return axes
    ? axes.every((j, k) => abs(linear(minus(p, point(center)), s.axes[j]))[1] < limits[k] - 1e-8)
    : onFace(p, s);
}

export function paneBounds(c, ior) {
  if (ior === 1) return [1, 1];
  if (!(ior >= 1)) return [0, 1];
  const ct = interval(
    Math.sqrt(Math.max(0, 1 - (1 - c[0] ** 2) / ior ** 2)),
    Math.sqrt(Math.max(0, 1 - (1 - c[1] ** 2) / ior ** 2)),
  );
  const reflect = (a, b) => {
    const z = abs(divide(diff(a, b), add(a, b)));
    return product(z, z);
  };
  const R = scalar(add(reflect(c, scalar(ct, ior)), reflect(scalar(c, ior), ct)), 0.5);
  return nonnegative(divide(diff([1, 1], R), add([1, 1], R)));
}
// Uniform source coordinates and the area Jacobian require a parallelogram.
export function affineEmitter(s) {
  if (!s?.le || s.vertices?.length !== 4) return false;
  const [a, b, c, d] = s.vertices;
  return a.every((x, k) => x + c[k] === b[k] + d[k]);
}
// Positive-cosine support of a planar reflecting material, including GGX.
// Both the receiver position and the carrier position can span their entire
// faces. This decision does not restrict a path that turns before the carrier.
export function carrierBehindSide(receiver, side, floor) {
  if (
    !receiver?.vertices ||
    !floor?.vertices ||
    ![0, 1].includes(side) ||
    !['diffuse', 'glossy'].includes(receiver.m.kind)
  )
    return false;
  const normal = receiver.n.map((x) => (side ? -x : x));
  return receiver.vertices.every((p) =>
    floor.vertices.every((q) => {
      const pad = 128 * Number.EPSILON * (1 + Math.max(...p.map(Math.abs), ...q.map(Math.abs)));
      return dot(normal, sub(q, p)) < -pad;
    }),
  );
}
export function prepareFloorReturn({
  g,
  lamp,
  gate,
  floor,
  receiver,
  receiverSide = 0,
  floorSide = 0,
  gateCenter,
  half,
  axis,
  travel,
  receiverBox,
}) {
  const start = performance.now(),
    stats = { boxTests: 0, possible: [], opaque: [], mediumTests: 0, ms: 0 };
  if (carrierBehindSide(receiver, receiverSide, floor)) {
    const zero = () => [0, 0, 0];
    return {
      stats: { ...stats, behind: true, ms: performance.now() - start },
      clear: false,
      dark: true,
      bounds: [
        [0, 0],
        [0, 0],
        [0, 0],
      ],
      unitError: zero,
      maximumUnitError: zero(),
      footprint: floor.center.map((_, k) => [
        Math.min(...floor.vertices.map((p) => p[k])),
        Math.max(...floor.vertices.map((p) => p[k])),
      ]),
      read(r, t) {
        if (
          !Number.isFinite(t) ||
          !r.every(Number.isFinite) ||
          t < travel[0] ||
          t > travel[1] ||
          r.some((v, k) => v < receiverBox[k][0] || v > receiverBox[k][1]) ||
          Math.abs(dot(sub(r, receiver.center), receiver.n)) > 1e-8 ||
          receiver.sides.some((n, j) => dot(n, sub(r, receiver.vertices[j])) < 0)
        )
          return;
        return zero();
      },
    };
  }
  if (
    !travel.every(Number.isFinite) ||
    travel[0] > travel[1] ||
    !half.every((h) => Number.isFinite(h) && h > 0) ||
    ![lamp, gate, floor, receiver].every((s) => s?.vertices?.length === 4) ||
    !affineEmitter(lamp) ||
    !receiverBox.every(([lo, hi]) => Number.isFinite(lo) && Number.isFinite(hi) && lo <= hi) ||
    gate.m.kind !== 'thinGlass' ||
    floor.profile ||
    receiver.profile ||
    floor.m.kind !== 'diffuse' ||
    receiver.m.kind !== 'diffuse' ||
    half.some((h) => !(h > 0))
  )
    return;
  if (Math.abs(dot(sub(gateCenter, gate.center), gate.n)) > 1e-10) return;
  // The opening coordinates live on the authored plane. Computing its
  // center by a prior projection can otherwise displace it by one ulp.
  gateCenter = gateCenter.map((v, k) => (Math.abs(gate.n[k]) === 1 ? gate.center[k] : v));
  const q = hull(lamp.vertices.flatMap((v) => travel.map((t) => at(v, axis, t)))),
    x = hull(
      [-1, 1].flatMap((u) =>
        [-1, 1].map((v) => at(at(gateCenter, gate.u, half[0] * u), gate.v, half[1] * v)),
      ),
    ),
    f = floor.n.map((a) => a * (floorSide ? -1 : 1)),
    nr = receiver.n.map((a) => a * (receiverSide ? -1 : 1));
  for (let k = 0; k < 3; k++) if (Math.abs(gate.n[k]) === 1) x[k] = [gateCenter[k], gateCenter[k]];
  if (Math.abs(dot(sub(gateCenter, gate.center), gate.n)) > 1e-10 || !onFace(x, gate)) return;
  const incoming = minus(x, q),
    h = divide(linear(minus(point(floor.center), x), f), linear(incoming, f));
  if (!h || h[0] <= 0 || linear(incoming, f)[1] >= 0) return;
  const p = x.map((v, k) => add(v, product(incoming[k], h)));
  // Each coordinate of the floor intersection is a ratio of multi-affine
  // polynomials with a strictly signed denominator. Its range over the
  // finite source, gate and motion is the hull of its corner values.
  const extent = p.map(() => [Infinity, -Infinity]);
  for (const t of travel)
    for (const v of lamp.vertices)
      for (const a of [-1, 1])
        for (const b of [-1, 1]) {
          const q0 = point(v).map((z, k) => add(z, scalar([t, t], axis[k])));
          const x0 = point(gateCenter).map((z, k) =>
            add(
              add(z, scalar([a * half[0], a * half[0]], gate.u[k])),
              scalar([b * half[1], b * half[1]], gate.v[k]),
            ),
          );
          const d = minus(x0, q0);
          const s = divide(linear(minus(point(floor.center), x0), f), linear(d, f));
          if (!s) return;
          x0.forEach((z, k) => {
            const value = add(z, product(s, d[k]));
            extent[k][0] = Math.min(extent[k][0], value[0]);
            extent[k][1] = Math.max(extent[k][1], value[1]);
          });
        }
  stats.floorProjections = 2 * lamp.vertices.length * 4;
  for (let k = 0; k < 3; k++) p[k] = [Math.max(p[k][0], extent[k][0]), Math.min(p[k][1], extent[k][1])];
  for (let k = 0; k < 3; k++) if (Math.abs(f[k]) === 1) p[k] = [floor.center[k], floor.center[k]];
  const u = minus(receiverBox, p);
  const legs = [
    [x, incoming.map(neg), [1, 1], new Set([gate, lamp]), q],
    [x, incoming, h, new Set([gate, floor]), p],
    [p, u, [1, 1], new Set([floor, receiver]), receiverBox],
  ];
  // On the two interior legs the finite lamp itself is a moving occluder.
  // Separation from its swept hull applies throughout the translation.
  for (const end of [p, receiverBox]) {
    const inside = linear(minus(end, point(gate.center)), gate.n);
    const outside = linear(minus(q, point(gate.center)), gate.n);
    if (!((outside[0] > 0 && inside[1] < 0) || (outside[1] < 0 && inside[0] > 0))) return;
  }
  const onCarrier = onFace(p, floor),
    events = [];
  let clear = onCarrier,
    dark = false;
  for (const [leg, [a, d, t, skip, end]] of legs.entries())
    for (const s of g.shapes) {
      if (skip.has(s)) continue;
      stats.boxTests++;
      if (misses(a, d, [0, t[1]], surfaceBox(s), end) || missesFace(a, end, s)) continue;
      stats.possible.push(s.index);
      events.push({ s, leg, reach: t[0] });
      clear = false;
      if (covered(a, d, t, s, end)) {
        stats.opaque.push(s.index);
        dark = true;
      }
    }
  const area =
    (4 *
      half[0] *
      half[1] *
      Math.hypot(
        ...cross(sub(lamp.vertices[1], lamp.vertices[0]), sub(lamp.vertices[3], lamp.vertices[0])),
      )) /
    Math.PI ** 2;
  const a = norm2(incoming),
    b = norm2(u);
  if (!(a[0] > 0 && b[0] > 0)) return;
  const n1 = nonnegative(linear(incoming, lamp.n)),
    n2 = abs(linear(incoming, gate.n));
  const n3 = nonnegative(linear(u, f)),
    n4 = nonnegative(neg(linear(u, nr)));
  const kernel = scalar(
    product(divide(product(n1, n2), product(a, a)), divide(product(n3, n4), product(b, b))),
    area,
  );
  if (!(n2[0] > 0)) return;
  const paneCos = divide(n2, interval(Math.sqrt(a[0]), Math.sqrt(a[1]))).map((v) => Math.min(1, v));
  const pane = paneBounds(paneCos, gate.m.ior);
  const depth = [0, 0, 0],
    air = [0, 0, 0];
  let homogeneous = true;
  for (const region of g.regions) {
    const box = {
      center: region.center,
      axes: [
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
      ],
      low: region.half.map((v) => -v),
      high: region.half,
    };
    if (legs.every(([a, d, t, , b]) => misses(a, d, [0, t[1]], box, b))) continue;
    if (region.facets || region.ball) {
      stats.unresolvedMedium = region.index;
      homogeneous = false;
      break;
    }
    const low = region.center.map((v, k) => v - region.half[k]),
      high = region.center.map((v, k) => v + region.half[k]);
    const inside = (b) => b.every(([a, z], k) => a >= low[k] && z <= high[k]);
    if (
      ![x, p, receiverBox].every(inside) ||
      !x.some(([a, b], k) => a === b && ((a === low[k] && q[k][1] < a) || (a === high[k] && q[k][0] > a)))
    ) {
      stats.unresolvedMedium = region.index;
      homogeneous = false;
      break;
    }
    region.sigma.forEach((v, k) => (air[k] += v));
  }
  for (const r of g.regions) {
    const shape = {
      center: r.center,
      axes: [
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
      ],
      low: r.half.map((v) => -v),
      high: r.half,
    };
    for (const [s, d, t, , end] of legs) {
      stats.mediumTests++;
      if (misses(s, d, [0, t[1]], shape, end)) continue;
      const maxLength = Math.min(2 * Math.hypot(...r.half), t[1] * Math.sqrt(norm2(d)[1])) + 1e-7;
      r.sigma.forEach((v, k) => (depth[k] += maxLength * v));
    }
  }
  const unit = floor.m.color.map((v, k) => v * receiver.m.color[k] * gate.m.transmittance[k]);
  const panel =
    !dark &&
    onCarrier &&
    events.length === 1 &&
    events[0].leg === 2 &&
    projectedReturnEdge({ lamp, gate, floor, f, half, gateCenter, axis, travel, receiverBox }, events[0].s, {
      add,
      diff,
      minus,
      point,
      linear,
      product,
      scalar,
    });
  if (panel) {
    clear ||= !!panel.clear;
    dark ||= !!panel.dark;
    stats.projectedPanel = panel.stats;
  }
  const fraction =
    panel?.read || (!dark && onCarrier && parallelBand(lamp, gate, gateCenter, half, axis, travel, events));
  const bounds = unit.map((z, k) =>
    dark
      ? [0, 0]
      : [
          clear ? Math.max(0, kernel[0] * z * pane[0] * Math.exp(-depth[k]) * (1 - 1e-10)) : 0,
          kernel[1] * z * Math.min(1, pane[1]) * (1 + 1e-10),
        ],
  );
  const T = depth.map((d) => Math.exp(-0.5 * d) * (pane[0] + Math.min(1, pane[1])) * 0.5);
  const moments =
    (clear || fraction) &&
    homogeneous &&
    returnMomentBound({
      lamp,
      gate,
      floor,
      receiverSideNormal: nr,
      normal: f,
      gateCenter,
      half,
      axis,
      travel,
      receiverBox,
      footprint: p,
      air,
      area,
      unit,
    });
  const error = clear && moments?.midpoint;
  stats.homogeneous = homogeneous;
  stats.smoothBounds = !!moments;
  const maximumUnitError = unit.map((_, k) =>
    dark
      ? 0
      : Math.min(
          bounds[k][1] - bounds[k][0],
          (fraction
            ? Math.min(
                moments?.variation?.[k] ?? Infinity,
                (moments?.midpoint?.[k] ?? Infinity) + 0.5 * (moments?.deviation?.[k] ?? Infinity),
              )
            : moments?.midpoint?.[k]) ?? Infinity,
        ) + (fraction ? ((panel?.areaError ?? 0) + 1e-10) * bounds[k][1] : 0),
  );
  const wholeReceiverBoxInside = onFace(receiverBox, receiver);
  const unitError = (t, r) => {
    if (dark) return [0, 0, 0];
    const coverage = fraction ? fraction(t, r) : 1;
    if (coverage === undefined) return bounds.map((b) => b[1]);
    const areaError = fraction ? (panel?.areaError ?? 0) + 1e-10 : 0;
    const high = Math.min(1, coverage + areaError),
      low = Math.max(0, coverage - areaError);
    const c = Math.max(low, Math.min(high, 0.5));
    return unit.map((_, k) => {
      // Separate the full-domain mean from the covariance of visibility and
      // brightness. Cauchy–Schwarz bounds the latter by sqrt(c(1-c))*sd.
      const covariance =
        moments && fraction
          ? high * moments.midpoint[k] + Math.sqrt(c * (1 - c)) * moments.deviation[k]
          : Infinity;
      const usual =
        coverage *
        Math.min(
          bounds[k][1] - bounds[k][0],
          (fraction ? moments?.variation : moments?.midpoint)?.[k] ?? Infinity,
        );
      return Math.min(usual, covariance) + areaError * bounds[k][1];
    });
  };
  stats.ms = performance.now() - start;
  return {
    stats,
    clear,
    dark,
    bounds,
    error,
    fraction,
    unitError,
    maximumUnitError,
    footprint: p,
    read(r, t, emission = lamp.le) {
      if (
        !Number.isFinite(t) ||
        !r.every(Number.isFinite) ||
        Math.abs(dot(sub(r, receiver.center), receiver.n)) > 1e-8 ||
        t < travel[0] ||
        t > travel[1] ||
        r.some((v, k) => v < receiverBox[k][0] || v > receiverBox[k][1])
      )
        return;
      if (!wholeReceiverBoxInside && receiver.sides.some((a, i) => dot(a, sub(r, receiver.vertices[i])) < 0))
        return;
      if (dark) return [0, 0, 0];
      if (!clear && !fraction) return;
      const visible = fraction ? fraction(t, r) : 1;
      if (visible === undefined) return;
      if (visible === 0) return [0, 0, 0];
      const d = sub(gateCenter, at(lamp.center, axis, t)),
        s = dot(sub(floor.center, gateCenter), f) / dot(d, f);
      const out = sub(r, at(gateCenter, d, s));
      const K =
        (area *
          Math.max(0, dot(d, lamp.n)) *
          Math.abs(dot(d, gate.n)) *
          Math.max(0, dot(out, f)) *
          Math.max(0, -dot(out, nr))) /
        (dot(d, d) ** 2 * dot(out, out) ** 2);
      if (K === 0 && bounds.some((b) => b[1] > 0)) return;
      if (fraction && [n1, n3, n4].some((n) => n[0] === 0)) return;
      const L = Math.sqrt(dot(d, d)),
        l = Math.sqrt(dot(out, out));
      const trans = homogeneous ? paneTransmission(dot(d, gate.n) / L, gate.m.ior) : 0;
      return unit.map(
        (v, k) =>
          visible *
          emission[k] *
          Math.max(
            bounds[k][0],
            Math.min(bounds[k][1], K * v * (homogeneous ? trans * Math.exp(-air[k] * (s * L + l)) : T[k])),
          ),
      );
    },
  };
}
