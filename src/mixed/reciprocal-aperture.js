// Joint projected mass and its first distance moment on finite axial
// sheets. Signed endpoint differences are taken before Beer or feedback.
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  angle,
  pi,
  logRatio,
  beerEnclosure,
} from '../elementary-interval.js';
import { parallelExchange } from './parallel-spatial-return.js';
import { reciprocalReach } from './reciprocal-reach.js';
import { possibleFlightEnd } from './convex-flight-clearance.js';
const zero = I(0),
  one = I(1),
  axes = [0, 1, 2];
const neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y));
const abs = (x) => [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
const sq = (x) => mul(abs(x), abs(x));
const log = (x) => {
  const at = (v) => (v >= 1 ? logRatio(one, I(v), sub(I(v), one)) : neg(logRatio(I(v), one, sub(one, I(v)))));
  return [at(x[0])[0], at(x[1])[1]];
};
const asinhRatio = (x, r, h) => log(div(add(abs(x), r), h));
const signed = (x, sign) => (sign ? neg(x) : x);
const endpoint = (x) => (Array.isArray(x) ? x : I(x));
const ends = (x, y) =>
  [0, 1].flatMap((i) => [0, 1].map((j) => [sub(endpoint(x[i]), endpoint(y[j])), i !== j]));
export function parallelLength(h, Q, P) {
  let length = zero;
  for (const [x, i] of ends(Q[0], P[0]))
    for (const [y, j] of ends(Q[1], P[1])) {
      const a = add(sq(h), sq(x)),
        b = add(sq(h), sq(y)),
        r = sqrt(add(a, sq(y))),
        xy = mul(x, y);
      const omega = angle(div(xy, mul(h, r)));
      const sum = add(mul(abs(y), asinhRatio(y, r, sqrt(a))), mul(abs(x), asinhRatio(x, r, sqrt(b))));
      length = add(length, signed(add(mul(xy, omega), mul(h, sub(sum, r))), i !== j));
    }
  return div(mul(h, length), pi);
}
function parallel(h, Q, P) {
  return { mass: parallelExchange(h, Q, P), length: parallelLength(h, Q, P) };
}
function corner(a2, z) {
  const a = sqrt(a2),
    z2 = sq(z),
    t = add(a2, z2),
    r = sqrt(t);
  // The combined primitive is continuous even at a shared contact.
  // For t <= 1, |t log t| <= sqrt(t), a² asinh(|z|/a) <= a |z|.
  if (t[0] <= 0) {
    if (t[1] > 1) return;
    const m = mul(I(5), r)[1],
      d = mul(I(3), mul(t, r))[1];
    return { mass: [-m, m], length: [-d, d] };
  }
  const phi = a[0] > 0 ? angle(div(z, a)) : [-pi[1] / 2, pi[1] / 2];
  const l = a[0] > 0 ? mul(a2, asinhRatio(z, r, a)) : [0, mul(a, abs(z))[1]];
  // Terms depending on z alone cancel in the two transverse differences.
  const mass = add(mul(I(0.5), mul(sub(z2, a2), log(t))), mul(I(2), mul(mul(a, z), phi)));
  const length = add(div(mul(r, sub(z2, mul(I(2), a2))), I(6)), mul(I(0.5), mul(abs(z), l)));
  return { mass, length };
}
// On perpendicular sheets every transverse pair uses one common
// longitudinal difference. Cancel the signed endpoints before evaluating
// any logarithm or angle. One table covers all competing windows of the
// same constant donor domain, including disconnected projections.
function perpendicular(g, terms, work, corners) {
  const { a, b } = g,
    k = 3 - a - b,
    events = new Map();
  for (const { Q, P, weight } of terms)
    for (const i of [0, 1])
      for (const j of [0, 1]) {
        const u = sub(I(Q[b][i]), P[b]),
          v = sub(I(P[a][j]), Q[a]),
          a2 = add(sq(u), sq(v));
        for (const l of [0, 1])
          for (const h of [0, 1]) {
            const z = sub(I(Q[k][l]), I(P[k][h])),
              s = l !== h;
            // Cancel identical physical endpoints. Two distinct differences can
            // have the same floating enclosure and must retain their uncertainty.
            const key = [Q[b][i], P[a][j], Q[k][l], P[k][h]].join(',');
            const sign = (i !== j) !== s ? -weight : weight;
            const n = (events.get(key)?.n ?? 0) + sign;
            if (!Number.isSafeInteger(n)) return;
            if (n) events.set(key, { a2, z, n });
            else events.delete(key);
          }
      }
  let mass = zero,
    length = zero;
  work.endpoints += events.size;
  for (const { a2, z, n } of events.values()) {
    // Both primitives are even in longitudinal displacement. Reuse
    // interval evaluations only, never cancel distinct physical edges.
    const key = corners && [a2, abs(z)].join(',');
    let t = corners?.get(key);
    if (t) work.sharedCorners = (work.sharedCorners ?? 0) + 1;
    else {
      t = corner(a2, z);
      if (corners && t) corners.set(key, t);
    }
    if (!t) return;
    mass = add(mass, scale(t.mass, n));
    length = add(length, scale(t.length, n));
  }
  const reverse = g.sign * g.donorSign < 0;
  return { mass: div(signed(mass, reverse), mul(I(4), pi)), length: div(signed(length, reverse), pi) };
}
function moments(g, terms, work, corners) {
  if (g.a !== g.b) return perpendicular(g, terms, work, corners);
  let mass = zero,
    length = zero;
  work.endpoints += 16 * terms.length;
  for (const { Q, P, weight } of terms) {
    const value = parallel(
      g.height(P),
      g.uv.map((j) => Q[j]),
      g.uv.map((j) => P[j]),
    );
    mass = add(mass, scale(value.mass, weight));
    length = add(length, scale(value.length, weight));
  }
  return { mass, length };
}
export { moments as jointApertureMoments };
export function apertureMoments(g, Q, P) {
  return moments(g, [{ Q, P, weight: 1 }], { endpoints: 0 });
}

const width = (q) => sub(I(q[1]), I(q[0]));
const area = (box, axis) => axes.reduce((s, j) => (j === axis ? s : mul(s, width(box[j]))), one);
const clip = (a, b) => a.map(([l, h], j) => [Math.max(l, b[j][0]), Math.min(h, b[j][1])]);
const positive = (box, axis) => box.every(([l, h], j) => j === axis || h > l);
const scale = (x, v) => (v ? mul(x, I(v)) : zero);
const lowerProduct = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
const upperProduct = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);

// f is the disjoint lower illumination, b the finite receiving aperture.
// For the reciprocal kernel K restricted to the common visibility union,
// m=<f,Kb>. Normalize f K b to a probability on the two landing positions.
// The stationary alternating walk has this same joint marginal at every
// step. Jensen on its likelihood ratio and nonnegative relative entropy
// against f²/||f||² and b²/||b||² give, for EACH n >= 0,
// <f,K(K* K)^n b> >= m (m²/(||f||² ||b||²))^n.
// Both surface albedos multiply every additional round trip.
export function reciprocalAperture(g, support, drive, aperture, albedo, other, sigma) {
  const targetArea = area(aperture, g.b);
  if (!(targetArea[0] > 0)) return;
  const totals = axes.map(() => ({ mass: zero, length: zero, norm: zero }));
  const work = { endpoints: 0 };
  let far = 0,
    terms = 0;
  for (const { box, unit } of drive) {
    const A = area(box, g.a);
    for (const c of axes)
      if (unit[c]) totals[c].norm = add(totals[c].norm, scale(scale(A, unit[c]), unit[c]));
    const pieces = [];
    for (const window of support.rows) {
      const Q = clip(box, window.source),
        P = clip(aperture, window.target);
      if (!positive(Q, g.a) || !positive(P, g.b)) continue;
      pieces.push({ Q, P, weight: window.weight });
      terms++;
      far = Math.max(far, sqrt(Q.reduce((s, q, j) => add(s, sq(sub(q, P[j]))), zero))[1]);
    }
    if (!pieces.length) continue;
    const value = moments(g, pieces, work);
    if (!value) return;
    const { mass, length } = value;
    for (const c of axes)
      if (unit[c]) {
        totals[c].mass = add(totals[c].mass, scale(mass, unit[c]));
        totals[c].length = add(totals[c].length, scale(length, unit[c]));
      }
  }
  const reach = reciprocalReach(g, support.open, drive, aperture, albedo, other, sigma);
  const channels = totals.map(({ mass, length, norm }, c) => {
    if (!reach[c].reachable) return { first: zero, all: zero, ratio: 0 };
    // D is the maximum possible length. Jensen bounds mean transmission
    // below, the secant over [0,D] bounds it above in homogeneous air.
    const mean = mass[0] > 0 ? Math.min(far, div(length, mass)[1]) : far;
    const T = beerEnclosure(mul(sigma[c], I(Math.max(0, mean)))[1]);
    const direct = lowerProduct(Math.max(0, mass[0]), T[0]);
    // The same stationary walk argument applies to the whole odd
    // crossing operator K(K* K)^j. It is positive and reciprocal.
    const bridge = div(I(reach[c].lower), I(albedo[c]))[0];
    const m = reach[c].order === 1 ? direct : Math.max(0, bridge);
    const decay = sub(one, beerEnclosure(Math.max(0, mul(sigma[c], I(far))[0])));
    const lost = far ? div(mul(decay, I(Math.max(0, length[0]))), I(far)) : zero;
    const high = Math.max(0, sub(mass, lost)[1]);
    const gain = mul(I(albedo[c]), I(other[c]));
    const denominator = mul(norm, targetArea);
    const ratio = m && denominator[0] > 0 ? Math.max(0, div(mul(gain, sq(I(m))), denominator)[0]) : 0;
    const raw = div(scale([direct, high], albedo[c]), targetArea);
    const first = terms ? [Math.max(0, raw[0]), Math.max(0, raw[1])] : zero;
    // Schur bound by the common facing hemisphere. Perpendicular sheets
    // each see at most half. Every later flight can use the complete sheets.
    const tau = I(g.a === g.b ? 1 : 0.5);
    const q = mul(gain, sq(tau)),
      gap = sub(one, q);
    const later = upperProduct(albedo[c], mul(sqrt(div(norm, targetArea)), tau)[1]);
    const tail = q[1] <= 0 ? 0 : gap[0] > 0 ? upperProduct(later, div(q, gap)[1]) : Infinity;
    const seed = reach[c].order === 1 ? first[0] : div(I(reach[c].lower), targetArea)[0];
    const low = ratio < 1 ? div(I(seed), sub(one, I(ratio)))[0] : seed;
    return { mass, length, mean, ratio, first, all: [Math.max(0, low), add(I(first[1]), I(tail))[1]] };
  });
  return { terms, endpoints: work.endpoints, targetArea, reach, channels };
}

// Every earlier paired return is already inside this finite aperture
// integral. A new receiver needs only a visibility condition and extrema
// of its last-flight density across the aperture.
export function onwardAperture(g, box, collection, color, sigma) {
  const uv = axes.filter((j) => j !== g.b);
  const masks = g.blocks.map((o) => possibleFlightEnd(box, g.targetBox, o, uv)).filter(Boolean);
  const depth = mul(I(g.sign), sub(box[g.b], g.targetBox[g.b]));
  const power = collection.channels.map((v, c) =>
    lowerProduct(color[c], lowerProduct(collection.targetArea[0], v.all[0])),
  );
  return {
    masks: masks.length,
    lower(cell) {
      if (
        !Array.isArray(cell) ||
        cell.length !== 3 ||
        !cell.every(
          (r, j) =>
            Array.isArray(r) &&
            r.length === 2 &&
            r.every(Number.isFinite) &&
            r[0] <= r[1] &&
            r[0] >= g.targetBox[j][0] &&
            r[1] <= g.targetBox[j][1],
        )
      )
        return;
      const height = g.height(cell);
      if (
        depth[0] <= 0 ||
        height[0] <= 0 ||
        masks.some((m) => uv.every((j, i) => cell[j][0] <= m[i][1] && cell[j][1] >= m[i][0]))
      )
        return [0, 0, 0];
      const t = box.reduce((s, r, j) => add(s, sq(sub(r, cell[j]))), zero)[1];
      const k = div(mul(height, depth), mul(pi, sq(I(t))))[0];
      const d = sqrt(I(t));
      return power.map((v, c) => lowerProduct(lowerProduct(v, k), beerEnclosure(mul(sigma[c], d)[1])[0]));
    },
  };
}
