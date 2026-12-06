// A parallel sweep is monic quadratic in one lateral displacement.
// Preserve that variable through outgoing occlusion. All incoming
// span operations are on the other coordinate and finish at setup.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { possibleFlightEnd, flightRange } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
import { dominance } from './spatial-landing.js';
const neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b)),
  sq = (a) => mul(a, a),
  mid = ([l, h]) => l / 2 + h / 2;
const O = I(0),
  E = I(1);
const signed = (a, b, s) => mul(sub(a, b), I(s));
const far = (a, b) => {
  const q = sub(a, b);
  return sq(I(Math.max(-q[0], q[1])));
};
// Choose one depth interval by projected extent. Any choice must
// still satisfy ALL remaining lateral constraints at every read.
export function slidingLaunch(target, H, x, z, left, right, sigma, g, ranges, dest, color, counts) {
  if (!g.blocks) return;
  const axial = g.b === z;
  const A = target.slice(),
    Y = g.targetBox.map((v, j) => (j === g.b ? v : [Math.max(v[0], dest[j][0]), Math.min(v[1], dest[j][1])]));
  if (Y.some(([l, h], j) => j !== g.b && l >= h)) return;
  if (ranges)
    g.uv.forEach((j, k) => (A[j] = [Math.max(A[j][0], ranges[k][0]), Math.min(A[j][1], ranges[k][1])]));
  const height = (cell) => signed(cell[g.a], g.plane, g.donorSign);
  const h = mid(height(Y));
  if (!(h > 0)) return;
  if (g.a === g.b && !(signed(g.plane, Y[g.b], g.sign)[0] > 0)) return;
  if (g.a !== g.b) {
    const v = A[g.b],
      p = Y[g.b];
    A[g.b] = g.sign > 0 ? [Math.max(v[0], add(p, O)[1]), v[1]] : [v[0], Math.min(v[1], add(p, O)[0])];
    if (signed(A[g.b], p, g.sign)[0] < 0) return;
  }
  if (!(A[x][0] < A[x][1])) return;
  const P = axial ? Y[z] : I(mid(Y[z])),
    W = I(2 * h),
    D = W[0] * (1 - 2 ** -40);
  A[z] = [Math.max(A[z][0], P[1] - D), Math.min(A[z][1], P[0] + D)];
  if (!(A[z][0] < A[z][1])) return;
  // A shadow sweeping the entire depth need not do so at each height.
  // Use the central height only to choose an aperture. All blockers,
  // including these, are independently tested over every requested cell.
  const axis = Y.slice();
  axis[g.a] = I(mid(Y[g.a]));
  const holes = [];
  for (const o of g.blocks) {
    let m = possibleFlightEnd(Y, A, o, [x, z]);
    const small = (q) => q && q[1][1] - q[1][0] < (A[z][1] - A[z][0]) / 2;
    if (small(m)) holes.push(m[1]);
    else if (m && axial) {
      m = possibleFlightEnd(axis, A, o, [x, z]);
      if (!small(m)) {
        // A shallow projection from the receiving plane can sweep all
        // depths at contact. Reserve clearance in depth if that costs
        // less physical extent than escaping the same obstacle sideways.
        const edge = signed(o[z], P, g.sign)[1];
        const cut = Math.sqrt(Math.max(0, edge * signed(A[z], P, g.sign)[1]));
        if (cut > 0 && cut < o[x][1] - o[x][0] && cut < signed(A[z], P, g.sign)[1]) {
          const end = mid(P) + g.sign * cut;
          holes.push(g.sign > 0 ? [A[z][0], end] : [end, A[z][1]]);
        }
        continue;
      }
      const edge = signed(m[1], P, g.sign)[1];
      // Balance multiplicative room for a moving shadow and for light.
      const cut = mid(P) + g.sign * Math.sqrt(Math.max(0, edge * signed(A[z], P, g.sign)[1]));
      holes.push(g.sign > 0 ? [m[1][0], cut] : [cut, m[1][1]]);
    }
  }
  const gaps = openIntervals(...A[z], holes);
  if (!gaps.length) return;
  A[z] = gaps.reduce((a, b) => (b[1] - b[0] > a[1] - a[0] ? b : a));
  const Z = signed(A[z], P, g.sign);
  if (!(Z[0] >= (axial ? 0 : -W[0]) && Z[1] <= W[0])) return;
  const stops = [];
  for (const o of g.blocks) {
    const t = flightRange(Y, A, o);
    if (!t || t[1] <= 0 || t[0] >= 1) continue;
    // For an obstruction at fraction t from receiver to launch,
    // X=edge+(edge-Yx)*(1-t)/t. Also (1-t)/t=d/(h-d)
    // where d is obstacle depth from the emitting plane. Keep h live.
    const d = signed(o[g.a], g.plane, g.donorSign);
    // d = (1-t) h. This gives a physical height band in which
    // the obstacle can overlap this depth interval at all.
    const r = sub(E, t);
    const band = [
      r[1] > 0 ? div(I(Math.max(0, d[0])), I(r[1]))[0] : 0,
      r[0] > 0 ? div(I(d[1]), I(r[0]))[1] : Infinity,
    ];
    stops.push({
      d,
      edges: o[x],
      band,
      near: div(sub(E, I(t[1])), I(t[1]))[0],
      far: t[0] > 0 ? div(sub(E, I(t[0])), I(t[0]))[1] : Infinity,
    });
  }
  const ends = [left, right].map((F) => A[z].map(F));
  const [L, U] = target[x].map(I),
    span = sub(U, L);
  const far2 = [0, 1, 2].reduce((a, j) => add(a, far(Y[j], A[j])), O);
  const rows = color.map((rho, c) => {
    const [p, q] = ends.map(([a, b]) => b[c].map((v, k) => sub(v, a[c][k])));
    if (!rho || p.length !== 8) return;
    // Weight by B(1-B/W), B=s(Z-P). Keep E[g] as well.
    const m = [...p.slice(0, 4), p[6]],
      r = [p[4], p[5], p[7]],
      s = [q[4], q[5], q[7]];
    const B = (v) => v.slice(1).map((a, k) => signed(a, mul(P, v[k]), g.sign));
    const tilt = (v) => {
      const a = B(v);
      return B(a).map((b, k) => (axial ? sub(a[k], div(b, W)) : sub(v[k], div(b, sq(W)))));
    };
    const [M, N, T] = tilt(m),
      Q = axial ? sub(M, div(B(tilt(m))[0], W)) : tilt(tilt(m))[0];
    if (!(M[0] > 0 && Q[0] > 0)) return;
    const mean = div(N, M),
      variance = sub(div(T, M), sq(mean));
    const lo = div(tilt(r)[0], M),
      hi = div(tilt(s)[0], M);
    // Both distances bounded over all allowed launch intervals.
    const maxD = add(sq(H), I(Math.max(lo[1], hi[1])));
    const a = I(sqrt(maxD)[1]),
      b = I(sqrt(far2)[1]),
      k = I(sigma[c][1]);
    const beer = beerEnclosure(mul(k, add(a, b))[1]);
    // e^(-k(sqrt D+sqrt V)) >= e^(-k(a+b)) times its
    // supporting affine factor in both squared distances.
    const half = mul(k, I(0.5)),
      base = add(E, mul(half, add(a, b))),
      first = div(half, a),
      last = div(half, b);
    const power = div(mul(mul(I(rho), H), mul(beer, sq(M))), mul(pi, Q));
    if (power[0] > 0 && [...mean, ...variance, ...lo, ...hi].every(Number.isFinite))
      return { mean, variance, lo, hi, power, base, first, last };
  });
  if (!rows.some(Boolean)) return;
  counts.slidingLaws = (counts.slidingLaws ?? 0) + 1;
  counts.slidingStops = (counts.slidingStops ?? 0) + stops.length;
  const shape = { axis: g.a, sign: g.donorSign, plane: g.plane };
  function evaluate(cell, work, point) {
    const h = height(cell);
    if (!(h[0] > 0)) return;
    // Select a fixed subinterval for the entire queried physical cell.
    let l = Math.max(A[x][0], mid(cell[x]) - (g.b === x ? 1.5 : 1) * mid(h)),
      u = Math.min(A[x][1], mid(cell[x]) + (g.b === x ? 1.5 : 1) * mid(h));
    for (const stop of stops) {
      if (work) work.slidingSigns = (work.slidingSigns ?? 0) + 1;
      if (h[1] < stop.band[0] || h[0] > stop.band[1]) continue;
      const den = sub(h, stop.d);
      if (den[1] <= 0) continue;
      const near = Math.max(0, stop.near, div(I(Math.max(0, stop.d[0])), I(den[1]))[0]);
      const far = den[0] > 0 ? Math.min(stop.far, div(I(stop.d[1]), den)[1]) : stop.far;
      if (near > far) continue;
      const limit = (side) => {
        const edge = I(stop.edges[+(side < 0)]),
          b = signed(edge, cell[x], side);
        const ratio = b[0] >= 0 ? near : far;
        return Number.isFinite(ratio) ? add(mul(I(side), edge), mul(I(ratio), I(b[0])))[0] : -Infinity;
      };
      const left = Math.min(u, limit(1)),
        right = Math.max(l, -limit(-1));
      if (left - l > u - right) u = left;
      else l = right;
      if (!(l < u)) return;
    }
    if (!(l < u)) return;
    const width = sub(I(u), I(l)),
      C = mul(add(I(l), I(u)), I(0.5)),
      uniform = div(sq(width), I(12));
    const cosine = axial ? E : signed(g.b === x ? C : g.plane, Y[g.b], g.sign);
    if (!(cosine[0] > 0)) return;
    // The affine cosine shifts the uniform mean by sign*variance/mean height.
    const shift = g.b === x ? div(mul(I(g.sign), uniform), cosine) : O;
    const X = add(C, shift),
      V = sub(uniform, sq(shift)),
      t = div(sub(X, L), span);
    const correction = sub(mul(sub(X, L), sub(U, X)), V);
    const laws = rows.map((q) => {
      if (!q) return;
      const D = add(sq(H), sub(add(mul(sub(E, t), q.lo), mul(t, q.hi)), correction));
      if (!(D[1] > 0)) return;
      const distance = add(
        add(V, q.variance),
        add(sq(h), add(sq(sub(cell[x], X)), sq(sub(cell[z], q.mean)))),
      );
      const factor = sub(q.base, add(mul(q.first, D), mul(q.last, distance)))[0];
      const gain = div(mul(mul(q.power, mul(width, cosine)), I(factor > 1 ? factor : 1)), sq(I(D[1])))[0];
      if (point) {
        const value = div(mul(h, I(gain)), sq(I(distance[1])))[0];
        return distance[1] > 0 && Number.isFinite(value) ? Math.max(0, value) : 0;
      }
      const center = A.slice();
      center[x] = I(mid(X));
      center[z] = I(mid(q.mean));
      center[g.a] = I(mid(g.plane));
      const mean = A.slice();
      mean[x] = X;
      mean[z] = q.mean;
      mean[g.a] = g.plane;
      let v = add(V, q.variance);
      for (const j of [0, 1, 2])
        v = add(v, mul(sub(mean[j], center[j]), sub(add(mean[j], center[j]), mul(I(2), cell[j]))));
      if (gain > 0 && Number.isFinite(gain + v[1]) && v[1] > 0)
        return { box: cell, center, v: I(v[1]), height: shape, gain };
    });
    if (point) return laws.map((v) => v ?? 0);
    const first = laws.find(Boolean);
    if (!first) return;
    const common = { ...first, gain: 1 };
    return {
      ...common,
      power: laws.map((q) => (!q ? 0 : q === first ? q.gain : (dominance(common, q) ?? 0))),
    };
  }
  // A further receiver may see an aperture across which there is no
  // common launch. Only departure may narrow that aperture. Its result
  // carries the reduced box into the next spatial integral.
  const events = stops
    .flatMap((stop) => stop.band.filter(Number.isFinite).map((v) => add(g.plane, I(g.donorSign * v))))
    .sort((a, b) => a[0] - b[0]);
  function departure(cell, work) {
    const common = evaluate(cell, work, false);
    if (common || !events.length) return common;
    const [l, h] = cell[g.a],
      spans = [];
    let start = l;
    for (const event of events) {
      if (event[1] < l || event[0] > h) continue;
      // Move inside a strict height comparison. Every candidate is
      // checked again, including the full lateral span and roundoff.
      const end = add(add(event, O), O)[0];
      if (start < end) spans.push([start, end]);
      start = Math.max(start, add(add(event, O), O)[1]);
    }
    if (start < h) spans.push([start, h]);
    spans.sort((a, b) => b[1] - b[0] - (a[1] - a[0]));
    for (const span of spans) {
      if (span[0] === l && span[1] === h) continue;
      const box = cell.slice();
      box[g.a] = span;
      work.heightTrials = (work.heightTrials ?? 0) + 1;
      const law = evaluate(box, work, false);
      if (law) {
        work.heightLaunches = (work.heightLaunches ?? 0) + 1;
        return law;
      }
    }
  }
  return {
    box: Y,
    departure,
    restrict: (cell, work) => evaluate(cell, work, false),
    pointLower: (cell, work) => evaluate(cell, work, true) ?? [0, 0, 0],
  };
}
