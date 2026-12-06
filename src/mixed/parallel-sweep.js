import { slidingLaunch } from './sliding-launch.js';
import { affineLaunch } from './affine-launch.js';
import { weightedAperture } from './weighted-aperture.js';
// Between parallel diffuse sheets, let t be the fraction of the flight
// from recipient to donor at a possible obstruction. Its lateral donor
// intercept is Z+(edge-Z)/t. Restrict t using all three dimensions.
// Integrate the same disjoint positive incident measures as jointSheetDrive.
// The exposed width is affine and its squared flight moment is cubic in Z.
// In the other receiver coordinate X the normalized moment is monic
// quadratic. Two endpoint polynomials determine it over the whole sheet.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { flightFrames } from './flight-frames.js';
import { flightRange } from './convex-flight-clearance.js';
import { shadowGaps } from './strip-shadow.js';
import { stripMeasure, restrict, product } from './strip-measure.js';
import { prefix } from './strip-transfer.js';
import { finish, dominance, readCommon } from './spatial-landing.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a),
  O = I(0),
  one = I(1),
  rgb = [0, 1, 2];
export function parallelSweep(a, b, g, blocks, drive, color, sigma, work, shared) {
  if (g.a !== g.b) return;
  const inner = (d) => d.qbox.map(([l, h], j) => (j === d.axis ? d.box[j] : [I(l)[1], I(h)[0]]));
  const target = inner(b),
    box = inner(a),
    j = g.a;
  const H = mul(I(g.donorSign), sub(target[j], box[j]));
  if (!(H[0] > 0 && g.sign === -g.donorSign)) return;
  const x = drive.rows.find((r) => r.exposure)?.exposure.x ?? g.uv[0],
    z = 3 - j - x;
  for (const o of blocks) {
    if (o[j][0] > target[j][1] || o[j][1] < target[j][0]) continue;
    const cuts = g.uv
      .flatMap((k) => {
        const [l, h] = target[k],
          [p, q] = o[k];
        if (p <= l && q >= l && q < h) return [[k, [add(I(q), O)[1], h], (q - l) / (h - l)]];
        if (q >= h && p <= h && p > l) return [[k, [l, add(I(p), O)[0]], (h - p) / (h - l)]];
        return [];
      })
      .sort((p, q) => p[2] - q[2]);
    if (cuts.length) target[cuts[0][0]] = cuts[0][1];
  }
  if (g.uv.some((k) => target[k][1] <= target[k][0])) return;
  const inputs = [],
    oriented = flightFrames(blocks);
  for (const r of drive.rows) {
    // A missing exposure integral cannot be replaced by unit density.
    if (r.exposure && (r.exposure.x !== x || !(r.exposure.moments?.length >= 3))) continue;
    const [l, h] = r.box[x],
      w = sub(I(h), I(l)),
      e = r.exposure?.moments;
    const m = e ? e[0] : w;
    if (!(m[0] > 0)) continue;
    const shift = e ? div(e[1], m) : div(w, I(2)),
      mean = add(I(l), shift),
      v = e ? sub(div(e[2], m), sq(shift)) : div(sq(w), I(12));
    const power = rgb.map((c) => div(mul(m, mul(I(color[c]), mul(I(r.channels[c][0][0]), H))), pi));
    const stops = [];
    for (const o of oriented) {
      work.flights++;
      if (o.local) work.oriented = (work.oriented ?? 0) + 1;
      const t = flightRange(target, r.box, o);
      if (t && t[1] > 0 && t[0] < 1) stops.push({ d: t, z: o[z] });
    }
    const depth = target[x].map((t) => add(v, sq(sub(mean, I(t)))));
    // At every receiver coordinate, projection preserves inclusion of
    // (flight fraction, lateral position) sets. Drop only contained
    // rectangles, breaking identical ties by order. This is a union of
    // possible shadows, never a subtraction of positive source rows.
    const covers = ([l, h], [a, b]) => l <= a && h >= b;
    const nested = (p, q) => covers(p.d, q.d) && covers(p.z, q.z);
    const keep = stops.filter(
      (p, i) =>
        !stops.some((q, j) => {
          if (i === j) return false;
          work.containment = (work.containment ?? 0) + 1;
          return nested(q, p) && (j < i || !nested(p, q));
        }),
    );
    work.omitted = (work.omitted ?? 0) + stops.length - keep.length;
    inputs.push([r.box[z], keep, power, depth]);
  }
  const key = shared && JSON.stringify(['parallel', target[z], inputs]);
  const reusable = key && !key.includes('null');
  let cells = reusable && shared.get(key);
  if (cells) work.sharedSpans += cells[0].length;
  else {
    const gaps = [];
    // Several physically different exposure profiles may project the
    // same stops. Keep only this construction's geometry in the map.
    const openings = new Map();
    for (const [range, stops, power, depth] of inputs) {
      const k = JSON.stringify([range, stops]);
      let spans = openings.get(k);
      if (!spans) {
        spans = shadowGaps([1, 1], range, target[z], stops, work);
        openings.set(k, spans);
      } else work.repeated = (work.repeated ?? 0) + 1;
      for (const q of spans) gaps.push({ ...q, power, depth });
    }
    if (!gaps.length) return;
    cells = [0, 1].map((i) =>
      stripMeasure(
        target[z],
        gaps.map((q) => ({ ...q, depth: q.depth[i] })),
      ),
    );
    if (reusable) shared.set(key, cells);
    work.spans += cells[0].length;
  }
  work.relations++;
  const height = { axis: j, plane: box[j], sign: g.donorSign };
  // At fixed lateral coordinate the depth moment divided by mass is
  // monic quadratic in receiver x. Subtract any common monic square,
  // interpolate the affine remainder at the two true physical endpoints.
  const [L, U] = target[x],
    W = sub(I(U), I(L));
  function radial(cell, counts = {}) {
    if (!target.every(([l, h], i) => l <= cell[i][0] && cell[i][0] <= cell[i][1] && cell[i][1] <= h)) return;
    const [a, b] = cell[z],
      C = I((cell[x][0] + cell[x][1]) / 2),
      Z = I((a + b) / 2);
    const cut = (t) => div(sub(I(t), I(L)), W);
    const min = [Infinity, Infinity, Infinity],
      max = [0, 0, 0];
    let lo = 0,
      hi = cells[0].length;
    while (lo < hi) {
      const mid = (lo + hi) >> 1;
      if (cells[0][mid].h < a) lo = mid + 1;
      else hi = mid;
    }
    for (let i = lo; i < cells[0].length; i++) {
      const { l, h, values } = cells[0][i];
      if (l > b) break;
      const p = Math.max(l, a),
        q = Math.min(h, b);
      counts.spans = (counts.spans ?? 0) + 1;
      for (const c of rgb) {
        const M = restrict(values[c].slice(0, 2), l, h, p, q),
          D = product(M, [one, one, one]);
        min[c] = Math.min(min[c], M[0][0], M[1][0]);
        if (!(min[c] > 0 && D.every((t) => t[0] > 0))) {
          min[c] = 0;
          continue;
        }
        const u = sub(I(p), Z),
          v = sub(I(q), Z),
          Q = product(M, [sq(u), mul(u, v), sq(v)]);
        const R = [];
        for (const k of [0, 1]) {
          const f = restrict(cells[k][i].values[c].slice(2), l, h, p, q),
            s = sq(sub(I(k ? U : L), C));
          R[k] = f.map((n, t) => sub(sub(n, mul(s, D[t])), Q[t]));
        }
        for (const y of cell[x]) {
          const t = cut(y);
          for (let k = 0; k < 4; k++)
            max[c] = Math.max(max[c], div(add(mul(sub(one, t), R[0][k]), mul(t, R[1][k])), D[k])[1]);
        }
      }
      if (h >= b) break;
    }
    if (!max.every(Number.isFinite)) return;
    const V = Math.max(...max),
      v = I(V);
    const far = add(add(v, sq(H)), add(sq(sub(cell[x], C)), sq(sub(cell[z], Z))));
    const power = rgb.map((c) =>
      min[c] > 0 && Number.isFinite(min[c]) && max[c] <= V
        ? Math.max(0, mul(I(min[c]), beerEnclosure(mul(sigma[c], sqrt(far))[1]))[0])
        : 0,
    );
    if (!power.some(Boolean)) return;
    const center = box.slice();
    center[x] = C;
    center[z] = Z;
    return { box: cell, height, center, v, gain: 1, power };
  }
  // A point needs just one physical span. Prepare Beer bounds over the
  // donor and receiver. Interval reads and onward use the same moments.
  // Use the actual drive hull, including any outward rounding at a
  // sheet edge. The inner receiver extent only limits where we read.
  const far = g.uv.reduce((d, k) => {
    const span = drive.rows.reduce(
      ([l, h], r) => [Math.min(l, r.box[k][0]), Math.max(h, r.box[k][1])],
      box[k],
    );
    return add(d, sq(sub(target[k], span)));
  }, sq(H));
  // exp(-sigma*r) lies above its tangent for every r. Use one
  // physical reference length between the extreme path lengths.
  // The lower at the farthest possible distance remains valid too.
  const ref = I((H[0] + sqrt(far)[1]) / 2);
  const beer = sigma.map((s) => ({
    floor: beerEnclosure(mul(s, sqrt(far))[1])[0],
    at: beerEnclosure(mul(s, ref)[1]),
    slope: I(s[1]),
  }));
  function read(cell, counts = {}) {
    if (!target.every(([l, h], i) => l <= cell[i][0] && cell[i][1] <= h)) return [0, 0, 0];
    if (g.uv.some((k) => cell[k][0] !== cell[k][1])) {
      const law = radial(cell, counts);
      return law ? readCommon(law, cell, counts) : [0, 0, 0];
    }
    const Z = cell[z][0],
      X = cell[x];
    let lo = 0,
      hi = cells[0].length - 1;
    while (lo < hi) {
      const m = (lo + hi) >> 1;
      if (cells[0][m].h < Z) lo = m + 1;
      else hi = m;
    }
    counts.parallelReads = (counts.parallelReads ?? 0) + 1;
    const { l, h, values } = cells[0][lo];
    const t = div(sub(I(Z), I(l)), sub(I(h), I(l))),
      u = sub(one, t);
    const v = div(sub(X, I(L)), W),
      w = sub(one, v),
      correction = mul(sub(X, I(L)), sub(I(U), X));
    const basis = [mul(sq(u), u), mul(I(3), mul(sq(u), t)), mul(I(3), mul(u, sq(t))), mul(sq(t), t)];
    return rgb.map((c) => {
      const M = add(mul(u, values[c][0]), mul(t, values[c][1]));
      if (!(M[0] > 0)) return 0;
      const [A, B] = cells.map((rows) =>
        basis.reduce((s, k, i) => add(s, mul(k, rows[lo].values[c][2 + i])), O),
      );
      const D = add(sq(H), sub(div(add(mul(w, A), mul(v, B)), M), correction));
      if (!(D[1] > 0 && Number.isFinite(D[1]))) return 0;
      const { floor, at, slope } = beer[c];
      const tangent = mul(at, add(one, mul(slope, sub(ref, sqrt(I(D[1]))))));
      const attenuation = I(Math.max(floor, tangent[0]));
      return Math.max(0, div(mul(attenuation, mul(H, M)), sq(I(D[1])))[0]);
    });
  }
  // The same density works for projection by any next sheet. Weight by
  // its affine height BEFORE taking expectations. M is independent of X.
  // R(X) interpolates its two endpoints minus M*(X-L)*(U-X).
  // This identity also integrates apertures whose minimum supply is zero.
  const [left, right] = cells.map((v) => prefix(v, shared, true, work));
  function collect(source, next, counts = {}) {
    const clip = (k) => [Math.max(source[k][0], target[k][0]), Math.min(source[k][1], target[k][1])];
    const A = clip(x),
      B = clip(z);
    if (!(A[0] < A[1] && B[0] < B[1])) return;
    let px = one,
      qx = O,
      pz = one,
      qz = O;
    if (next) {
      const k = next.b,
        S = I(next.sign),
        plane = next.targetBox[k];
      const near = (k === x ? A : k === z ? B : target[j])[+(next.sign < 0)];
      if (mul(S, sub(I(near), plane))[0] < 0 && !plane.every((t) => t === near)) return;
      if (k === x) {
        px = mul(I(-next.sign), plane);
        qx = S;
      } else if (k === z) {
        pz = mul(I(-next.sign), plane);
        qz = S;
      } else px = mul(S, sub(target[j], plane));
    }
    const width = sub(I(A[1]), I(A[0])),
      mid = div(add(I(A[0]), I(A[1])), I(2)),
      variance = div(sq(width), I(12));
    const h = add(px, mul(qx, mid));
    if (!(h[0] > 0)) return;
    const shift = div(mul(qx, variance), h),
      X = add(mid, shift),
      V = sub(variance, sq(shift));
    const t = div(sub(X, I(L)), W),
      correction = sub(mul(sub(X, I(L)), sub(I(U), X)), V);
    const ends = [left, right].map((F) => B.map(F));
    counts.parallelCuts = (counts.parallelCuts ?? 0) + 1;
    return rgb.map((c) => {
      const P = (k, i) => {
        const [a, b] = ends[k],
          moment = (n) => sub(b[c][n], a[c][n]);
        return add(mul(pz, moment(i)), mul(qz, moment(i + 1)));
      };
      const mass = P(0, 0);
      if (!(mass[0] > 0)) return;
      const R = add(mul(sub(one, t), P(0, 4)), mul(t, P(1, 4)));
      const D = add(sq(H), sub(div(R, mass), correction));
      if (!(D[1] > 0 && Number.isFinite(D[1]))) return;
      const attenuation = beerEnclosure(mul(sigma[c], sqrt(I(D[1])))[1]);
      const power = div(mul(mul(mul(mul(width, h), mass), H), attenuation), sq(I(D[1])));
      if (!(power[0] > 0 && Number.isFinite(power[0]))) return;
      const mean = target.slice(),
        Z = div(P(0, 1), mass);
      mean[x] = X;
      mean[z] = Z;
      return { power, mean, variance: add(V, sub(div(P(0, 2), mass), sq(Z))) };
    });
  }
  function send(source, next, destination, color, _sigma, counts = {}) {
    const terms = collect(source, next, counts);
    if (!terms) return;
    const height = { axis: next.a, sign: next.donorSign, plane: next.plane };
    const laws = terms.map((q, c) =>
      q && color[c]
        ? finish(destination, height, q.mean, q.variance, div(mul(q.power, I(color[c])), pi), sigma[c])
        : undefined,
    );
    const first = laws.find(Boolean);
    if (!first) return;
    const common = { ...first, gain: 1 };
    return { ...common, power: laws.map((q) => (q === first ? q.gain : (dominance(common, q) ?? 0))) };
  }
  send.launch = (ranges, counts, lateral = false) => {
    const source = lateral ? target.slice() : ranges;
    if (lateral && ranges)
      g.uv.forEach((j, k) => {
        source[j] = ranges[k];
      });
    return affineLaunch(target, H, x, z, left, right, sigma, source, counts);
  };
  send.sliding = (g, ranges, destination, color, counts = {}) =>
    slidingLaunch(target, H, x, z, left, right, sigma, g, ranges, destination, color, counts);
  send.aperture = (g, ranges, destination, color, counts = {}) => {
    const fixed = weightedAperture(target, H, x, z, left, right, sigma, g, ranges, destination, color, counts);
    const moving = send.sliding(g, ranges, destination, color, counts);
    if (!moving) return fixed;
    if (fixed) { fixed.push(moving); return fixed; }
    const result = [moving];
    result.reuse = () => undefined;
    return result;
  };
  function onward(source, next, destination, color, counts, _cache, out) {
    const law = send(source, next, destination, color, sigma, counts);
    if (law) out.push(law);
    // Existing physical common openings also admit the weighted launch.
    // Keep real blockers for any extension beyond this opening.
    const weighted = send.aperture(
      next,
      next.uv.map((j) => source[j]),
      destination,
      color,
      counts,
    );
    if (weighted) out.push(...weighted);
  }
  return { box: target, read, radial, send, collect, onward };
}
