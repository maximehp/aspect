import { collectingBall, collectHarmonic } from './harmonic-collection.js';
// A clear convex volume sees its emitting faces at every interior point.
// Project the same nonuniform positive material measure onto the gas.
// Keep M(x) = sum mass_i H_i(x) and D(x) = sum mass_i H_i(x) E|x-Y_i|².
// M is affine. D - M |x|² is quadratic. This costs the same to integrate
// along any chord regardless of the number of distinct histories.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { intersectRayHalfspaces } from './convex-flight-clearance.js';
import { landingAxis } from './spatial-landing.js';
const axes = [0, 1, 2],
  four = [0, 1, 2, 3],
  O = I(0),
  E = I(1);
const neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  scale = (x, v) => mul(I(x), v);
const sq = (x) => {
  const y = [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
  return mul(y, y);
};
const dot = (x, y) => x.reduce((s, t, j) => add(s, mul(t, y[j])), O);
const norm = (x) => x.reduce((s, t) => add(s, sq(t)), O);
const width = (r) => sub(I(r[1]), I(r[0]));
const lower = (v) => (Number.isFinite(v[0]) ? Math.max(0, v[0]) : 0);
const beer = (t) => I(beerEnclosure(Math.max(0, t[1]))[0]);
const clip = (x, y) => x.map(([l, h], j) => [Math.max(l, y[j][0]), Math.min(h, y[j][1])]);
const mid = ([l, h]) => scale(0.5, add(I(l), I(h)));
const height = (p, x) => scale(p.sign, sub(x[p.a], I(p.plane)));
// Bernoulli minorant used by weightedLanding, without a fictitious
// receiving cosine. The actual normal projection enters M below.
function measure(r, p, stop, work) {
  const box = clip(r.box, stop);
  if (box[p.a][0] > box[p.a][1] || p.uv.some((j) => box[j][1] <= box[j][0])) return;
  const d0 = box.map((x, j) => sq(sub(x, r.center[j])));
  let d = add(r.v, I(d0[p.a][1]));
  for (const j of p.uv) d = add(d, I(d0[j][0]));
  if (!(d[0] > 0)) return;
  const a = scale(1.75, d);
  let mass = div(mul(mul(sq(sq(a)), sq(a)), a), sq(d)),
    variance = O;
  const mean = box.slice();
  if (r.height.axis === p.a) mass = mul(mass, scale(r.height.sign, sub(box[p.a], r.height.plane)));
  for (const j of p.uv) {
    const offset = I(sub(a, I(d0[j][0]))[1]);
    if (!(offset[0] > 0)) return;
    work.endpoints += 2;
    const m = landingAxis(box[j], r.center[j], offset, r.height.axis === j ? [r.height] : []);
    if (!m) return;
    mass = mul(mass, m.mass);
    mean[j] = m.mean;
    variance = add(variance, m.variance);
  }
  if (mass[0] > 0)
    return { mean, q: add(variance, norm(mean)), power: r.power.map((v) => lower(scale(v, mass))) };
}
function polynomial() {
  return { m: four.map(() => O), d: four.map(() => four.map(() => O)) };
}
function include(law, p, row, power) {
  const h = [I(-p.sign * p.plane), O, O, O];
  h[1 + p.a] = I(p.sign);
  const q = [row.q, ...row.mean.map((x) => scale(-2, x))];
  for (const j of [0, 1 + p.a]) {
    const v = scale(power, h[j]);
    law.m[j] = add(law.m[j], v);
    for (const k of four) law.d[j][k] = add(law.d[j][k], mul(v, q[k]));
  }
}
// Uniform t in [-1,1]. Odd powers cancel and E(t²)=1/3.
// Average Beer over the SAME height-weighted distance and optical
// length. Cauchy gives E r <= sqrt(E r²), with no independence claim.
function segment(law, x, y, start, half, length, sigma) {
  const X = [E, ...x],
    Y = [O, ...y],
    A = dot(law.m, X),
    B = dot(law.m, Y);
  const base = mul(dot(law.following, X), beer(mul(sigma, add(start, half))));
  let result = base;
  if (A[0] > 0) {
    const quad = (t) =>
      dot(
        t,
        law.d.map((r) => dot(r, t)),
      );
    const d0 = add(mul(A, norm(x)), quad(X));
    const d2 = add(add(mul(A, norm(y)), scale(2, mul(B, dot(x, y)))), quad(Y));
    const q = div(add(d0, div(d2, I(3))), A),
      distance = sqrt(q);
    const travel = add(start, mul(half, div(B, scale(3, A))));
    if (q[1] > 0 && Number.isFinite(distance[1])) {
      const T = beer(mul(sigma, add(travel, distance)));
      result = add(base, div(mul(A, T), I(mul(q, distance)[1])));
    }
  }
  return lower(mul(length, result));
}
function region(box, faces, fields, sigma, scattering, work) {
  const laws = axes.map(polynomial);
  let active = false;
  for (const { p, stop } of faces) {
    const rows = fields.get(p.id + ',' + p.side);
    if (!rows) continue;
    for (const r of rows) {
      work.trials++;
      const m = measure(r, p, stop, work);
      if (!m) continue;
      for (const c of axes) {
        const power = lower(div(scale(scattering[c], I(m.power[c])), scale(4, pi)));
        if (power) {
          include(laws[c], p, m, power);
          active = true;
        }
      }
      work.positive++;
    }
  }
  if (!active) return;
  const size = box.map(width);
  const D2 = norm(size),
    D = sqrt(D2);
  for (const c of axes) {
    const law = laws[c],
      T = beer(mul(sigma[c], D));
    law.far = div(T, mul(D2, D));
    law.T = T;
    law.diameter = D;
  }
  return { laws };
}
// Every further confined collision reproduces at least beta times
// the volume mean. Keep only this disjoint gas-only renewal here.
// The more costly mixed affine closure is retained in renewal-mixed.mjs.
function confined(prism, box, center, size, volume, law, sigma, scatter) {
  const beta = lower(div(mul(scale(scatter, volume), law.T), mul(scale(4, pi), norm(size))));
  const first = mul(law.far, dot(law.m, [E, ...center]));
  const repeated = beta > 0 && beta < 1 ? I(lower(div(scale(beta, first), sub(E, I(beta))))) : O;
  return [repeated, O, O, O];
}

export function renewedAir(volumes, rows, inside, sigma, scattering) {
  const t = performance.now(),
    work = {
      trials: 0,
      positive: 0,
      endpoints: 0,
      volumes: 0,
      active: 0,
    },
    fields = new Map();
  const put = (s, r) => {
    const key = s.id + ',' + s.side;
    if (!fields.has(key)) fields.set(key, []);
    fields.get(key).push(r);
  };
  // First and later odd visits end away from the initial donor. Even
  // visits end on it. Different initial donors or different intervening
  // owners give disjoint histories. No competing crossing proof is added.
  for (const r of rows) {
    put(r.to, r.first);
    put(r.to, r.odd);
    put(r.from, r.even);
  }
  const regions = [],
    returns = new Map();
  for (const prism of inside ? (volumes ?? []) : []) {
    const { box: whole, faces } = prism;
    const box = clip(whole, inside);
    if (box.some(([l, h]) => l >= h)) continue;
    work.volumes++;
    // Wall-to-gas travel can start just outside the guaranteed gas box.
    // Charge the entire physical prism diameter in that first bound.
    const r = region(whole, faces, fields, sigma, scattering, work);
    if (!r) continue;
    const size = box.map(width),
      center = box.map(mid),
      volume = size.reduce(mul, E);
    for (const c of axes) {
      const l = r.laws[c];
      l.following = confined(prism, box, center, size, volume, l, sigma[c], scattering[c], c, work);
    }
    regions.push({ box, laws: r.laws });
    // Joint volume-to-material projection of the affine source.
    // Keep the covariance of receiving height with the incident height.
    for (const { p, stop } of faces) {
      const key = p.id + ',' + p.side;
      const H = height(p, center);
      const power = r.laws.map((l) => {
        const total = l.m.map((v, j) => add(mul(l.far, v), l.following[j]));
        const cov = mul(scale(p.sign, total[1 + p.a]), div(sq(size[p.a]), I(12)));
        const projected = add(mul(H, dot(total, [E, ...center])), cov);
        return lower(mul(mul(volume, projected), l.far));
      });
      if (!returns.has(key)) returns.set(key, []);
      returns.get(key).push({ stop, power, axis: p.a, p, box, laws: r.laws });
    }
  }
  work.active = regions.length;
  work.ms = performance.now() - t;
  return {
    work,
    regions,
    // A material read is constrained to its authored plane. Its interval
    // conversion may pad that constant coordinate on either side.
    incident(id, side, cell, counts) {
      const out = [0, 0, 0];
      for (const r of returns.get(id + ',' + side) ?? [])
        if (
          cell.every(([l, h], j) =>
            j === r.axis ? l <= r.stop[j][0] && h >= r.stop[j][0] : l >= r.stop[j][0] && h <= r.stop[j][1],
          )
        ) {
          const b = collectingBall(r.p, r.box, cell);
          if (counts) {
            counts.eligible = (counts.eligible ?? 0) + 1;
            if (b) counts.balls = (counts.balls ?? 0) + 1;
          }
          for (const c of axes) {
            const value = b ? collectHarmonic(r.laws[c], b, sigma[c]) : 0;
            out[c] = Math.max(out[c], r.power[c], value);
            if (counts && c === 0) counts.previous = Math.max(counts.previous ?? 0, r.power[c]);
          }
        }
      return out;
    },
    point(cell, counts) {
      return this.chord(cell, [O, O, O], 1, counts, true);
    },
    chord(p, v, length, counts, point = false) {
      const out = [0, 0, 0];
      for (const r of regions) {
        if (counts) counts.volumes = (counts.volumes ?? 0) + 1;
        const span = intersectRayHalfspaces(
          [0, length],
          r.box.flatMap(([l, h], j) => [
            [sub(p[j], I(l)), v[j]],
            [sub(I(h), p[j]), neg(v[j])],
          ]),
          false,
        );
        if (!span || span[0] >= span[1]) continue;
        if (counts) counts.active = (counts.active ?? 0) + 1;
        const start = point ? O : mid(span),
          size = width(span),
          half = point ? O : scale(0.5, size);
        const x = p.map((s, j) => add(s, mul(start, v[j]))),
          y = v.map((d) => mul(half, d));
        for (const c of axes)
          out[c] = Math.max(out[c], segment(r.laws[c], x, y, start, half, point ? E : size, sigma[c]));
      }
      return out;
    },
  };
}
