// A continuous Holder weight over every clear line, chosen from the
// launch geometry. For q0=D+t² use dW=f dz/q0³. Then
// integral f/q(P)² >= (integral f/q0²)³ / (integral q(P) dW)².
// The denominator is quadratic throughout the launch. Only endpoint
// moments through degree three are needed, even for a tilted density.
import { interval as I, add, mul, div, sqrt, angle } from '../elementary-interval.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
import { finish, mergeLandings, transportLanding } from './spatial-landing.js';
import { possibleFlightEnd } from './convex-flight-clearance.js';
const one = I(1),
  zero = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (x) => mul(x, x);
const midpoint = ([l, h]) => I(l / 2 + h / 2);
function endpoint(t, D, r) {
  const q = add(D, sq(t)),
    inv = div(one, q),
    inv2 = sq(inv);
  const second = div(add(mul(t, inv), div(angle(div(t, r)), r)), mul(I(2), D));
  const m0 = div(add(mul(t, inv2), mul(I(3), second)), mul(I(4), D));
  const m1 = mul(I(-0.25), inv2);
  return [m0, m1, sub(second, mul(D, m0)), sub(mul(I(-0.5), inv), mul(D, m1))];
}
export function lineLanding(g, entries, shadows, stop, work = {}) {
  const { a, b, donorSign: sign, plane } = g;
  const box = stop.slice(),
    span = box[a].slice();
  if (sign > 0) span[0] = Math.max(span[0], plane[1]);
  else span[1] = Math.min(span[1], plane[0]);
  box[a] = span;
  const H = g.height(box);
  if (!(H[1] > 0) || span[0] > span[1] || (a !== b && span[0] === span[1])) return;
  const height = { axis: a, sign, plane },
    factor = a === b ? I(Math.max(0, H[0])) : one;
  const masks = shadows(box, H),
    rows = [];
  for (const { box: donor, line, power } of entries) {
    if (!line) continue;
    const { x, z, mean, variance, density, range, facing } = line;
    const holes = masks.filter((m) => m[x][0] < donor[x][1] && m[x][1] > donor[x][0]).map((m) => m[z]);
    const spans = openIntervals(...range, holes);
    if (!spans.length) continue;
    const origin = midpoint(box[z]);
    // Any positive D works. This choice matches the distance quadratic
    // at the launch centre before outward rounding.
    const D = I(add(variance, add(sq(sub(midpoint(box[x]), mean)), sq(sub(midpoint(span), plane))))[1]);
    if (!(D[0] > 0 && Number.isFinite(D[0]))) continue;
    const r = sqrt(D);
    for (const [l, h] of spans) {
      const low = endpoint(sub(I(l), origin), D, r),
        high = endpoint(sub(I(h), origin), D, r);
      work.lineEndpoints = (work.lineEndpoints ?? 0) + 2;
      const raw = high.map((v, i) => sub(v, low[i]));
      const [m0, m1, m2] = facing
        ? raw
            .slice(0, 3)
            .map((v, i) => mul(I(facing.sign), add(mul(sub(origin, facing.near), v), raw[i + 1])))
        : raw;
      const second = add(mul(D, m0), m2);
      if (!(m0[0] > 0 && second[0] > 0)) continue;
      const offset = div(m1, m0);
      const center = [];
      center[a] = plane;
      center[x] = mean;
      center[z] = add(origin, offset);
      const spread = add(variance, sub(div(m2, m0), sq(offset)));
      const shape = finish(box, height, center, spread, one, zero);
      if (!shape) continue;
      const base = mul(factor, density);
      const gain = mul(base, div(mul(sq(second), second), sq(m0)));
      const rgb = power.map((v) => Math.max(0, mul(I(v), gain)[0]));
      const weight = mul(mul(base, m0), I(Math.max(...power)))[0];
      if (weight > 0 && Number.isFinite(weight) && rgb.some(Boolean) && rgb.every(Number.isFinite))
        rows.push({ ...shape, gain: 1, power: rgb, weight });
    }
  }
  return mergeLandings(rows, box, height, (r) => r.weight);
}

// Exchange the order of visibility and redistribution. Project every
// obstacle onto the launch surface for the entire incoming strip. Its
// complement can be disconnected. Combine equal exclusions before the
// next transfer and merge disjoint supplies on the destination.
export function sendLines(g, entries, stop, next, domain, color, sigma, work) {
  const groups = new Map();
  for (const entry of entries) {
    if (!entry.line) continue;
    const exclusions = g.blocks.map((o) => possibleFlightEnd(entry.box, stop, o, next.uv)).filter(Boolean);
    if (
      exclusions.some((mask) => next.uv.every((j, k) => mask[k][0] <= stop[j][0] && mask[k][1] >= stop[j][1]))
    )
      continue;
    const key = JSON.stringify(exclusions);
    if (!groups.has(key)) groups.set(key, { exclusions, rows: [] });
    groups.get(key).rows.push(entry);
  }
  const results = [];
  for (const { exclusions, rows } of groups.values()) {
    const prior = lineLanding(g, rows, () => [], stop, work);
    if (!prior) continue;
    const result = transportLanding(
      prior,
      next,
      { source: prior.box, target: domain, exclusions },
      color,
      sigma,
      work,
    );
    if (result) results.push(result);
  }
  return mergeLandings(results, domain, { axis: next.a, sign: next.donorSign, plane: next.plane });
}
