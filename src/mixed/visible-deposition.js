// A translated aperture has unit transverse area Jacobian at every depth.
// For each blocker project the intercepted pairs onto both endpoints.
// The product of the two projections contains every blocked pair, even
// for a disconnected aperture or a continuum of different shears.
import { interval as I, add, mul, div, pi, sqrt, beerEnclosure } from '../elementary-interval.js';
import { shadow, intercept } from './box-shadow.js';
import { possibleFlightOrigins, intersectRayHalfspaces } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  sq = (x) => mul(x, x);
const width = ([a, b]) => sub(I(b), I(a));
function clip(box, p, v) {
  return intersectRayHalfspaces(
    [0, 1],
    axes.flatMap((j) => [
      [sub(p[j], I(box[j][0])), v[j]],
      [sub(I(box[j][1]), p[j]), neg(v[j])],
    ]),
    false,
  );
}
// Integrate the surviving pair measure and its travel moment. Changes
// occur only at a physical shadow endpoint. A blocked fraction upper
// can be spent independently at every t in that shadow.
export function survivingPairs(span, holes) {
  const events = [
    [span[0], 0],
    [span[1], 0],
  ];
  for (const {
    range: [a, b],
    loss,
  } of holes)
    events.push([a, loss], [b, -loss]);
  events.sort((a, b) => a[0] - b[0]);
  let blocked = zero,
    mass = zero,
    time = zero,
    prior = span[0];
  for (const [t, change] of events) {
    if (t > prior && blocked[1] < 1) {
      const f = I(Math.max(0, sub(one, blocked)[0]));
      const m = mul(f, width([prior, t]));
      mass = add(mass, m);
      time = add(time, mul(m, mul(I(0.5), add(I(prior), I(t)))));
    }
    blocked = add(blocked, I(change));
    prior = t;
  }
  return { mass, time };
}
export function visibleDeposition(source, obstacles, medium) {
  const { inner, center, variance, measure } = source.redistribution;
  const box = source.footprint;
  const air = axes.map((j) => [
    sub(I(medium.center[j]), I(medium.half[j]))[1],
    add(I(medium.center[j]), I(medium.half[j]))[0],
  ]);
  const shadows = obstacles
    .filter((b) => axes.every((j) => b[j][1] >= air[j][0] && b[j][0] <= air[j][1]))
    .map((b) => shadow(box, b));
  const sigma = axes.map((c) => add(I(medium.scattering[c]), I(medium.absorption[c])));
  function outside(span, p, v, length, stats) {
    const holes = [];
    for (const blocker of shadows) {
      const range = intercept(span, blocker, p, v);
      if (!range || range[1] <= range[0]) continue;
      const target = p.map((x, j) => add(x, mul(range, v[j])));
      const origin = possibleFlightOrigins(box, target, blocker.box, axes);
      if (!origin) continue;
      const volume = origin.reduce((w, r) => mul(w, width(r)), one);
      const loss = Math.min(1, div(volume, I(measure))[1]);
      if (loss > 0) holes.push({ range, loss });
    }
    const { mass, time } = survivingPairs(span, holes);
    if (stats) stats.push({ span, holes, mass, time });
    if (!(mass[0] > 0)) return [0, 0, 0];
    // Select exactly the guaranteed fraction at each t. Its unnormalised
    // squared separation cannot exceed that of the complete product.
    // Also bound the selected mean directly by its support diameter.
    const mid = mul(I(0.5), add(I(span[0]), I(span[1])));
    let second = add(variance, div(sq(mul(length, width(span))), I(12))),
      diameter = zero;
    for (const j of axes) {
      second = add(second, sq(sub(add(p[j], mul(mid, v[j])), center[j])));
      const d = sub(add(p[j], mul(span, v[j])), box[j]);
      diameter = add(diameter, sq(d));
    }
    const r2 = I(Math.min(diameter[1], div(mul(width(span), second), mass)[1]));
    if (!(r2[0] > 0 && Number.isFinite(r2[0]))) return [0, 0, 0];
    const travel = add(mul(length, div(time, mass)), sqrt(r2));
    const scale = div(mul(mul(I(measure), mass), length), mul(mul(I(4), pi), r2));
    return source.floor.map((x, c) => {
      if (!x || !medium.scattering[c]) return 0;
      const beer = beerEnclosure(mul(sigma[c], travel)[1]);
      return Math.max(0, mul(scale, mul(beer, mul(sigma[c], mul(I(x), I(medium.scattering[c])))))[0]);
    });
  }
  function chord(p, q, length, stats) {
    const v = q.map((x, j) => sub(x, p[j]));
    const span = clip(air, p, v);
    if (!span) return [0, 0, 0];
    const used = clip(inner, p, v);
    const result = [0, 0, 0];
    for (const range of openIntervals(...span, used ? [used] : [])) {
      const more = outside(range, p, v, length, stats);
      for (const c of axes) result[c] = Math.max(0, add(I(result[c]), I(more[c]))[0]);
    }
    return result;
  }
  return { chord, shadows: shadows.length };
}
