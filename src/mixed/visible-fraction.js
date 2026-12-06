// Fraction of the *same* whole launch which survives obstruction.
// Bound the blocked area using projected support, then price its odds
// relative to the complement with a common positive density ratio.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { obstacleClearance } from './aperture-shadow.js';
import { flightRange } from './convex-flight-clearance.js';
const one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
function squared(box, center, v = I(0)) {
  return box.reduce((s, r, j) => {
    const [l, h] = sub(r, center[j]),
      a = Math.max(0, l, -h),
      b = Math.max(-l, h);
    return add(s, [mul(I(a), I(a))[0], mul(I(b), I(b))[1]]);
  }, v);
}
function ratio([l, h]) {
  return l > 0 && Number.isFinite(h) ? Math.max(0, div(I(l), I(h))[0]) : 0;
}
const square = (x) => Math.max(0, mul(I(x), I(x))[0]);
const height = (box, f) => mul(I(f.sign), sub(box[f.axis], f.plane));
export function blockedFraction(source, target, g, work) {
  const stops = [];
  for (const b of g.blocks) {
    const clear = obstacleClearance(source, target, b, work);
    if (clear === undefined) continue;
    const t = flightRange(target, source, b);
    if (!t || t[1] <= 0 || t[0] >= 1) continue;
    // Source coordinate is e+(e-Y)(1-t)/t at a blocker edge e.
    const near = Math.max(0, div(sub(one, I(t[1])), I(t[1]))[0]);
    const far = t[0] > 0 ? div(sub(one, I(t[0])), I(t[0]))[1] : Infinity;
    // A single nonnegative ratio must place *all* coordinates in
    // the same launch. For each axis require
    // (blo-Yhi)r <= Ahi-blo and (Ylo-bhi)r <= bhi-Alo.
    const limits = source.map(([l, h], j) => [sub(I(h), I(b[j][0]))[1], sub(I(b[j][1]), I(l))[1]]);
    stops.push({ b, near, far, limits, clear });
  }
  work.fractionStops = (work.fractionStops ?? 0) + stops.length;
  const area = g.uv.reduce((s, j) => mul(s, sub(I(source[j][1]), I(source[j][0]))), one);
  return (cell, counts) => {
    if (!(area[0] > 0)) return 1;
    let sum = 0;
    obstacle: for (const stop of stops) {
      if (stop.clear && stop.clear(cell, counts)) continue;
      const { b, limits } = stop;
      let { near, far } = stop;
      if (counts) counts.fractionTests = (counts.fractionTests ?? 0) + 1;
      for (const j of [g.a, ...g.uv]) {
        for (const k of [0, 1]) {
          const c = k ? sub(I(cell[j][0]), I(b[j][1]))[0] : sub(I(b[j][0]), I(cell[j][1]))[0];
          const d = limits[j][k];
          if (c > 0) far = Math.min(far, div(I(d), I(c))[1]);
          else if (c < 0 && d < 0) near = Math.max(near, div(I(-d), I(-c))[0]);
          else if (c === 0 && d < 0) continue obstacle;
          if (near > far) continue obstacle;
        }
      }
      let size = one;
      for (const j of g.uv) {
        const [l, h] = source[j];
        function edge(k) {
          const e = I(b[j][k]),
            d = sub(e, cell[j])[k],
            r = (k ? d > 0 : d < 0) ? far : near;
          return Number.isFinite(r) ? add(e, mul(I(d), I(r)))[k] : source[j][k];
        }
        const a = Math.max(l, edge(0)),
          z = Math.min(h, edge(1));
        if (z <= a) {
          size = undefined;
          break;
        }
        size = mul(size, sub(I(z), I(a)));
      }
      if (size) sum = add(I(sum), size)[1];
      if (!(sum < area[0])) return 1;
    }
    return sum === 0 ? 0 : Math.min(1, div(I(sum), area)[1]);
  };
}
export function survivingLaunch(prior, law, source, target, g, sigma) {
  // h(receiver) cancels. The prior and receiving cosines may vary.
  // A zero minimum declines the partial comparison. Keep full clearance.
  const a = ratio(height(source, prior.height)),
    b = ratio(height(source, { axis: g.b, sign: g.sign, plane: target[g.b] }));
  const d = square(ratio(squared(source, prior.center, prior.v)));
  const fixed = mul(mul(I(a), I(b)), I(d));
  if (!(fixed[0] > 0)) return;
  const length = sqrt(I(squared(target, source)[1]));
  const weights = sigma.map((k) => mul(fixed, beerEnclosure(mul(k, length)[1])));
  return (cell, lost) => {
    if (!(lost < 1)) return;
    const v = I(square(ratio(squared(cell, source)))),
      open = sub(one, I(lost));
    const power = weights.map((w, c) => {
      const m = mul(mul(w, v), open);
      if (!(m[0] > 0)) return 0;
      const fraction = div(I(m[0]), add(I(m[0]), I(lost)));
      return Math.max(0, mul(I(law.power[c]), fraction)[0]);
    });
    if (power.some(Boolean)) return { ...law, box: cell, power };
  };
}
