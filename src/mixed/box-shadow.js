// A blocked endpoint belongs to B + lambda (B-A), lambda >= 0.
// Eliminate that same lambda across every coordinate.
import { interval as I, add, mul } from '../elementary-interval.js';
import { intersectRayHalfspaces } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (k, v) => mul(I(k), v);
const diff = (a, b) => (a === b ? 0 : sub(I(a), I(b))[0]);
// Keep six support slopes per physical pair. The mixed constraints
// share the same signed endpoint gaps, including at flush contacts.
export function shadow(a, b) {
  return { box: b, slopes: axes.flatMap((j) => [diff(b[j][0], a[j][1]), diff(-b[j][1], -a[j][0])]) };
}
export function intercept(span, { box, slopes }, p, v, proof) {
  let range = span;
  const positive = [],
    negative = [];
  for (const [i, d] of slopes.entries()) {
    const j = i >> 1,
      e = i % 2,
      sign = e ? -1 : 1;
    const x = scale(sign, sub(p[j], I(box[j][e]))),
      y = scale(sign, v[j]);
    if (d >= 0) {
      proof?.push([x, y, 1]);
      range = intersectRayHalfspaces(range, [[x, y]], true);
      if (!range) return;
    }
    if (d > 0) positive.push({ x, y, d });
    if (d < 0) negative.push({ x, y, d });
  }
  for (const a of positive)
    for (const b of negative) {
      const x = add(scale(-b.d, a.x), scale(a.d, b.x));
      const y = add(scale(-b.d, a.y), scale(a.d, b.y));
      proof?.push([x, y, add(I(-b.d), I(a.d))[1]]);
      range = intersectRayHalfspaces(range, [[x, y]], true);
      if (!range) return;
    }
  return range;
}
