// Integrate the distance before a ray reaches the far plane on each
// transverse axis. At distance t the surviving aperture width is a
// difference of two positive affine ramps. Their product has this cubic
// primitive, including coincident plane crossings and zero velocity.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const positive = (q) => q.map((v) => Math.max(0, v));
function ramps([lo, hi], [low, high], speed) {
  if (speed === 0) return [[positive(sub(I(hi), I(lo))), 0, 1]];
  const v = Math.abs(speed);
  const distances =
    speed > 0 ? [sub(I(high), I(lo)), sub(I(high), I(hi))] : [sub(I(hi), I(low)), sub(I(lo), I(low))];
  return distances.map((d, j) => [positive(d), v, j === 0 ? 1 : -1]).filter(([d]) => d[1] > 0);
}
function pair(a, v, b, w, limit) {
  const ends = [I(limit)];
  if (v) ends.push(div(a, I(v)));
  if (w) ends.push(div(b, I(w)));
  const t = [0, 1].map((j) => Math.min(...ends.map((q) => q[j])));
  const x = positive(sub(a, mul(I(v), t))),
    y = positive(sub(b, mul(I(w), t)));
  const edge = add(mul(a, y), mul(x, b));
  const tips = add(mul(a, b), mul(x, y));
  return div(mul(t, add(edge, mul(I(2), tips))), I(6));
}
export function rectangleResidence(box, bounds, speeds, limit) {
  if (!limit || box.some(([l, h]) => h <= l)) return I(0);
  const axes = box.map((r, j) => ramps(r, bounds[j], speeds[j]));
  let result = I(0);
  for (const [a, v, s] of axes[0])
    for (const [b, w, u] of axes[1]) {
      const term = pair(a, v, b, w, limit);
      result = s === u ? add(result, term) : sub(result, term);
    }
  return positive(result);
}
