// Projected solid angle of an axial donor rectangle including both flight cosines.
import { interval as I, add, mul, div, sqrt, angle, pi, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (q) => [
  Math.max(0, mul(I(Math.max(0, q[0], -q[1])), I(Math.max(0, q[0], -q[1])))[0]),
  mul(I(Math.max(-q[0], q[1])), I(Math.max(-q[0], q[1])))[1],
];
const positive = (q) => q.map((v) => Math.max(0, v));
// In the mutually facing domain the inverse square root of the Lambert
// kernel is proportional to (r exp(sigma*r/4))^2 / sqrt(h1*h2).
// Quadratic perspective makes this jointly convex. The two-dimensional
// marginal therefore has convex superlevel sets, even with extinction.
// A uniform lower on a whole receiver follows from its extreme points.
export function minimumPupil(box, a, b, sign, domain, height, sigma) {
  const [j, k] = axes.filter((x) => x !== b);
  const minimum = sigma.map(() => 1);
  for (const u of domain[j])
    for (const v of domain[k]) {
      const cell = domain.slice();
      cell[j] = I(u);
      cell[k] = I(v);
      const h = height(cell);
      const F = rectanglePupil(box, a, b, sign, cell, h)[0];
      if (!(F > 0)) return sigma.map(() => 0);
      const far = sqrt(box.reduce((s, r, i) => add(s, sq(sub(r, cell[i]))), I(0)))[1];
      for (const [c, s] of sigma.entries()) {
        const survival = s[1] > 0 ? beerEnclosure(mul(s, I(far))[1])[0] : 1;
        minimum[c] = Math.min(minimum[c], Math.max(0, mul(I(F), I(survival))[0]));
      }
    }
  return minimum;
}
const norm = (a, b) => sqrt(add(sq(a), sq(b)));
// H / sqrt(H²+s²) times the angular extent of the opposite edge.
function edge(H, s, lo, hi, parallel) {
  const r = norm(H, s);
  if (!(r[0] > 0)) return;
  const delta = sub(angle(div(hi, r)), angle(div(lo, r)));
  return mul(div(parallel ? s : H, r), delta);
}
export function rectanglePupil(box, donorAxis, targetAxis, sign, cell, H) {
  if (H[0] <= 0) return [0, 1];
  const uv = axes.filter((j) => j !== donorAxis),
    parallel = donorAxis === targetAxis;
  const j = parallel ? uv[0] : targetAxis,
    k = uv.find((v) => v !== j);
  const coord = (v, end) => sub(I(box[v][end]), cell[v]);
  let a = coord(j, 0),
    b = coord(j, 1);
  const l = coord(k, 0),
    h = coord(k, 1);
  if (!parallel) {
    if (sign < 0) [a, b] = [b.map((x) => -x).reverse(), a.map((x) => -x).reverse()];
    if (b[1] <= 0) return [0, 0];
    a = positive(a);
    b = positive(b);
  }
  const near = edge(H, a, l, h, parallel),
    far = edge(H, b, l, h, parallel);
  if (!near || !far) return [0, 1];
  let sum = parallel ? sub(far, near) : sub(near, far);
  if (parallel) {
    const left = edge(H, l, a, b, true),
      right = edge(H, h, a, b, true);
    if (!left || !right) return [0, 1];
    sum = add(sum, sub(right, left));
  }
  const q = div(sum, mul(I(2), pi));
  return [Math.max(0, q[0]), Math.min(1, Math.max(0, q[1]))];
}
