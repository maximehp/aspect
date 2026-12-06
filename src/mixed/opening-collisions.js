// On a mutually visible product of two convex faces every point in
// their convex hull sees both endpoints. A homothety about the segment
// midpoint gives a lower distribution of projected collision weight.
// The resulting kernel is the straight kernel times b R + c R².
// Each term is log convex in squared distance after including the
// original R^-4 and Beer factors. The straight joint moments therefore
// carry every combination of air insertions with one product.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const low = (x) => Math.max(0, x[0]);
const sq = (x) => mul(x, x);
const span = ([l, h]) => sub(I(h), I(l));
const inside = (a, b) => a.every(([l, h], j) => l >= b[j][0] && h <= b[j][1]);
const mid = (x, y) => (x === y ? I(x) : mul(I(0.5), add(I(x), I(y))));

// A pyramid on an in-gas endpoint face. If the opposite face lies
// outside, its midpoint with any base point is still an admissible apex.
function pyramid(A, k, B, gas) {
  if (!inside(A, gas)) return 0;
  const area = axes.filter((j) => j !== k).reduce((v, j) => mul(v, span(A[j])), one);
  const height = Math.max(sub(I(B[k][1]), I(A[k][1]))[0], sub(I(A[k][0]), I(B[k][0]))[0]);
  return low(div(mul(area, I(height)), I(inside(B, gas) ? 3 : 6)));
}
export function openingCollisions(A, a, B, b, gas, sigma, scatter) {
  if (!gas || !scatter.some(Boolean)) return;
  const center = A.map(([l, h], j) => [mid(l, B[j][0])[0], mid(h, B[j][1])[1]]);
  if (!inside(center, gas)) return;
  let V = Math.max(pyramid(A, a, B, gas), pyramid(B, b, A, gas));
  if (a !== b) {
    // The Minkowski half sum is itself an axis box in the clear hull.
    const volume = axes.reduce((v, j) => {
      const w = add(j === a ? I(0) : span(A[j]), j === b ? I(0) : span(B[j]));
      return mul(v, mul(I(0.5), w));
    }, one);
    V = Math.max(V, low(volume));
  }
  if (!(V > 0)) return;
  const hull = A.map(([l, h], j) => [Math.min(l, B[j][0]), Math.max(h, B[j][1])]);
  const D = I(sqrt(hull.reduce((v, x) => add(v, sq(span(x))), I(0)))[1]);
  if (!(D[0] > 0 && Number.isFinite(D[0]))) return;
  const fraction = div(I(V), mul(pi, mul(D, sq(D))));
  const near = sqrt(
    A.reduce((v, x, j) => {
      const d = sub(x, B[j]);
      return add(v, sq(I(Math.max(0, d[0], -d[1]))));
    }, I(0)),
  );
  return axes.map((c) => {
    if (!scatter[c]) return;
    const rate = mul(I(scatter[c]), fraction);
    const tau = mul(sigma[c], D);
    const first = div(mul(rate, beerEnclosure(tau[1])), I(20));
    // At scale t=R/(2D+R), two independent end collisions have
    // distances <= (1-t)R and every internal step is <= tD.
    const scale = div(near, add(mul(I(2), D), near));
    const survival = beerEnclosure(mul(I(0.5), tau)[1]);
    const repeat = div(mul(mul(rate, D), mul(scale, survival)), I(4));
    const two = div(mul(sq(rate), beerEnclosure(mul(I(1.5), tau)[1])), I(1024));
    const later = repeat[0] > 0 && repeat[0] < 1 ? div(two, sub(one, I(repeat[0]))) : two;
    return { first: low(first), later: low(later) };
  });
}

export function inserted(previous, law, t) {
  if (!law) return previous;
  const extra = add(mul(I(law.first), sqrt(t)), mul(I(law.later), t));
  return low(add(I(previous), mul(add(one, I(previous)), extra)));
}
