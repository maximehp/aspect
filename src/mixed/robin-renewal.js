// Resolvent of A exp(-b |x-y|) on [0,H]. The derivative at either
// boundary in the inward direction equals b times the boundary value.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
const one = I(1),
  two = I(2),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
export const decay = (t) => [beerEnclosure(Math.max(0, t[1]))[0], beerEnclosure(Math.max(0, t[0]))[1]];
export function robinRenewal(H, A, b) {
  if (!(H[0] > 0 && A[0] > 0 && b[0] > 0)) return;
  const k = sqrt(mul(b, sub(b, mul(two, A))));
  if (!(k[0] > 0)) return;
  const E = decay(mul(k, H)),
    r = div(sub(k, b), add(k, b)),
    v = mul(r, E);
  const den = sub(one, mul(v, v)),
    factor = div(mul(A, b), mul(k, den));
  if (!(factor[0] > 0 && Number.isFinite(factor[1]))) return;
  function density(x, y) {
    const lo = [Math.min(x[0], y[0]), Math.min(x[1], y[1])],
      hi = [Math.max(x[0], y[0]), Math.max(x[1], y[1])];
    const wall = (t) => add(one, mul(r, decay(mul(mul(two, k), t))));
    return mul(factor, mul(decay(mul(k, sub(hi, lo))), mul(wall(lo), wall(sub(H, hi)))));
  }
  // The row integral solves the same boundary problem with constant
  // forcing. It is symmetric, concave and smallest at either endpoint.
  const end = mul(factor, add(one, r));
  const mass = mul(end, mul(div(sub(one, E), k), add(one, v)));
  return { H, A, b, k, E, r, v, den, factor, density, mass };
}
