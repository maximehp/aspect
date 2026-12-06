// Largest projected-solid-angle fraction of an infinite planar strip at
// heights [a,b] above a Lambertian receiver. Translation along the line of
// the two planes removes one variable. The remaining stationary point is
// the unique positive root of a quadratic in the normal plane distance.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';

const sub = (a, b) => add(a, [-b[1], -b[0]]);
const square = (r) => {
  const bounds = [Math.max(0, r[0], -r[1]), Math.max(-r[0], r[1])];
  return mul(bounds, bounds);
};
function root3(x) {
  const z = Math.cbrt(x);
  if (!(z > 0 && Number.isFinite(z))) return;
  const upper = div(add(mul(I(2), I(z)), div(I(x), square(I(z)))), I(3))[1];
  return [div(I(x), square(I(upper)))[0], upper];
}
export function projectedStripUpper(a, b, cosine) {
  if (b <= 0) return 0;
  const c = [Math.max(-1, cosine[0]), Math.min(1, cosine[1])];
  const wedge = Math.min(1, mul(I(0.5), add(I(1), c))[1]);
  if (!(a > 0 && a < b) || c[0] <= -1 || c[1] >= 1) return wedge;
  const ratio = div(I(b), I(a));
  const low = root3(ratio[0]),
    high = root3(ratio[1]);
  if (!low || !high) return wedge;
  const q = [low[0], high[1]],
    q2 = square(q),
    q3 = mul(q2, q);
  const qp = add(I(1), q),
    A = mul(qp, add(I(1), q2)),
    B = mul(c, q3),
    C = mul(square(q2), qp);
  const rad = sqrt(add(square(B), mul(A, C)));
  const x = B[1] < 0 ? div(C, sub(rad, B)) : div(add(B, rad), A);
  function edge(z) {
    const slide = sub(x, mul(c, z));
    const R = sqrt(add(square(slide), mul(square(z), sub(I(1), square(c)))));
    return div([-slide[1], -slide[0]], R);
  }
  const maximum = mul(I(0.5), sub(edge(ratio), edge(I(1))))[1];
  return Number.isFinite(maximum) ? Math.min(wedge, Math.max(0, maximum)) : wedge;
}
