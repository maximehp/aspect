// Under independent uniform sites X,Y in a box, T_j=|X_j-Y_j|/w_j
// has density 2(1-t). Put R=max T_j. Sign symmetry kills every mixed
// affine height term except two heights on the same axis. On that axis
// the conditional centred product divided by w² is (1-2t-2t²)/12.
// Integrating a monomial of degree n over the unit cube against log R
// multiplies its ordinary integral by -1/(n+3). For R^-2 the factor
// is (n+3)/(n+1). These give the constants below with no runtime log.
import { interval as I, add, mul, div, beerEnclosure } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const ratio = (a, b) => div(I(a), I(b));
const baseLog = ratio(-7, 10),
  crossLog = ratio(-157, 10080);
const baseSquare = ratio(23, 45),
  same = ratio(-11, 504),
  other = ratio(263, 30240);

// exp(E log |X-Y|²) <= exp(2 E log R) E[|X-Y|²/R²].
// Apply log Jensen to the WHOLE path product. Neighbouring factors
// may share either endpoint. Only expectations of their logs add.
export function flightLogDistance(box, a, b) {
  const widths = box.map(([l, h]) => sub(I(h), I(l)));
  let correction = I(0);
  if (a && b && a.axis === b.axis) {
    const k = a.axis,
      mid = mul(I(0.5), add(I(box[k][0]), I(box[k][1])));
    const x = sub(mid, a.plane),
      y = sub(mid, b.plane);
    if ([x, y].some(([l, h]) => l <= 0 && h >= 0)) return Infinity;
    correction = mul(
      div(widths[k], x[0] > 0 ? x : [-x[1], -x[0]]),
      div(widths[k], y[0] > 0 ? y : [-y[1], -y[0]]),
    );
    correction = mul(correction, I(a.sign * b.sign));
  }
  const log = add(baseLog, mul(correction, crossLog));
  if (!(log[1] < 0)) return Infinity;
  const square = widths.reduce((s, w, j) => {
    const m = add(baseSquare, mul(correction, j === a?.axis ? same : other));
    return add(s, mul(mul(w, w), m));
  }, I(0));
  const result = mul(beerEnclosure(-2 * log[1]), square)[1];
  return result > 0 ? result : Infinity;
}
