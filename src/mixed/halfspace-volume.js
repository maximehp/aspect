// Volume fraction of a rectangular physical domain on the negative side
// of an affine plane. The coordinates t_i range continuously over [0,1].
import { interval as I, add, mul, div } from '../elementary-interval.js';
const neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
export function negativeFraction(intercept, coefficients) {
  let start = intercept;
  const widths = [];
  for (const b of coefficients) {
    if (b[0] === 0 && b[1] === 0) continue;
    if (b[0] > 0) widths.push(b);
    else if (b[1] < 0) {
      start = add(start, b);
      widths.push(neg(b));
    } else start = add(start, [Math.min(0, b[0]), Math.max(0, b[1])]);
  }
  widths.sort((a, b) => b[0] - a[0]);
  const extent = widths.reduce(add, start);
  if (start[0] >= 0) return I(0);
  if (extent[1] < 0) return I(1);
  let result = [0, 1];
  let denominator = I(1);
  for (let n = 1; n <= widths.length; n++) {
    denominator = mul(denominator, mul(I(n), widths[n - 1]));
    if (!(denominator[0] > 0)) break;
    // Omitting a narrow coordinate places its possible displacement in
    // the intercept. Intersecting these bounds stabilizes parallel faces.
    const residual = widths.slice(n).reduce((s, w) => add(s, [0, w[1]]), start);
    let sum = I(0);
    for (let mask = 0; mask < 1 << n; mask++) {
      let offset = neg(residual),
        sign = 1;
      for (let j = 0; j < n; j++)
        if (mask & (1 << j)) {
          offset = sub(offset, widths[j]);
          sign = -sign;
        }
      if (offset[1] <= 0) continue;
      const positive = [Math.max(0, offset[0]), offset[1]];
      let moment = positive;
      for (let j = 1; j < n; j++) moment = mul(moment, positive);
      sum = add(sum, sign > 0 ? moment : neg(moment));
    }
    const fraction = div(sum, denominator);
    if (fraction.every(Number.isFinite)) {
      result = [Math.max(result[0], fraction[0]), Math.min(result[1], fraction[1])];
    }
  }
  return result;
}
