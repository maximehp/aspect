// The overlap of a translated interval with a fixed interval is a signed
// sum of four positive affine ramps. Each exact integral consumes the same
// cumulative width and first moment of the physical shutter openings.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const positive = (q) => q.map((x) => Math.max(0, x));
export function wholeInterval(a, b) {
  const w = positive(sub(I(b), I(a)));
  return [w, mul(I(0.5), mul(w, w))];
}
export function shearedOverlap(y, z, band, slope, origin, measure = wholeInterval) {
  if (y[0] >= y[1] || z[0] >= z[1] || band[0] >= band[1]) return I(0);
  if (slope === 0) {
    const w = wholeInterval(Math.max(z[0], band[0]), Math.min(z[1], band[1]))[0];
    return mul(w, measure(...y)[0]);
  }
  function ramp(edge, offset) {
    const m = I(slope),
      delta = sub(I(edge), I(offset));
    const height = (x) => sub(delta, mul(m, sub(I(x), I(origin))));
    const roots = slope > 0 ? div(delta, m) : div([-delta[1], -delta[0]], I(-slope));
    const clip = (x) => Math.max(y[0], Math.min(y[1], x));
    const [l, h] = add(I(origin), roots).map(clip);
    const a = slope > 0 ? y[0] : h,
      b = slope > 0 ? l : y[1];
    const [w, moment] = measure(a, b);
    const integral = positive(sub(mul(height(a), w), mul(m, moment)));
    // Both sides of a nearly coincident cut remain covered by rounding.
    const error = mul(wholeInterval(l, h)[0], I(Math.max(0, height(l)[1], height(h)[1])));
    return [integral[0], add(integral, error)[1]];
  }
  const low = sub(ramp(z[1], band[0]), ramp(z[0], band[0]));
  const high = sub(ramp(z[1], band[1]), ramp(z[0], band[1]));
  return positive(sub(low, high));
}
