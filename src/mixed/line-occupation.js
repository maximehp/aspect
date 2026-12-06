// The mean of 1/b along a segment, b the distance to an oriented
// line, has confocal elliptical level sets in transverse line space.
// Their integrated excess above price k is pi/k * u/sinh(u), where
// u=k*d*sin(theta)/2 for segment length d. The whole incoming line
// uses one brightness allowance, even across disjoint visible pieces.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
const one = I(1);

// Uniform directions have uniform absolute axial cosine v. Since
// sinh(u)/u >= (1+u²/12)² and 1-v² >= 1-v, the spherical mean
// of u/sinh(u) is at most the integral of (1+a(1-v))^-2 = 1/(1+a).
// Normalize the price by the stationary point at zero length.
export function lineOccupation(power, brightness, scatter) {
  if (!power || !brightness || !scatter) return () => 0;
  if (![power, brightness, scatter].every((v) => v > 0 && Number.isFinite(v))) return () => Infinity;
  const product = mul(I(brightness), I(power));
  const base = div(mul(I(scatter), sqrt(product)), I(4))[1];
  const scale = div(mul(mul(pi, pi), I(brightness)), mul(I(12), I(power)));
  return function mean(lengthLower) {
    if (!(lengthLower > 0 && Number.isFinite(lengthLower))) return base;
    const d = I(lengthLower);
    const a = mul(scale, mul(d, d));
    if (!(a[0] > 0 && Number.isFinite(a[1]))) return base;
    // Any positive price certifies the comparison. This interpolates
    // between the short segment and the long segment stationary prices.
    const t = I(Math.sqrt(Math.sqrt(3 / (3 + a[0]))));
    const denominator = mul(t, add(one, mul(a, mul(t, t))));
    if (!(denominator[0] > 0)) return base;
    const factor = mul(I(0.5), add(t, div(one, denominator)));
    return Math.min(base, mul(I(base), factor)[1]);
  };
}
