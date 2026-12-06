// Bound the fraction of projected disk area OR of sin(i) di reaching
// a finite target on one oriented meridian, including every winding.
// The same comparison applies to either Fresnel eigenpolarization.
import { interval as I, add, mul, div, sqrt, angle, pi } from '../elementary-interval.js';
const one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const square = (x) => mul(x, x);
function asinUpper(x) {
  if (!(x >= 0 && x < 1)) return pi[1] / 2;
  const cosine = sqrt(sub(one, square(I(x))));
  if (cosine[0] <= 0) return pi[1] / 2;
  // atan(t) <= t retains vanishing support below the fixed absolute
  // error of the general angle enclosure.
  const tangent = div(I(x), cosine);
  return Math.min(tangent[1], angle(tangent)[1]);
}

// Use the radial direction of the landing point as seen from the
// sphere centre. Replacing its distance by S changes the angle by
// at most sup |d asin(b/d)/dd| times the target radius, b <= R.
export function sphereAngularWindow(radius, index, distance, extent) {
  const R = I(radius),
    n = I(index),
    S = I(distance),
    r = I(extent);
  const near = sub(S, r);
  if (!(index > 1 && near[0] > radius && extent >= 0)) return;
  const denominator = mul(near, sqrt(sub(square(near), square(R))));
  if (!(denominator[0] > 0)) return;
  const half = add(I(asinUpper(div(r, S)[1])), div(mul(R, r), denominator));
  const width = mul(I(2), half);
  if (!(width[1] < pi[0])) return;
  const parallax = div(R, S);
  const curvature = div(sub(square(n), one), mul(square(n), n));
  if (!(curvature[0] > 0)) return;
  const step = sub(pi, mul(I(2), I(asinUpper(div(one, n)[1]))));
  // Consecutive transmitted visits rotate by at least step and at most
  // pi. With no adjacent visits the entire internally reflected stream
  // weighs at most max_R R(1-R)/(1+R) = 3-2 sqrt(2).
  const spacing = width[1] < step[0] ? sub(I(3), mul(I(2), sqrt(I(2))))[1] : 0.25;
  // On each side of the fold, every full preceding period pays for
  // the next window by monotonicity of |di/dphase|. The nearest
  // visit on each side has mass <= sqrt(2 width/(m curvature)).
  const folded = (m) => add(div(width, I(4)), mul(I(2), sqrt(div(mul(I(2), width), mul(I(m), curvature)))));
  // For m>=2 the maximum of (1-R)^2 R^(m-1) is <=4/(m(m+1)).
  // Its telescoping sum is 2. No order cutoff enters this estimate.
  const internal = I(Math.min(spacing, mul(I(2), folded(2))[1]));
  const primaryFold = folded(1)[1];
  const rate = sub(I(2), parallax);
  const bend = div(I(2), n);
  return function fraction(receiverSine) {
    const reflected = sub(rate, I(receiverSine));
    const primary = sub(reflected, bend);
    // A monotone prompt phase sweeps at most pi, so at most one
    // window of width below pi intersects it.
    const front = reflected[0] > 0 ? div(width, reflected)[1] : 1;
    const direct = primary[0] > 0 ? Math.min(primaryFold, div(width, primary)[1]) : primaryFold;
    return Math.min(1, add(add(I(front), I(direct)), internal)[1]);
  };
}
