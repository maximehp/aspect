// Mixed diffuse and isotropic transport fed only through an opening.
// d is distance to the union of all inlets. d(x) <= d(y)+|x-y|.
// Apply this inequality in the L² norm weighted by the backwards flight
// probability times incoming radiance. The length term cancels inverse
// square dilution, leaving total emitted power. No angular smoothness or
// lower bound on separation between successive collisions is required.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
const one = I(1),
  quarter = I(0.25);
const square = (x) => mul(x, x);
const complement = (x) => add(one, [-x[1], -x[0]]);
// Largest nonnegative root of M² <= a M² + 2 b M + c.
function root(a, b, c) {
  const loss = complement(a);
  if (!(loss[0] > 0)) return Infinity;
  return div(add(b, sqrt(add(square(b), mul(loss, c)))), loss)[1];
}
export function distanceRenewal(rho, alpha, free, opening, wall, gas) {
  if (![rho, alpha, free, opening, wall, gas].every((x) => Number.isFinite(x) && x >= 0)) return;
  const A = div(I(opening), pi),
    G = div(mul(quarter, I(gas)), pi);
  const B = add(div(I(wall), pi), G),
    b = sqrt(B),
    C = add(A, B);
  // W² and V² are suprema of d² times outgoing wall radiance and
  // gas source function. A flight ends in gas with probability t<=free.
  // M²=max_t ((1-t)W²+tV²). The aperture has d=0 and pays A separately.
  let maximum = 0;
  for (const t of [0, Math.min(1, free)]) {
    const w = mul(complement(I(t)), I(rho)),
      v = mul(I(t), I(alpha));
    maximum = Math.max(
      maximum,
      root(add(w, v), mul(add(w, mul(I(0.5), v)), b), mul(add(w, mul(quarter, v)), C)),
    );
  }
  if (!Number.isFinite(maximum)) return;
  const M = I(maximum);
  const incident = add(A, square(add(M, b)));
  const volume = mul(I(alpha), add(mul(quarter, A), square(add(M, mul(I(0.5), b)))));
  // For a last gas event alone the short leg spends at most free*V².
  const scattered = square(add(sqrt(mul(I(free), volume)), sqrt(G)));
  if (![incident, volume, scattered].every((x) => Number.isFinite(x[1]))) return;
  return { incident: incident[1], volume: volume[1], scattered: gas ? scattered[1] : 0 };
}
