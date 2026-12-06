// Positive comparison for all isotropic resets inside a straight dielectric guide.
// The axial marginal dominates strength exp(-rate |z-t|) dt. Integrate its
// entire renewal against exp(-rate z) using the two open-end Robin conditions.
import { interval as I, add, mul, div, sqrt, logRatio } from '../elementary-interval.js';
const one = I(1),
  two = I(2),
  sub = (a, b) => add(a, [-b[1], -b[0]]);

export function guideRenewal(eta, H, sigma, scatter, depth, speed, beer) {
  const m = I(div(one, eta)[1]);
  if (!(m[0] > 0 && m[0] < 1 && scatter > 0 && depth > 0)) return;
  // Average reciprocal speed under normalized d(mu)/mu. All transverse
  // contacts in this cone totally reflect for either polarization.
  const width = sub(one, m),
    log = logRatio(m, one, width);
  const rate = I(Math.max(speed[1], mul(mul(H, sigma), div(width, mul(m, log)))[1]));
  // Cap strength to preserve convexity when restoring the terminal kernel.
  const twice = I(Math.min(mul(mul(H, I(scatter)), log)[0], div(mul(speed, speed), rate)[0]));
  if (!(twice[0] > 0 && rate[0] > twice[0] && Number.isFinite(rate[0]))) return;
  const gamma = sqrt(mul(rate, sub(rate, twice))),
    sum = add(rate, gamma);
  const r = div(sub(rate, gamma), sum),
    span = mul(two, I(depth));
  const den = sub(one, mul(mul(r, r), beer(mul(gamma, span))));
  if (!(gamma[0] > 0 && r[0] >= 0 && den[0] > 0)) return;
  const amplitude = div(mul(two, rate), mul(sum, den));
  // Subtract the zero-additional-scatter term already present in escape.
  function additional(z) {
    const near = mul(amplitude, beer(mul(gamma, z))),
      far = mul(mul(amplitude, r), beer(mul(gamma, sub(span, z)))),
      first = beer(mul(rate, z));
    return { value: sub(sub(near, far), first), fall: sub(mul(gamma, add(near, far)), mul(rate, first)) };
  }
  return { additional, rate, twice, gamma, amplitude, r };
}
