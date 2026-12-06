// For k=s exp(-sigma r)/(4 pi r²), the sum starting at k*k is
// bounded by 3 s² exp(-(sigma-s)r)/(4 pi r). At unit albedo the
// zero-frequency pole gives the Newton kernel and the remaining
// spectral density after subtracting k is nonpositive. Absorption
// acts along a path at least as long as the endpoint separation.
import { interval as I, add, mul, div, pi, logRatio, beerEnclosure } from '../elementary-interval.js';
const one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (x) => mul(x, x);

// Integrate over a spherical shell in optical coordinates. Inputs
// bound albedo above, inner radius below and occupied thickness above.
export function newtonShell(c, d, h) {
  if (!c || !h) return 0;
  const depth = Math.max(0, mul(sub(one, I(c)), I(d))[0]);
  const moment = mul(I(h), add(I(d), mul(I(0.5), I(h))));
  return mul(mul(I(3), sq(I(c))), mul(moment, beerEnclosure(depth)))[1];
}

// Per unit area between diffuse elements, before the receiving albedo.
// Both endpoints and all connecting flights lie in the homogeneous
// medium. Removing visibility can only enlarge the positive kernel.
export function scatteredSheetDensity(distance, scatter, absorption, parallelHeight) {
  if (!scatter) return 0;
  const r = I(distance[0]),
    s = I(scatter),
    sigma = add(s, I(absorption));
  if (!(r[0] > 0)) return Infinity;
  const all = mul(div(mul(I(3), s), mul(pi, r)), beerEnclosure(Math.max(0, mul(I(absorption), r)[0])));
  const x = mul(sigma, r);
  if (!(x[0] > 0)) return all[1];
  const T = beerEnclosure(x[0]);
  // The two half-space Poisson kernels convolve to the kernel
  // at their summed heights. For oblique faces use the unprojected
  // inverse-square convolution.
  let first = div(mul(pi, s), mul(I(4), r));
  if (parallelHeight) {
    const h = I(parallelHeight[1]);
    first = div(mul(s, sq(h)), mul(mul(I(2), pi), mul(sq(r), r)));
  }
  // Convolve the Newton comparison once with the final exponential
  // flight. Rearrangement puts the other endpoint on the receiving
  // normal. The angular mean of mu+ / distance is at most
  // 1/(2 max(r,t)) since distance >= max(r,t) sqrt(1-mu²).
  // Beyond r an exponential length stochastically dominates a uniform
  // length on [0,1/sigma], yielding the logarithm.
  const y = I(x[0]),
    log = logRatio(y, add(y, one), one);
  const near = Math.min(1, div(sub(one, T), y)[1]);
  const radial = add(I(near), mul(T, log));
  const later = mul(div(mul(I(3), sq(s)), mul(I(2), pi)), radial);
  const split = add(mul(first, T), later)[1];
  return Number.isFinite(split) ? Math.min(all[1], split) : all[1];
}
