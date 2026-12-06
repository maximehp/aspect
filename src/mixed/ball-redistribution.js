// Complete isotropic return in a homogeneous ball with unit first source.
// Bound later source at every point by affine functions of t=1-|x/R|².
// No assumption on the form of the settled field enters the comparison.
import { interval as I, add, mul, div, beerEnclosure } from '../elementary-interval.js';
const one = I(1),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const fraction = (a, b) => div(I(a), I(b));
const beer = (t) => [beerEnclosure(Math.max(0, t[1]))[0], beerEnclosure(Math.max(0, t[0]))[1]];

// For the positive affine comparison K(1,t) <= (A+C t,B+D t)
// (or >= for a lower comparison), solve v=K(1+v) on its two
// coefficients. Check positivity of the inverse before using it.
function settle([[A, C], [B, D]]) {
  const a = sub(one, A),
    d = sub(one, D),
    bc = mul(B, C),
    det = sub(mul(a, d), bc);
  if (!(a[0] > 0 && d[0] > 0 && det[0] > 0)) return;
  const result = [div(add(mul(A, d), bc), det), div(C, det)];
  if (result.every((x) => x[0] >= 0 && Number.isFinite(x[1]))) return result;
}
export function ballRedistribution(radius, scattering, sigma) {
  if (!scattering) return { floor: 0, ceiling: 0, lower: [0, 0], upper: [0, 0] };
  const tau = mul(I(radius), sigma),
    rate = mul(I(radius), I(scattering));
  // Rearrangement puts the largest one-flight mass at the centre.
  const k = mul(div(I(scattering), sigma), sub(one, beer(tau)))[1];
  // At the surface only the inward hemisphere contributes, with
  // chord length 2R times a uniform positive cosine. Rearrangement
  // puts the minimum there, including for optically thick balls.
  const edge =
    tau[0] > 0
      ? mul(
          mul(I(0.5), div(I(scattering), sigma)),
          sub(one, div(sub(one, beer(mul(I(2), tau))), mul(I(2), tau))),
        )[0]
      : 0;
  const floor = edge > 0 ? div(I(edge), sub(one, I(edge)))[0] : 0;
  // Free flights have mean squared length 2/tau². At first exit
  // exponential overshoot adds at most 2/tau + 2/tau² to squared
  // radius in expectation. Dropping absorption only increases returns.
  const slope = mul(I(0.5), mul(tau, tau));
  const escape = [tau[1], slope[1]];
  const ceiling = Math.min(add(tau, slope)[1], k < 1 ? div(I(k), sub(one, I(k)))[1] : Infinity);
  // Under dr dOmega/(4 pi) the unattenuated moments of 1,t' are
  // (1+t L)/2 and (2/3+t+t² L)/4, L=atanh(|x|)/|x|.
  // With an extra distance they are (2+t)/6 and 2/15+t/15+t²/20.
  // For the upper use t L <= t+1/6 and t L <= 1. The attenuation
  // secant on [0,2] subtracts the Newton moments with positive price.
  const price = mul(I(0.5), sub(one, beer(mul(I(2), tau))));
  const upperTerm = (a, b) => mul(rate, sub(a, mul(price, b)));
  const upper = settle([
    [upperTerm(fraction(7, 12), fraction(1, 3)), upperTerm(I(0.5), fraction(1, 6))],
    [upperTerm(fraction(1, 6), fraction(2, 15)), upperTerm(I(0.5), fraction(1, 15))],
  ]);
  // A global attenuation tangent at one radius. The curvature discarded
  // from the constant column pays the second column's chord deficit
  // whenever the returned slope is <= 2/3 of the total constant.
  const tangent = beer(tau);
  const term = (a, b) => mul(mul(rate, tangent), sub(mul(add(one, tau), a), mul(tau, b)));
  const first = [term(I(0.5), fraction(1, 3)), term(I(0.5), fraction(1, 6))];
  const second = term(fraction(1, 6), fraction(2, 15));
  const full = settle([first, [second, term(I(0.5), fraction(7, 60))]]);
  let lower =
    full && mul(I(3), full[1])[1] <= mul(I(2), add(one, full[0]))[0]
      ? full
      : settle([first, [second, term(I(0.25), fraction(7, 60))]]);
  if (!lower) {
    const gain = mul(rate, beer(mul(I(2), tau)));
    lower = settle([
      [mul(gain, I(0.5)), mul(gain, I(0.5))],
      [mul(gain, fraction(1, 6)), mul(gain, I(0.25))],
    ]);
  }
  // A signed subsolution from the same stopped displacement. Outside,
  // E[t_exit + 2/tau²] <= 0 conditional on the boundary crossing.
  // Thus K(b(t+2/tau²)) >= albedo*b*t, sufficient for
  // b(t+2/tau²)-1 <= albedo*b*t throughout the ball.
  const loss = sub(one, div(I(scattering), sigma));
  const denominator = add(one, mul(I(Math.max(0, loss[1])), slope));
  const stopped = [sub(div(one, denominator), one)[0], div(slope, denominator)[0]];
  return {
    floor,
    lower: lower?.map((v) => v[0]) ?? [0, 0],
    stopped,
    upper: upper?.map((v) => v[1]) ?? escape,
    escape,
    ceiling,
  };
}

// In a clear box every centre in its erosion by R carries the same
// complete ball comparison. Distance to this entire family is separable.
// Extend (a+b)t below zero outside the nearest ball. This lower polynomial
// can be integrated without finding any sphere intersection.
function deficit(a, b) {
  // Upper moments of the square of the positive part of an affine
  // clearance deficit. Use outward endpoint values throughout.
  if (a <= 0 && b <= 0) return [zero, zero];
  if (a < 0 || b < 0) {
    const peak = I(Math.max(a, b)),
      width = div(peak, sub(peak, I(Math.min(a, b))));
    const mass = div(mul(mul(peak, peak), width), I(3));
    const centre = mul(I(0.25), width);
    return [mass, mul(mass, a > 0 ? centre : sub(one, centre))];
  }
  const A = I(a),
    B = I(b),
    x = mul(A, A),
    y = mul(A, B),
    z = mul(B, B);
  return [div(add(add(x, y), z), I(3)), div(add(add(x, mul(I(2), y)), mul(I(3), z)), I(12))];
}

export function slidingBalls(box, scatter, sigma) {
  const half = Math.min(...box.map(([l, h]) => mul(I(0.5), sub(I(h), I(l)))[0]));
  if (!(half > 0)) return;
  const R = I(half),
    square = mul(R, R);
  const inner = box.map(([l, h]) => [add(I(l), R), sub(I(h), R)]);
  const bands = scatter.map((s, c) => ballRedistribution(half, s, sigma[c]));
  function chord(p, q, span, length, first) {
    const width = sub(I(span[1]), I(span[0]));
    const offset = mul(I(span[0]), length),
      travel = mul(width, length);
    const moments = [one, I(0.5)];
    for (const [j, [l, h]] of inner.entries()) {
      const delta = sub(q[j], p[j]);
      const [x, y] = span.map((t) => add(p[j], mul(I(t), delta)));
      for (const pair of [
        [sub(l, x)[1], sub(l, y)[1]],
        [sub(x, h)[1], sub(y, h)[1]],
      ]) {
        if (pair[0] <= 0 && pair[1] <= 0) continue;
        deficit(...pair).forEach((d, k) => {
          moments[k] = sub(moments[k], div(d, square));
        });
      }
    }
    // A positive tangent at the far endpoint can multiply a signed
    // minorant because the true response is nonnegative everywhere.
    return bands.map(({ lower, floor, stopped }, c) => {
      if (!first[c]) return 0;
      const gain = I(Math.max(floor, add(I(lower[0]), I(lower[1]))[0]));
      const tau = mul(sigma[c], travel),
        survival = beer(mul(sigma[c], add(offset, travel)));
      const weighted = add(moments[0], mul(tau, sub(moments[0], moments[1])));
      if (!(weighted[0] > 0)) return 0;
      let credit = mul(gain, weighted)[0];
      if (stopped) {
        const constant = mul(I(stopped[0]), add(one, mul(I(0.5), tau)));
        credit = Math.max(credit, add(constant, mul(I(stopped[1]), weighted))[0]);
      }
      return Math.max(0, mul(I(first[c]), mul(I(credit), mul(tau, survival)))[0]);
    });
  }
  return { radius: half, bands, chord };
}
