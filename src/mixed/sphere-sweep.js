// Coarea lower for two finite physical domains joined through a clear
// homogeneous sphere. Endpoint degrees count the entire rotating family.
// The forward Jacobian is bounded even when the inverse has folds.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { phase } from './sphere-rotation-aperture.js';
import { rotationSweep } from './rotation-aperture.js';
const zero = I(0),
  one = I(1),
  two = I(2);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b)),
  sq = (x) => mul(x, x);
const cosine = (x) => sqrt(sub(one, sq(x)));
const asin = (x) => phase(x, cosine(x));
const maxabs = (x) => Math.max(-x[0], x[1]);
const positive = (x) => (Number.isFinite(x[0]) ? Math.max(0, x[0]) : 0);
const product = (...values) => values.reduce(mul, one);
const power = (x, k) => product(...Array(k).fill(x));
function endpoint(s, source, receiver, index, theta, internal) {
  const a = asin(s),
    b = asin(mul(s, source)),
    c = asin(mul(s, receiver));
  const step = internal ? sub(I(0.5), mul(two, asin(div(s, index)))) : zero;
  return { start: sub(add(step, mul(two, a)), add(theta, add(b, c))), step };
}
// d asin(k sin(alpha))/d alpha decreases throughout the hemisphere.
function speed(span, k) {
  const at = (x) => div(mul(k, cosine(I(x))), cosine(mul(k, I(x))));
  return [at(span[1])[0], at(span[0])[1]];
}
function interfacePower(s, index, p) {
  if (index[0] === 1) return { amplitude: zero, T: 1 };
  const mu = cosine(I(s)),
    g = sqrt(sub(sq(index), sq(I(s))));
  const a = p ? mul(sq(index), mu) : mu;
  const amplitude = div(sub(a, g), add(a, g));
  return { amplitude, T: positive(div(product(I(4), a, g), sq(add(a, g)))) };
}
function geometry(span, index, source, receiver, theta) {
  const matched = index[0] === 1;
  const parallax = add(speed(span, source), speed(span, receiver));
  const base = sub(two, parallax);
  // At equal indices refraction cancels the incidence angle exactly,
  // including the grazing limit where the separate derivative is 0/0.
  const slope = matched ? two : mul(two, speed(span, div(one, index)));
  return [false, true].map((internal) => {
    const derivative = internal ? (matched ? neg(parallax) : sub(base, slope)) : base;
    const [left, right] = span.map((x) => endpoint(I(x), source, receiver, index, theta, internal));
    return { internal, left, right, M: I(maxabs(derivative)), B: internal ? I(maxabs(slope)) : zero };
  });
}
function gain(span, index, families, p, absorption, diameter) {
  const lo = interfacePower(span[0], index, p),
    hi = interfacePower(span[1], index, p);
  const T = Math.min(lo.T, hi.T);
  const R =
    index[0] === 1 ||
    (lo.amplitude[0] <= 0 && hi.amplitude[1] >= 0) ||
    (hi.amplitude[0] <= 0 && lo.amplitude[1] >= 0)
      ? 0
      : Math.max(0, Math.min(sq(lo.amplitude)[0], sq(hi.amplitude)[0]));
  const normal = div(mul(I(4), index), sq(add(one, index)));
  const length = mul(diameter, cosine(div(I(span[0]), index)));
  const A = absorption ? beerEnclosure(mul(I(absorption), length)[1])[0] : 1;
  const radial = I(Math.min(...span.map((x) => positive(mul(I(x), cosine(I(x)))))));
  function family({ internal, left, right, M, B }) {
    if (!internal && !R) return 0;
    if (!(M[0] > 0 && Number.isFinite(M[0] + B[0]))) return 0;
    // (M+B*j)^k <= M^k (1+B/M)^(k*j). Change discount once
    // for the whole degree sum. No return index is constructed.
    function estimate(k, factor) {
      if (!(factor[0] > 0)) return 0;
      const discount = internal ? positive(product(I(A), I(R), power(div(M, add(M, B)), k))) : 0;
      const sweep = rotationSweep(left, right, discount);
      if (!sweep) return 0;
      const moment =
        k === 1
          ? I(sweep.count)
          : k === 2
            ? I(sweep.depth)
            : div(power(I(sweep.depth), 3), sq(I(sweep.countUpper)));
      return positive(
        div(product(I(internal ? A : R), factor, moment), mul(power(M, k), sub(one, I(discount)))),
      );
    }
    // sin(alpha)cos(alpha) >= 2/pi times the distance to either
    // nearer endpoint. A crossing of depth d turns lies at least
    // 2*pi*d/(M+B*j) radians inside. Jensen supplies the cubic
    // moment when even the transmission minimum vanishes at grazing.
    const transmission = internal ? sq(I(T)) : one;
    return Math.max(
      estimate(1, mul(radial, transmission)),
      estimate(2, mul(I(4), transmission)),
      internal ? estimate(4, mul(I(64), sq(normal))) : 0,
    );
  }
  return positive(add(I(family(families[0])), I(family(families[1]))));
}
export function sweepTransfer(span, radius, law, source, receiver, theta) {
  const index = I(law.ior),
    diameter = mul(two, radius);
  const families = geometry(span, index, source, receiver, theta);
  return law.absorption.map((sigma) =>
    [false, true].map((p) => gain(span, index, families, p, sigma, diameter)),
  );
}
