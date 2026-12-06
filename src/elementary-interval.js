// Binary64 enclosures for evaluating elementary expressions to a requested
// output rounding. Directed padding covers normal and subnormal operations.
import { roundedNumber } from './authored-scalar.js';
const pad = (x) => Math.abs(x) * 2 ** -50 + Number.MIN_VALUE;
const lower = (x) => x - pad(x),
  upper = (x) => x + pad(x);
export const interval = (x) => {
  if (typeof x === 'number') return [x, x];
  if (!x.n) return [0, 0];
  const y = roundedNumber(x);
  return [lower(y), upper(y)];
};
export const add = (a, b) => [lower(a[0] + b[0]), upper(a[1] + b[1])];
export const mul = (a, b) => {
  const p = a[0] * b[0],
    q = a[0] * b[1],
    r = a[1] * b[0],
    s = a[1] * b[1];
  return [lower(Math.min(p, q, r, s)), upper(Math.max(p, q, r, s))];
};
export const div = (a, b) => (b[0] > 0 ? mul(a, [lower(1 / b[1]), upper(1 / b[0])]) : [NaN, NaN]);
function sqrtAt(x) {
  if (!x) return [0, 0];
  const s = Math.sqrt(x),
    d = x / s;
  return [Math.min(s, lower(d)), Math.max(s, upper(d))];
}
export const sqrt = (a) => {
  const lowerEnd = Math.max(0, a[0]);
  if (lowerEnd === a[1]) return sqrtAt(lowerEnd);
  return [sqrtAt(lowerEnd)[0], sqrtAt(a[1])[1]];
};
export const pi = [3.141592653589793, 3.1415926535897936];
// Reduce to |u|<=1/2 by reciprocal and pi/4 symmetries. The alternating
// remainder after u^25/25 is at most 2^-27/27. All Horner intermediates
// have magnitude <=2; contraction by u²<=1/4 bounds the propagated binary
// roundoff. 2^-42 also covers both reductions and the stored pi constant.
const atanError = 2 ** -27 / 27 + 2 ** -42;
function atan(x, degree = 25) {
  let t = Math.abs(x);
  const reciprocal = t > 1;
  if (reciprocal) t = 1 / t;
  const shifted = t > 0.5;
  if (shifted) t = (1 - t) / (1 + t);
  const u = t * t;
  let a = 1 / degree;
  for (let j = (degree - 3) / 2; j >= 0; j--) a = 1 / (2 * j + 1) - u * a;
  a *= t;
  if (shifted) a = Math.PI / 4 - a;
  if (reciprocal) a = Math.PI / 2 - a;
  return x < 0 ? -a : a;
}
export const angle = (a) => [lower(atan(a[0]) - atanError), upper(atan(a[1]) + atanError)];
// Small aperture masses subtract nearby endpoint angles. Carry the
// same contracted Horner roundoff bound, with the alternating tail
// through degree 41. The ordinary degree-25 interval remains available.
const tightError = 2 ** -43 / 43 + 2 ** -42;
export const tightAngle = (a) => [lower(atan(a[0], 41) - tightError), upper(atan(a[1], 41) + tightError)];
export function hypotOne(x) {
  const l = x[0] <= 0 && x[1] >= 0 ? 0 : Math.min(Math.abs(x[0]), Math.abs(x[1])),
    h = Math.max(Math.abs(x[0]), Math.abs(x[1]));
  return sqrt([Math.max(1, lower(1 + lower(l * l))), upper(1 + upper(h * h))]);
}

// Enclose an elementary exponential with arithmetic operations. After range
// reduction the alternating series at orders nine and ten bounds exp(-x).
export function beerEnclosure(x) {
  const one=interval(1);
  if (x===0) return one;
  if (!(x>0) || !Number.isFinite(x)) return [0,1];
  let y=interval(x), squares=0;
  while (y[1]>0.25) { y=mul(y,interval(0.5)); squares++; }
  let sum=one,term=one,lower=0;
  for (let k=1;k<=10;k++) {
    term=div(mul(term,y),interval(k));
    sum=add(sum,k%2 ? [-term[1],-term[0]] : term);
    if (k===9) lower=sum[0];
  }
  let value=[Math.max(0,lower),Math.min(1,sum[1])];
  for (let k=0;k<squares;k++) {
    value=mul(value,value);
    value=[Math.max(0,value[0]),Math.min(1,value[1])];
  }
  return value;
}

export function logRatio(a, b, width) {
  const I = interval;
  // log(b/a)=2 atanh((b-a)/(b+a)). Range reduction and the positive
  // geometric tail bound enclose this elementary function in binary64.
  let u = div(width, add(b, a)),
    factor = 2;
  if (u[1] > 0.24) {
    let ratio = div(b, a);
    if (!ratio.every(Number.isFinite)) return [0, Infinity];
    do {
      ratio = sqrt(ratio);
      factor *= 2;
      u = div(add(ratio, [-1, -1]), add(ratio, I(1)));
    } while (u[1] > 0.24);
  }
  const v = mul(u, u);
  let power = I(1),
    sum = I(1);
  for (let k = 3; k <= 19; k += 2) {
    power = mul(power, v);
    sum = add(sum, div(power, I(k)));
  }
  const tail = div(mul(power, v), mul(I(21), add(I(1), [-v[1], -v[0]])));
  return mul(I(factor), mul(u, add(sum, [0, Math.max(0, tail[1])])));
}
