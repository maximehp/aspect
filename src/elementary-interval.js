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
export const sqrt = (a) => [sqrtAt(Math.max(0, a[0]))[0], sqrtAt(a[1])[1]];
export const pi = [3.141592653589793, 3.1415926535897936];
// Reduce to |u|<=1/2 by reciprocal and pi/4 symmetries. The alternating
// remainder after u^25/25 is at most 2^-27/27. All Horner intermediates
// have magnitude <=2; contraction by u²<=1/4 bounds the propagated binary
// roundoff. 2^-42 also covers both reductions and the stored pi constant.
const atanError = 2 ** -27 / 27 + 2 ** -42;
function atan(x) {
  let t = Math.abs(x);
  const reciprocal = t > 1;
  if (reciprocal) t = 1 / t;
  const shifted = t > 0.5;
  if (shifted) t = (1 - t) / (1 + t);
  const u = t * t;
  let a = 1 / 25;
  for (let j = 11; j >= 0; j--) a = 1 / (2 * j + 1) - u * a;
  a *= t;
  if (shifted) a = Math.PI / 4 - a;
  if (reciprocal) a = Math.PI / 2 - a;
  return x < 0 ? -a : a;
}
export const angle = (a) => [lower(atan(a[0]) - atanError), upper(atan(a[1]) + atanError)];
export function hypotOne(x) {
  const l = x[0] <= 0 && x[1] >= 0 ? 0 : Math.min(Math.abs(x[0]), Math.abs(x[1])),
    h = Math.max(Math.abs(x[0]), Math.abs(x[1]));
  return sqrt([Math.max(1, lower(1 + lower(l * l))), upper(1 + upper(h * h))]);
}
