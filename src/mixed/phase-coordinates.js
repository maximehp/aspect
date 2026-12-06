import { interval as I, add, mul, div, pi } from '../elementary-interval.js';
const zero = I(0),
  one = I(1),
  tau = mul(I(2), pi);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
// Bound both coordinates throughout a physical arc. Taylor at its middle
// has remainder below 1e-15 on [-pi,pi] after degree 30. Both functions
// are 1-Lipschitz in radians.
export function coordinates([l, h]) {
  const mid = (l + h) / 2,
    offset = mid > 0.5 ? sub(I(mid), one) : I(mid);
  const x = mul(tau, offset),
    span = mul(tau, I(Math.max(sub(I(mid), I(l))[1], sub(I(h), I(mid))[1])))[1];
  let term = one,
    c = one,
    s = zero;
  for (let j = 1; j <= 30; j++) {
    term = div(mul(term, x), I(j));
    const v = j % 4 < 2 ? term : neg(term);
    if (j % 2) s = add(s, v);
    else c = add(c, v);
  }
  const error = add(I(span), I(1e-15))[1];
  return [c, s].map((v) => [Math.max(-1, sub(v, I(error))[0]), Math.min(1, add(v, I(error))[1])]);
}
