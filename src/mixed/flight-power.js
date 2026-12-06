// A fixed donor Y illuminates a whole receiving chord P--Q.
// Its mean inverse-square kernel is atan2(H,B)/H, where
// H=|(P-Y) cross (Q-Y)| and B=(P-Y).(Q-Y). Both partial
// derivatives are nonpositive, including obtuse viewing angles.
import { interval as I, add, mul, div, sqrt, angle, pi } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((v, x, j) => add(v, mul(x, b[j])), I(0));
const diff = (a, b) => a.map((x, j) => sub(x, b[j]));
function norm2(a) {
  const near = a.map(([l, h]) => I(Math.max(0, l, -h)));
  return Math.max(0, dot(near, near)[0]);
}
function reciprocal(H, B) {
  if (!(H > 0)) return B > 0 ? div(one, I(B))[1] : Infinity;
  // atan2(H,B) = pi/2 - atan(B/H), with a safe small-angle cap.
  const theta = sub(mul(I(0.5), pi), angle(div(I(B), I(H))));
  const cap = B > 0 ? div(one, I(B))[1] : Infinity;
  const result = div(theta, I(H))[1];
  return result > 0 ? Math.min(cap, result) : cap;
}
export function flightPower(p, q) {
  const v = diff(q, p),
    length2 = dot(v, v);
  const mid = p.map((x, j) => mul(I(0.5), add(x, q[j])));
  const quarter = mul(I(0.25), length2);
  return function kernel(box) {
    const a = diff(mid, box);
    const moment = axes.map((j) => {
      const s = (j + 1) % 3,
        t = (j + 2) % 3;
      return sub(mul(a[s], v[t]), mul(a[t], v[s]));
    });
    const B = sub(I(norm2(a)), quarter)[0];
    // For a diffuse power price the two elementary angle inequalities
    // suffice. Keep this whole comparison algebraic across all donors.
    const h = Math.max(...moment.map(([l, r]) => Math.max(l, -r)));
    const angular = h > 0 ? div(B >= 0 ? mul(I(0.5), pi) : pi, I(h))[1] : Infinity;
    const price = B > 0 ? Math.min(angular, div(one, I(B))[1]) : angular;
    const H2 = norm2(moment);
    const inverse = () => reciprocal(sqrt(I(H2))[0], B);
    // Every line from the chord hitting a ball lies in its apparent
    // cap. Rationalizing the cap fraction preserves distant sources.
    function ball(radius) {
      const mean = inverse();
      const r2 = mul(I(radius), I(radius));
      let d2 = length2[1] > 0 ? div(I(H2), I(length2[1]))[0] : 0;
      if (dot(diff(p, box), v)[0] >= 0) d2 = Math.max(d2, norm2(diff(p, box)));
      if (dot(diff(q, box), v)[1] <= 0) d2 = Math.max(d2, norm2(diff(q, box)));
      const cosine = d2 > r2[1] ? sqrt(sub(one, div(r2, I(d2))))[0] : 0;
      if (!Number.isFinite(mean)) return 0.5;
      const mass = div(mul(r2, I(mean)), mul(I(2), add(one, I(cosine))))[1];
      return Number.isFinite(mass) ? Math.min(0.5, mass) : 0.5;
    }
    return { price, inverse, ball };
  };
}

// Each diffuse donor has a brightness cap and a return per unit
// absorbed power. Spend the one common budget in descending return
// order. Round the cost down and the remaining power up.
export function sharedFlightPower(rows, power) {
  if (!power) return 0;
  let total = 0;
  for (const { cap, price } of rows.sort((a, b) => b.price - a.price)) {
    if (!(cap > 0) || price === 0) continue;
    if (!(price > 0) || !Number.isFinite(price) || !Number.isFinite(power)) {
      total = add(I(total), I(cap))[1];
      continue;
    }
    const value = Math.min(cap, mul(I(power), I(price))[1]);
    total = add(I(total), I(value))[1];
    const cost = div(I(value), I(price))[0];
    const spent = cost > 0 ? cost : 0;
    power = sub(I(power), I(spent))[1];
    if (!(power > 0)) break;
  }
  return total;
}
