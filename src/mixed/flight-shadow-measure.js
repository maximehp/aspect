// Project a whole obstruction onto an arbitrary straight flight. For a
// fixed material point q, its transverse crossing time is a ratio of two
// affine functions of the source point. Thus it is a weighted average of
// the four corner times whenever the denominators have a common sign.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const neg = (x) => [-x[1], -x[0]];
const sub = (a, b) => add(a, neg(b));
const signed = (x, s) => (s > 0 ? x : neg(x));

function corner(box, k, j, sign, gate, depth, X, Y) {
  const gap = sub(depth, X);
  if (!(gap[0] > 0)) return;
  function limit(side) {
    const slope = div(signed(sub(box[j], Y), side), gap)[1];
    if (!box.support || !Number.isFinite(slope)) return slope;
    // Evaluate the native support at the enclosing slope. Divide the
    // remaining signed excess by the same positive axial separation.
    const h = box.support(j, side, k, slope, sign, gate);
    const excess = add(sub(I(h), signed(Y, side)), mul(I(slope), X));
    const improved = add(I(slope), div(excess, gap))[1];
    return Number.isFinite(improved) ? Math.min(slope, improved) : slope;
  }
  const slopes = [-limit(-1), limit(1)];
  if (!slopes.every(Number.isFinite) || slopes[0] > slopes[1]) return;
  return { X, Y, gap, slopes };
}

function clearLength(corners, x, y, v, w, a, b) {
  let direction,
    maximum = 0,
    left = I(0),
    right = I(0);
  for (const { X, Y, gap, slopes } of corners) {
    const speed = sub(w, mul(v, slopes));
    const sign = speed[0] > 0 ? 1 : speed[1] < 0 ? -1 : 0;
    if (!sign || (direction && direction !== sign)) return 0;
    direction = sign;
    const D = mul(gap, signed(speed, sign));
    maximum = Math.max(maximum, D[1]);
    // A fractional linear function with no pole attains both extremes
    // at endpoints. This keeps the same slope in numerator and speed.
    const times = slopes.map((m) => {
      const offset = add(sub(Y, y), mul(I(m), sub(x, X)));
      return div(signed(offset, sign), signed(sub(w, mul(I(m), v)), sign));
    });
    const l = Math.min(b, times[0][0], times[1][0]);
    const h = Math.max(a, times[0][1], times[1][1]);
    left = add(left, mul(D, sub(I(l), I(a))));
    right = add(right, mul(D, sub(I(b), I(h))));
  }
  // Clip each corner before averaging. The resulting clear prefix and
  // suffix are disjoint, including when the entire shadow misses. Their
  // positive parts dominate the positive parts of the mean numerators
  // divided by the largest denominator. Each corner weight integrates
  // to one quarter over the continuous uniform source.
  const total = add(I(Math.max(0, left[0])), I(Math.max(0, right[0])));
  const value = div(total, mul(I(4), I(maximum)))[0];
  return Number.isFinite(value) ? Math.max(0, value) : 0;
}

export function flightShadowMeasure(box, k, sign, gate, depth, Q, Qx) {
  const rows = [];
  for (let j = 0; j < 3; j++)
    if (j !== k) {
      const corners = Q.map((q, i) => corner(box, k, j, sign, gate, depth, Qx[i], q[j]));
      if (corners.every(Boolean)) rows.push({ j, corners });
    }
  return (x, v, p, d, a, b) =>
    rows.reduce((best, { j, corners }) => Math.max(best, clearLength(corners, x, p[j], v, d[j], a, b)), 0);
}
