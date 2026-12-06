// Positive part of a radial sphere-pupil reward on one finite rectangle.
// For a circle-clipped footprint Green's identity replaces its area by
// four signed edge integrals. No new optical boundaries are constructed.
import { interval as I, add, mul, div, sqrt, angle } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  zero = I(0);
const sq = (a) => {
  const v = [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
  return mul(v, v);
};
export function planeCaptureExcess(rect, h, coefficient, charge, threshold) {
  const H = I(h),
    h2 = sq(H),
    C = I(coefficient),
    scale = div(C, H);
  const radius2 = charge ? Math.max(0, sub(I(threshold[1]), h2)[1]) : Infinity;
  if (!radius2) return 0;
  const limit = Number.isFinite(radius2) ? I(radius2) : undefined;
  const at = limit && sqrt(add(h2, limit));
  const u = limit ? div(C, mul(add(h2, limit), at)) : zero;
  const circle = limit && sub(div(mul(scale, limit), mul(at, add(at, H))), mul(I(0.5), mul(u, limit)));
  const [x, y] = rect;
  function edge(k, start, end) {
    if (!k || end <= start) return zero;
    const K = I(Math.abs(k)),
      k2 = sq(K),
      base = add(k2, h2);
    const cut = limit && sqrt(sub(limit, k2).map((x) => Math.max(0, x)));
    const theta = (v) => angle(div(v, K));
    function primitive(s) {
      if (!s) return zero;
      const a = Math.abs(s);
      const v = cut ? cut.map((q) => Math.min(q, a)) : I(a);
      const r = sqrt(add(base, sq(v)));
      const t = theta(v);
      const solid = sub(t, angle(div(mul(H, v), mul(K, r))));
      let p = sub(mul(scale, solid), mul(I(0.5), mul(u, mul(K, v))));
      if (limit && a > cut[0]) p = add(p, mul(circle, sub(theta(I(a)), t)));
      return s > 0 ? p : [-p[1], -p[0]];
    }
    const q = sub(primitive(end), primitive(start));
    return k > 0 ? q : [-q[1], -q[0]];
  }
  const sum = [
    edge(x[1], ...y),
    edge(-x[0], -y[1], -y[0]),
    edge(-y[0], ...x),
    edge(y[1], -x[1], -x[0]),
  ].reduce(add, zero);
  return Math.max(0, sum[1]);
}
