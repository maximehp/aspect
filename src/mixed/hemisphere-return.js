// A complete clear upper half-ball about the receiving point. See
// mixed-excursions.md. Radial primitive includes the exact contact
// singularity. Zero here means no lower proof.
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  tightAngle as angle,
  logRatio,
  beerEnclosure,
  pi,
} from '../elementary-interval.js';
const O = I(0),
  E = I(1);
const sub = (x, y) => add(x, [-y[1], -y[0]]),
  scale = (k, x) => mul(I(k), x);
const positive = (x) => (Number.isFinite(x[0]) ? Math.max(0, x[0]) : 0);
const sq = (x) => mul(x, x);
const magnitude = ([l, h]) => [Math.max(0, l, -h), Math.max(-l, h)];
const hypot = (x, y) => sqrt(add(sq(magnitude(x)), sq(magnitude(y))));
const asinH = (x) => {
  const h = hypot(x, E),
    s = add(h, x);
  return logRatio(E, s, sub(s, E));
};
// Integral on one signed edge from zero to u. Evaluate for positive
// h,u first, then use odd symmetry in either argument. Split only at
// the physical equator of the largest admitted half-ball.
function primitive(h, u, R) {
  if (!u || !h) return O;
  const sign = Math.sign(h) * Math.sign(u);
  const a = I(Math.abs(h)),
    b = I(Math.abs(u)),
    r = I(R);
  const cut = R > a[0] ? sqrt(mul(sub(r, a), add(r, a))) : O;
  const v = cut.map((t) => Math.min(b[0], Math.max(0, t)));
  let result = O;
  if (v[1] > 0) result = sub(mul(a, asinH(div(v, a))), div(mul(a, v), scale(3, r)));
  if (v[0] < b[0]) {
    const theta = angle(div(mul(a, sub(b, v)), add(sq(a), mul(b, v))));
    // Rationalize before dividing by a. Near contact both direction
    // cosines round to one while their difference still contributes.
    const B = hypot(a, b),
      V = hypot(a, v);
    const slope = div(mul(a, mul(sub(b, v), add(b, v))), mul(mul(B, V), add(mul(b, V), mul(v, B))));
    result = add(result, sub(mul(r, theta), div(mul(sq(r), slope), I(3))));
  }
  return scale(sign, result);
}
// Integral of 1/d-2/(3R) for d<=R and R²/(3d³) otherwise.
// The radial convolution with a rectangle decreases separately with
// absolute displacement from either midplane. Evaluate at the farthest
// displacement on the whole requested cell, shrinking only for rounding.
function shifted([l, h], x) {
  const center = scale(0.5, add(I(l), I(h))),
    a = magnitude(sub(x, center))[1];
  const w = scale(0.5, sub(I(h), I(l)))[0];
  return [sub(I(a), I(w))[1], add(I(a), I(w))[0]];
}
export function hemisphereMass(box, cell, R, work) {
  if (!(R > 0)) return 0;
  const q = box.map((r, j) => shifted(r, cell[j]));
  if (q.some(([l, h]) => !(l < h))) return 0;
  let sum = O;
  for (const j of [0, 1]) {
    const [l, h] = q[1 - j];
    for (const a of [-q[j][0], q[j][1]]) {
      sum = add(sum, sub(primitive(a, h, R), primitive(a, l, R)));
    }
  }
  if (work) work.edges = (work.edges ?? 0) + 4;
  return positive(sum);
}
export function hemisphereReturn(r, cell, sigma, scatter, color, work) {
  let R = r.H;
  for (const j of r.uv)
    R = Math.min(R, sub(I(cell[j][0]), I(r.box[j][0]))[0], sub(I(r.box[j][1]), I(cell[j][1]))[0]);
  const out = [0, 0, 0];
  if (!(R > 0)) return out;
  const x = r.uv.map((j) => cell[j]);
  for (const { box, unit } of r.uniform) {
    const mass = hemisphereMass(box, x, R, work);
    if (!mass) continue;
    const d = hypot(sub(box[0], x[0]), sub(box[1], x[1]));
    // For each donor the radial density divided by r is decreasing.
    // E r <= 2R/3, and the other leg is <= r+d.
    const length = add(d, div(scale(4, I(R)), I(3)));
    for (const c of [0, 1, 2]) {
      const T = beerEnclosure(mul(length, sigma[c])[1]);
      const gain = div(mul(mul(I(scatter[c]), I(color[c])), I(unit[c])), scale(4, pi));
      out[c] = positive(add(I(out[c]), mul(I(mass), mul(gain, T))));
    }
  }
  return out;
}
