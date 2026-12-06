// A returning receiver can lie on the launch plane. Under a pair of
// independent lateral displacements of radius r the collision moves
// by at most r and the launch by at most 2r. Keep the common depth z
// until both angular measures have been integrated. This stays finite
// at contact and uses no reflected or collision samples.
import { interval as I, add, mul, div, pi, angle, sqrt, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (a, k) => mul(a, I(k));
const sq = (x) => {
  const l = I(Math.max(0, x[0], -x[1])),
    h = I(Math.max(-x[0], x[1]));
  return [Math.max(0, mul(l, l)[0]), mul(h, h)[1]];
};
const pos = (x) => (x > 0 && Number.isFinite(x) ? x : 0);
export function diskDepth(r, lo, hi) {
  const R = I(r),
    r2 = sq(R);
  function at(z) {
    const Z = I(z),
      d = sqrt(add(sq(Z), r2));
    const w = add(mul(R, angle(div(Z, R))), div(r2, d));
    // z² W = r²(1-z/d-W)
    return [w, sub(sub(Z, d), w)];
  }
  const a = at(lo),
    b = at(hi),
    mass = sub(b[0], a[0]);
  if (!(mass[0] > 0)) return;
  const second = div(mul(r2, sub(b[1], a[1])), mass);
  if (!(second[1] > 0 && Number.isFinite(second[1]))) return;
  return { mass, second };
}
export function returningFlightDisks(box, k, domain, sign, law, coeff, sigma) {
  const uv = axes.filter((j) => j !== k);
  const z = domain[k].map((x) => scale(sub(I(x), box[k]), sign)).sort((a, b) => a[0] - b[0]);
  const lo = Math.max(0, z[0][1]),
    hi = z[1][0];
  if (!(hi > lo)) return;
  const { axis: a, sign: s, plane } = law.height;
  return (P, color) => {
    const H = scale(sub(P[a], plane), s);
    if (!(H[0] > 0)) return;
    const delta = P.map((x, j) => sub(x, law.center[j]));
    const q = delta.reduce((v, x) => add(v, sq(x)), law.v);
    // Each centred radial density decreases, hence E|u|²,E|v|²
    // <= r²/2. Odd moments vanish. The linear height tilt changes
    // the q coefficient by s*(P_a-m_a)/H when a is transverse.
    const slope = a === k ? one : add(one, div(scale(delta[a], s), H));
    const c = Math.max(0, slope[1]);
    let r = c > 0 ? Math.sqrt(q[1] / (3 * c)) : Infinity;
    for (const j of uv)
      for (const [b, f] of [
        [domain, 1],
        [box, 0.5],
      ]) {
        r = Math.min(r, scale(sub(P[j], I(b[j][0])), f)[0], scale(sub(I(b[j][1]), P[j]), f)[0]);
      }
    if (!(r > 0 && Number.isFinite(r))) return;
    const depth = diskDepth(r, lo, hi);
    if (!depth) return;
    const r2 = sq(I(r)),
      Q = add(q, scale(r2, c));
    if (!(Q[1] > 0)) return;
    const density = div(mul(scale(pi, 2), mul(H, depth.mass)), sq(I(Q[1])));
    const length = scale(sqrt(add(depth.second, scale(r2, 0.5))), 2);
    return coeff.map((p, i) =>
      pos(mul(scale(mul(p, density), color[i]), beerEnclosure(mul(sigma[i], length)[1]))[0]),
    );
  };
}
