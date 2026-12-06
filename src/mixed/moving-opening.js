// The cut at the receiver's lateral coordinate is implicit. Stretch
// the two halves of a common reference opening to either side of that
// cut. Their Jacobians add to two. Under this mixture even the cubic
// second moment reduces to a quadratic. No moving corner integrations.
import { reverseTilt } from './reciprocal-opening.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a),
  scale = (a, x) => mul(a, I(x)),
  mid = ([a, b]) => a / 2 + b / 2;
const upper = (a, b, c, r) => {
  // Maximum of a+b*t+c*t². Bound linear and quadratic coefficient
  // errors separately. The sign of the true curvature need not be known.
  const B = mid(b),
    C = c[1],
    f = (t) => add(a, mul(t, add(I(B), scale(t, C))))[1];
  let v = Math.max(f(I(r[0])), f(I(r[1])));
  if (C < 0) {
    const p = div(I(B), scale(I(-C), 2));
    if (!p.every(Number.isFinite)) return Infinity;
    if (p[1] >= r[0] && p[0] <= r[1]) v = Math.max(v, f([Math.max(r[0], p[0]), Math.min(r[1], p[1])]));
  }
  return add(I(v), mul(sub(b, I(B)), r))[1];
};
export function movingOpening(drive, Y, T, next, target, color, sigma, counts, cache) {
  const k = 3 - next.a - next.b,
    plane = next.plane,
    box = target.slice();
  box[k] = [Math.max(T[0], target[k][0]), Math.min(T[1], target[k][1])];
  if (!(box[k][1] > box[k][0])) return;
  const c = scale(add(I(T[0]), I(T[1])), 0.5),
    L = scale(sub(I(T[1]), I(T[0])), 0.5),
    w = mid(L);
  // Any positive reference width and pole work. Charge the exact Jacobian L/w.
  const x = Math.min(Math.abs(mid(target[next.a]) - mid(plane)), mid(Y[1]) / 3);
  if (!(x > 0 && w > 0)) return;
  const key = ['moving', ...Y.flat(), w, x].join(',');
  if (!cache.has(key)) {
    cache.set(key, reverseTilt(Y, [0, w], x, 0));
    counts.movingCorners = (counts.movingCorners ?? 0) + 4;
  }
  const q = cache.get(key);
  if (!q) return;
  const h = div(L, I(w)),
    mean = sub(I(1), scale(div(q.u, I(w)), 2));
  const variance = add(sub(scale(mean, 2), I(1)), scale(div(q.lateral2, sq(I(w))), 3));
  const vertical = sub(q.r, q.lateral2),
    r = add(vertical, mul(sq(h), q.lateral2));
  const beta = scale(div(q.lateral2, sq(I(w))), 3);
  const alpha = scale(div(q.fraction, mul(sq(I(w)), q.B)), 3);
  const v = div(add(q.cosine2, mul(sq(h), q.fraction)), q.B);
  if (!(v[0] > 0 && alpha[0] >= 0 && alpha[1] < 1)) return;
  const angle = sqrt(I(Math.min(1, q.cosine2[1])));
  const channels = drive.map(({ m, t, r: p }, j) => {
    if (!(m[0] > 0 && color[j] > 0)) return;
    const t0 = div(t, m),
      a = add(r, sub(add(div(p, m), sq(c)), scale(mul(t0, c), 2))),
      b = scale(mul(mean, sub(c, t0)), 2);
    const gain = div(scale(mul(m, mul(q.m, h)), 2 * color[j]), mul(pi, mul(angle, sq(q.B))));
    // Tangent in the two squared distances. The exponential of the
    // negative sum of lengths is jointly convex. This costs one
    // elementary enclosure at setup, none at a point or a restriction.
    const d = I(mid(a)),
      v0 = I(mid(r) + x * x);
    if (!(d[0] > 0 && v0[0] > 0)) return;
    const D = sqrt(d),
      V = sqrt(v0),
      s = I(sigma[j][1]);
    const base = beerEnclosure(mul(s, add(D, V))[1]);
    return { a, b, gain: mul(gain, base), d, v0, sd: div(s, scale(D, 2)), sv: div(s, scale(V, 2)) };
  });
  function energy(t, V, point = false) {
    return channels.map((q) => {
      if (!q) return 0;
      const D = point ? add(q.a, mul(t, add(q.b, mul(variance, t))))[1] : upper(q.a, q.b, variance, t);
      if (!(D > 0 && Number.isFinite(D))) return 0;
      const beer = add(I(1), add(mul(q.sd, sub(q.d, I(D))), mul(q.sv, sub(q.v0, I(V)))));
      if (!(beer[0] > 0)) return 0;
      const p = div(mul(q.gain, beer), sq(I(D)))[0];
      return p > 0 && Number.isFinite(p) ? p : 0;
    });
  }
  const height = { axis: next.a, plane, sign: next.donorSign };
  counts.movingLaws = (counts.movingLaws ?? 0) + 1;
  return {
    box,
    pointLower(cell, work) {
      if (work) work.movingPoints = (work.movingPoints ?? 0) + 1;
      const t = sub(cell[k], c),
        X = sub(cell[height.axis], plane);
      const H = scale(X, height.sign);
      const V = add(add(sq(X), r), mul(beta, sq(t)));
      const Q = add(add(sq(X), v), mul(alpha, sq(t)));
      if (!(H[0] > 0 && Q[1] > 0 && V[1] > 0)) return [0, 0, 0];
      const price = div(H, sq(I(Q[1])));
      return energy(t, V[1], true).map((p) => Math.max(0, scale(price, p)[0]));
    },
    restrict(cell, work) {
      if (work) work.movingReads = (work.movingReads ?? 0) + 1;
      const t = sub(cell[k], c),
        X = sub(cell[height.axis], plane);
      const V = add(add(sq(X), r), mul(beta, sq(t)));
      // Majorize X²+alpha*t²+v by an isotropic squared distance.
      // Match slope at the centre of the restriction and retain the
      // concave quadratic correction on its entire physical extent.
      const center = cell.map((q) => I(mid(q)));
      center[height.axis] = I(mid(plane));
      center[k] = I(mid(add(c, scale(sub(I(1), alpha), mid(t)))));
      const shift = sub(center[k], c);
      let residual = I(upper(sub(v, sq(shift)), scale(shift, 2), sub(alpha, I(1)), t));
      residual = add(
        residual,
        mul(
          sub(plane, center[height.axis]),
          sub(add(plane, center[height.axis]), scale(cell[height.axis], 2)),
        ),
      );
      if (!(residual[1] > 0 && V[1] > 0)) return;
      const power = energy(t, V[1]);
      return { box: cell, height, center, v: I(residual[1]), power, gain: 1 };
    },
  };
}
