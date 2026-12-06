// Integrate the SAME edge law over a further finite receiving aperture.
// Its next cosine can be constant, lateral, or along the first height.
// In the last case a chord (or upper tangent for negative slope) in H²
// preserves a positive lower integral across the entire height interval.
import { projectedDomain } from './projected-exposure.js';
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  tightAngle,
  logRatio,
  beerEnclosure,
} from '../elementary-interval.js';
const O = I(0),
  U = I(1),
  axes = [0, 1, 2],
  neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  scale = (x, k) => mul(x, I(k));
const sq = (x) => {
  const a = [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
  return mul(a, a);
};
const choose = [[1], [1, 1], [1, 2, 1], [1, 3, 3, 1], [1, 4, 6, 4, 1]],
  fact = [1, 1, 2, 6, 24];
const log = (q) =>
  q[0] >= 1
    ? logRatio(U, q, sub(q, U))
    : q[1] <= 1
      ? neg(logRatio(q, U, sub(U, q)))
      : [sub(U, div(U, I(q[0])))[0], sub(q, U)[1]];
// nth antiderivative from zero of u^p log(u²+d).
function primitive(u, d, N, work) {
  work.transverseCorners = (work.transverseCorners ?? 0) + 1;
  const q = add(sq(u), d);
  if (!(q[0] > 0)) {
    // The logarithm diverges at a shared corner but every required
    // primitive vanishes there. On the segment |t|<=r and d>=0,
    // the negative log part is at most 4/sqrt(|t|), the positive
    // part at most q.high. Integrate before enclosing the endpoint.
    const radius = I(Math.max(-u[0], u[1]));
    const integral = add(scale(sqrt(radius), 8), mul(radius, I(Math.max(0, q[1]))));
    return (n, p) => {
      let v = integral;
      for (let j = 0; j < n + p - 1; j++) v = mul(v, radius);
      const bound = div(v, I(fact[n - 1]))[1];
      return [-bound, bound];
    };
  }
  const r = sqrt(d),
    L = log(q),
    J = [O, scale(L, 0.5)],
    V = [],
    P = [U];
  // d times J0 remains finite as the shared height tends to zero.
  const angle = r[0] > 0 ? tightAngle(div(u, r)) : [-1.571, 1.571];
  for (let i = 0; i < N; i++) {
    P.push(mul(P[i], u));
    J.push(sub(div(P[i + 1], I(i + 1)), i ? mul(d, J[i]) : mul(r, angle)));
    V.push(div(sub(mul(P[i + 1], L), scale(J[i + 2], 2)), I(i + 1)));
  }
  return (n, p) => {
    let v = O;
    for (let j = 0; j < n; j++)
      v = add(v, scale(mul(P[n - 1 - j], V[p + j]), choose[n - 1][j] * (j % 2 ? -1 : 1)));
    return div(v, I(fact[n - 1]));
  };
}
// Retain only the last physical aperture for this immutable source law.
const moments = new WeakMap();
export function transverseArea(law, g, box, projection, sigma, work = {}, bySource) {
  const x = 3 - g.a - g.b;
  const range = box.map(([l, h], i) => [Math.max(l, law.target[i][0]), Math.min(h, law.target[i][1])]);
  const height = (t) => scale(sub(I(t), g.plane), g.donorSign);
  const l = height(range[g.a][+(g.donorSign < 0)]),
    h = height(range[g.a][+(g.donorSign > 0)]);
  const [L, R] = range[x];
  if (g.plane[0] === g.plane[1] && range[g.a][+(g.donorSign < 0)] === g.plane[0]) l[0] = l[1] = 0;
  if (!(l[0] >= 0 && h[0] > l[1] && R > L)) return;
  let intercept = U,
    slope = 0,
    slopeH = 0;
  if (projection) {
    const { b, sign, targetBox } = projection;
    if (b === g.b) intercept = scale(sub(g.targetBox[b], targetBox[b]), sign);
    else if (b === x) {
      intercept = scale(targetBox[b], -sign);
      slope = sign;
    } else {
      intercept = scale(sub(g.plane, targetBox[b]), sign);
      slopeH = sign * g.donorSign;
    }
  }
  const width = add(l, h),
    constant = slopeH >= 0 ? mul(l, h) : sq(scale(width, 0.5));
  const address = range.join(',');
  let entry = moments.get(law.parts);
  if (entry?.address !== address) {
    const rows = [];
    for (const part of law.parts) {
      const { key, a, b, edges, power } = part;
      let M = O,
        X = O,
        H2 = O,
        D = O;
      const far = sqrt(add(add(sq(h), b), sq(sub([edges[0].p[0], edges.at(-1).p[1]], [L, R]))));
      for (const { p, c } of edges) {
        const P = [
          add(c[0], mul(p, add(c[1], mul(p, c[2])))),
          add(c[1], scale(mul(p, c[2]), 2)),
          scale(c[2], 2),
        ];
        for (const [q, signX] of [
          [L, -1],
          [R, 1],
        ]) {
          for (const [Y, sy] of [
            [a, 1],
            [b, -1],
          ])
            for (const [T, st] of [
              [sq(l), -1],
              [sq(h), 1],
            ]) {
              const B = primitive(sub(p, I(q)), add(Y, T), 6, work);
              const V = [2, 3, 4, 5].map((n) => B(n, 0));
              for (let i = 0; i < 3; i++) {
                const coeff = scale(P[i], -signX * sy * st * (i % 2 ? -1 : 1));
                const z = neg(add(mul(Y, V[i]), B(i + 2, 2)));
                M = add(M, mul(coeff, V[i]));
                X = add(X, mul(coeff, add(scale(V[i], q), V[i + 1])));
                H2 = add(H2, mul(coeff, z));
                D = add(D, mul(coeff, sub(z, mul(T, V[i]))));
              }
            }
        }
      }
      rows.push({ part, key, M, X, H2, D, far, power, edges, a, b });
    }
    entry = { address, rows };
    moments.set(law.parts, entry);
  } else work.transverseMomentReuse = (work.transverseMomentReuse ?? 0) + 1;
  const peak = projection
    ? scale(sub(range[projection.b], projection.targetBox[projection.b]), projection.sign)[1]
    : 1;
  const total = [O, O, O];
  let domain;
  for (const { part, key, M, X, H2, D, far, power, edges, a, b } of entry.rows) {
    let sum = mul(intercept, M);
    if (slope) sum = add(sum, scale(X, slope));
    if (slopeH) sum = add(sum, scale(div(add(H2, mul(constant, M)), width), slopeH));
    // Cancellation can consume the signed lower mass. The quartic comparison
    // prices the complete finite aperture including its next projection.
    let length;
    if (!(sum[0] > 0 && Number.isFinite(sum[0]))) {
      domain ??= projectedDomain([L, R], l, h, intercept, slope, slopeH) ?? false;
      const reduced = domain && domain(edges, a, b);
      if (!reduced) continue;
      work.projectedDomains = (work.projectedDomains ?? 0) + 1;
      sum = scale(I(reduced.mass), 2);
      length = reduced.length;
    } else {
      // Charge the actual positive projection when bounding distance.
      // The signed chord comparison only supplies the lower mass.
      const q = div(scale(D, peak), sum)[1];
      length = q > 0 && Number.isFinite(q) ? Math.min(far[1], sqrt(I(q))[1]) : far[1];
    }
    for (const i of axes) {
      const T = beerEnclosure(mul(sigma[i], I(length))[1]);
      const value = scale(mul(mul(power[i], sum), T), 0.5);
      total[i] = add(total[i], value);
      bySource?.take(key, i, value, part);
    }
  }
  return total.map((t) => (Number.isFinite(t[0]) ? Math.max(0, t[0]) : 0));
}
