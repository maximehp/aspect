// Exact continuous rectangular moments of two affine projected heights
// over (d+x²+y²)². The sole non-elementary primitive is inverse tangent
// integral Ti2 on [0,1]. No lighting or geometric variables are discretized.
import { interval as I, add, mul, div, sqrt, pi, tightAngle, logRatio } from '../elementary-interval.js';
const zero = I(0),
  one = I(1),
  neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  scale = (x, k) => mul(x, I(k));
const abs = (x) => [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])],
  sq = (x) => mul(abs(x), abs(x));
const log = (x) =>
  x[0] >= 1
    ? logRatio(one, x, sub(x, one))
    : x[1] <= 1
      ? neg(logRatio(x, one, sub(one, x)))
      : [sub(one, div(one, x))[0], sub(x, one)[1]];
// A_k = integral_0^1 (-log t)(1-t²)^k dt. Euler's change gives
// Ti2(x)=x/(1+x²) sum A_k z^k, z=x²/(1+x²)<=1/2.
// A_k<=1, so the omitted contribution is at most x 2^-52.
const coefficients = [one];
let beta = one;
for (let k = 1; k < 52; k++) {
  beta = div(scale(beta, 2 * k), I(2 * k + 1));
  coefficients.push(div(add(scale(coefficients[k - 1], 2 * k), beta), I(2 * k + 1)));
}
export function inverseTangentIntegral(x) {
  const t = [Math.max(0, x[0]), Math.min(1, x[1])],
    s = sq(t),
    den = add(one, s),
    z = div(s, den);
  let p = coefficients.at(-1);
  for (let j = coefficients.length - 2; j >= 0; j--) p = add(coefficients[j], mul(z, p));
  return mul(t, add(div(p, den), [0, 2 ** -52]));
}
// Substitute x=sqrt(d)sinh(A). The remaining angle is the difference
// atan(exp(B-A))-atan(exp(-B-A)), B=asinh(y/sqrt(d)).
function corner(x, y, d) {
  const u = sqrt(d),
    ratio = (t) => div(u, add(abs(t), sqrt(add(d, sq(t)))));
  const a = ratio(x),
    b = ratio(y);
  const large = a.map((v, i) => Math.max(v, b[i])),
    small = a.map((v, i) => Math.min(v, b[i]));
  const value = add(
    sub(inverseTangentIntegral(mul(a, b)), inverseTangentIntegral(div(small, large))),
    neg(scale(mul(pi, log(large)), 0.5)),
  );
  if ((x[0] <= 0 && x[1] >= 0) || (y[0] <= 0 && y[1] >= 0)) return [-abs(value)[1], abs(value)[1]];
  const negativeX = x[0] < 0, negativeY = y[0] < 0;
  return negativeX === negativeY ? value : neg(value);
}
function edge(x, range, d) {
  const h = add(d, sq(x)),
    r = sqrt(h);
  function primitive(t) {
    const q = add(h, sq(t)),
      l = log(q),
      a = div(tightAngle(div(t, r)), r);
    return [
      a,
      scale(l, 0.5),
      sub(t, mul(h, a)),
      add(mul(t, sub(l, I(2))), scale(mul(h, a), 2)),
      scale(mul(q, sub(l, one)), 0.5),
    ];
  }
  const low = primitive(range[0]);
  return primitive(range[1]).map((v, j) => sub(v, low[j]));
}
export function rectangleMoments(X, Y, d) {
  if (!(d[0] > 0)) return;
  const sides = (range, other) => {
    const [l, h] = range,
      L = edge(l, other, d),
      R = edge(h, other, d);
    return (i, j) => {
      let a = L[j],
        b = R[j];
      for (let k = 0; k < i; k++) {
        a = mul(a, l);
        b = mul(b, h);
      }
      return sub(b, a);
    };
  };
  const x = sides(X, Y),
    y = sides(Y, X);
  const J = sub(
    sub(corner(X[1], Y[1], d), corner(X[1], Y[0], d)),
    sub(corner(X[0], Y[1], d), corner(X[0], Y[0], d)),
  );
  const trace = sub(mul(sub(X[1], X[0]), sub(Y[1], Y[0])), mul(d, J));
  const difference = scale(sub(x(1, 3), y(1, 3)), 0.5);
  // N[i][j] integrates x^i y^j/Q. M integrates the same over Q².
  const N = [
    [J, scale(y(0, 3), 0.5), scale(sub(trace, difference), 0.5)],
    [scale(x(0, 3), 0.5), scale(x(0, 4), 0.5)],
    [scale(add(trace, difference), 0.5)],
  ];
  const base = div(add(x(1, 0), y(1, 0)), scale(d, 2));
  function M(i, j) {
    if (i) return scale(sub(i > 1 ? scale(N[i - 2][j], i - 1) : zero, x(i - 1, j)), 0.5);
    if (j) return scale(sub(j > 1 ? scale(N[0][j - 2], j - 1) : zero, y(j - 1, 0)), 0.5);
    return base;
  }
  return { N, M };
}
export function jointRadial(box, uv, center, v, factors) {
  const [x, y] = uv,
    k = 3 - x - y;
  const d = add(v, sq(sub(box[k], center[k])));
  const range = (j) => box[j].map((t) => sub(I(t), center[j]));
  const law = rectangleMoments(range(x), range(y), d);
  if (!law) return;
  let terms = [{ i: 0, j: 0, w: one }];
  for (const f of factors) {
    const a = scale(sub(f.axis === k ? box[k] : center[f.axis], f.plane), f.sign);
    const next = terms.map((t) => ({ ...t, w: mul(t.w, a) }));
    if (f.axis !== k)
      for (const t of terms)
        next.push({ i: t.i + Number(f.axis === x), j: t.j + Number(f.axis === y), w: scale(t.w, f.sign) });
    terms = next;
  }
  const sum = (f) => terms.reduce((s, { i, j, w }) => add(s, mul(w, f(i, j))), zero);
  const mass = sum(law.M);
  if (!(mass[0] > 0)) return;
  const a = div(
      sum((i, j) => law.M(i + 1, j)),
      mass,
    ),
    b = div(
      sum((i, j) => law.M(i, j + 1)),
      mass,
    );
  const radius = sub(
    div(
      sum((i, j) => law.N[i][j]),
      mass,
    ),
    d,
  );
  const mean = box.slice();
  mean[x] = add(center[x], a);
  mean[y] = add(center[y], b);
  const variance = sub(radius, add(sq(a), sq(b)));
  if (!(variance[1] >= 0 && [mass,variance,...mean].flat().every(Number.isFinite))) return;
  return { mass, mean, variance };
}
