// Follow the receiving point's projection onto a perpendicular luminous
// rectangle. In coordinates X=P+H(u,v), projected area H² du dv cancels
// the inverse distance. Keep the moving origin P, including its distance
// from the true projection when the latter lies outside the donor.
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  pi,
  angle,
  logRatio,
  beerEnclosure,
} from '../elementary-interval.js';
const axes = [0, 1, 2],
  O = I(0),
  E = I(1),
  neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b)),
  twice = (a) => mul(I(2), a);
const sq = (a) => {
  const b = [Math.max(0, a[0], -a[1]), Math.max(Math.abs(a[0]), Math.abs(a[1]))];
  return mul(b, b);
};
const width = (r) => sub(I(r[1]), I(r[0]));
const h = (x, sign, plane) => mul(I(sign), sub(x, plane));
const gap = (r, s) => Math.max(...sub(r, s).map(Math.abs));
// Moments under u/(1+u²)² and 1/(1+v²)². Their product is a
// lower density because (1+u²)(1+v²) >= 1+u²+v².
function slope(t, weighted) {
  const x = I(t),
    q = sq(x),
    d = add(E, q),
    a = angle(x);
  const J = [div(add(a, div(x, d)), I(2)), div(q, twice(d))];
  J.push(sub(a, J[0]), sub(div(logRatio(E, d, q), I(2)), J[1]), sub(sub(x, a), sub(a, J[0])));
  const [m, p, b, c] = J.slice(+weighted);
  if (!(m[0] > 0)) return;
  const u = div(p, m),
    v = sub(div(b, m), sq(u)),
    third = sub(sub(div(c, m), mul(sq(u), u)), mul(I(3), mul(u, v)));
  return { m, u, v, third };
}
// In local donor coordinates (x,z), add power*height into affine M.
// D=sum power*height*q = M*(x²+z²)+T, with T quadratic.
// Holder yields sum power*height/q² >= M³/D² after averaging too.
// Distinct last owners are disjoint even when their lit regions overlap.
function polynomial(rows, c, g, z, origin) {
  const M = [O, O, O],
    T = [O, O, O, O, O, O],
    index = [
      [0, 1, 2],
      [1, 3, 4],
      [2, 4, 5],
    ];
  for (const r of rows) {
    if (!r.power[c]) continue;
    const v = r.height,
      d = origin.map((x, j) => sub(x, r.center[j]));
    const A = [
      h(origin[v.axis], v.sign, v.plane),
      I(v.axis === g.b ? v.sign : 0),
      I(v.axis === z ? v.sign : 0),
    ];
    const B = [d.reduce((s, x) => add(s, sq(x)), r.v), twice(d[g.b]), twice(d[z])];
    for (const i of axes) {
      const w = mul(I(r.power[c]), A[i]);
      M[i] = add(M[i], w);
      for (const j of axes) {
        const k = index[i][j];
        T[k] = add(T[k], mul(w, B[j]));
      }
    }
  }
  return { M, T };
}
function evaluate({ M, T }, x, y) {
  const X = add(sq(x.u), x.v),
    Y = add(sq(y.u), y.v);
  const m = add(M[0], add(mul(M[1], x.u), mul(M[2], y.u)));
  if (!(m[0] > 0)) return 0;
  const cov = (t) => add(t.third, mul(twice(t.u), t.v));
  let d = add(mul(m, add(X, Y)), add(mul(M[1], cov(x)), mul(M[2], cov(y))));
  const terms = [E, x.u, y.u, X, mul(x.u, y.u), Y];
  for (let j = 0; j < 6; j++) d = add(d, mul(T[j], terms[j]));
  return d[1] > 0 ? Math.max(0, div(mul(sq(m), m), sq(I(d[1])))[0]) : 0;
}
export function perspectiveReturn(g, source, target, rows, color, sigma) {
  const { a, b, sign, donorSign, plane } = g,
    z = 3 - a - b;
  if (a === b || !rows.length) return;
  const Hmax = h(target[a], donorSign, plane)[1];
  if (!(Hmax > 0)) return;
  const U = slope(div(width(source[b]), I(Hmax))[0], true),
    V = slope(div(width(source[z]), I(2 * Hmax))[0], false);
  if (!U || !V) return;
  const near = I(source[b][Number(sign < 0)]);
  if (h(near, sign, target[b])[0] < 0) return;
  const mid = div(add(I(source[z][0]), I(source[z][1])), I(2));
  const origin = source.slice();
  origin[b] = near;
  origin[z] = mid;
  const dist = sqrt(source.reduce((s, r, j) => add(s, sq(I(gap(r, target[j])))), O));
  const mass = div(mul(U.m, V.m), pi);
  const channels = axes.map((c) => ({
    ...polynomial(rows, c, g, z, origin),
    gain: mul(mul(mass, I(color[c])), beerEnclosure(mul(sigma[c], dist)[1])),
  }));
  const clamp = (x) => Math.max(source[z][0], Math.min(source[z][1], x));
  const offset = (r) => Math.max(...r.map((x) => gap(I(x), I(clamp(x)))));
  const depth = gap(near, target[b]);
  function read(cell, work) {
    if (cell.some(([l, r], j) => l < target[j][0] || r > target[j][1])) return [0, 0, 0];
    const H = h(cell[a], donorSign, plane);
    if (!(H[0] > 0)) return [0, 0, 0];
    // Shifted slope vector length <= (1+|offset|/H) times its
    // unshifted length. The true transverse cosine numerator only grows.
    const D = sqrt(add(sq(I(depth)), sq(I(offset(cell[z])))));
    const retain = sq(sq(div(I(H[0]), add(I(H[0]), D))));
    const p = sub(cell[z].map(clamp), mid);
    const dir = p[1] <= 0 ? E : p[0] >= 0 ? I(-1) : [-1, 1];
    const moment = (s, sign, x) => {
      const t = mul(H, sign);
      return { u: add(x, mul(t, s.u)), v: mul(sq(H), s.v), third: mul(mul(t, sq(H)), s.third) };
    };
    const x = moment(U, I(sign), O),
      y = moment(V, dir, p);
    if (work) work.perspective = (work.perspective ?? 0) + 1;
    return channels.map((q) => Math.max(0, mul(mul(q.gain, retain), I(evaluate(q, x, y)))[0]));
  }
  return { box: target, read, channels, U, V, source, owners: rows.length };
}
