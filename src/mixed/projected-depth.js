// Joint spatial moments of a positive comparison on a physical landing.
// For q=d+x²+y² in [l²,h²], (q+l h)/(l+h) <= sqrt(q).
// Multiplying q^(-5/2) by this secant preserves all linear heights,
// including a double zero at contact. All needed integrals are elementary.
import { jointRadial } from './joint-radial.js';
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  tightAngle,
  logRatio,
  pi,
  beerEnclosure,
} from '../elementary-interval.js';
const O = I(0),
  U = I(1),
  neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  scale = (x, k) => mul(x, I(k));
const abs = (x) => [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])],
  sq = (x) => mul(abs(x), abs(x));
const pow = (x, k) => (k === 0 ? U : mul(x, pow(x, k - 1)));
const divide = (x, n) => (n > 0 ? div(x, I(n)) : neg(div(x, I(-n))));
export function corner(x, y, d) {
  const q = add(d, add(sq(x), sq(y))),
    r = sqrt(q);
  const half = (p) =>
    p === 1 ? div(U, r) : p === -1 ? r : p === -3 ? mul(q, r) : p === -5 ? mul(sq(q), r) : div(U, mul(q, r));
  function edge(a, t) {
    const h = add(d, sq(a)),
      l = sqrt(h),
      b = add(abs(t), r),
      v = logRatio(l, b, [Math.max(0, sub(b, l)[0]), Math.max(0, sub(b, l)[1])]);
    const asinh = t[0] >= 0 ? v : t[1] <= 0 ? neg(v) : [-v[1], v[1]];
    function E(p, j) {
      if (!j) {
        if (p === 3) return div(t, mul(h, r));
        if (p === 1) return asinh;
        if (p === -1) return scale(add(mul(t, r), mul(h, asinh)), 0.5);
        throw Error('unsupported edge moment');
      }
      return divide(sub(j > 1 ? scale(E(p - 2, j - 2), j - 1) : O, mul(pow(t, j - 1), half(p - 2))), p - 2);
    }
    return E;
  }
  // M(p,i,j) integrates x^i y^j q^(-p/2). Divergence of
  // (x,y) q^(-p/2) gives (2-p) M(p,0,0) + p d M(p+2,0,0).
  // The remaining base M(3,0,0) is solid angle divided by sqrt(d).
  const X = edge(x, y),
    Y = edge(y, x),
    flux = (p) => add(mul(x, X(p, 0)), mul(y, Y(p, 0)));
  const m3 = div(tightAngle(div(mul(x, y), mul(sqrt(d), r))), sqrt(d)),
    m1 = sub(flux(1), mul(d, m3));
  const base = {
    5: div(add(flux(3), m3), scale(d, 3)),
    3: m3,
    1: m1,
    '-1': div(add(flux(-1), mul(d, m1)), I(3)),
  };
  const memo = new Map();
  // Reduce powers by differentiating x^(i-1) q^(1-p/2).
  // Combining the four signed corners eliminates constants of integration.
  function M(p, i, j) {
    if (!i && !j) return base[p];
    const key = 100 * p + 10 * i + j;
    if (memo.has(key)) return memo.get(key);
    const edgeTerm = i ? mul(pow(x, i - 1), X(p - 2, j)) : mul(pow(y, j - 1), Y(p - 2, i));
    const rest = i
      ? i > 1
        ? scale(M(p - 2, i - 2, j), i - 1)
        : O
      : j > 1
        ? scale(M(p - 2, i, j - 2), j - 1)
        : O;
    const value = divide(sub(rest, edgeTerm), p - 2);
    memo.set(key, value);
    return value;
  }
  return M;
}
export function projectedDepth(law, axis, box, projection, work = {}, cache = new WeakMap()) {
  const [a, b] = [0, 1, 2].filter((j) => j !== axis),
    o = law.center;
  const d = add(law.v, sq(sub(box[axis], o[axis])));
  if (!(d[0] > 0)) return;
  const q = add(d, add(sq(sub(box[a], o[a])), sq(sub(box[b], o[b])))),
    l = I(sqrt(q)[0]),
    h = I(sqrt(q)[1]);
  if (!(l[0] > 0 && Number.isFinite(h[1]))) return;
  let table = cache.get(law);
  if (!table) cache.set(law, (table = new Map()));
  const corners = [];
  for (let i = 0; i < 2; i++)
    for (let j = 0; j < 2; j++) {
      const x = box[a][i],
        y = box[b][j],
        key = [axis, d, x, y].join(',');
      if (!table.has(key)) {
        work.depthCorners = (work.depthCorners ?? 0) + 1;
        table.set(key, corner(sub(I(x), o[a]), sub(I(y), o[b]), d));
      }
      corners.push(table.get(key));
    }
  const poly = [[0, 0, U]];
  let terms = poly;
  const heights = [law.height];
  if (projection)
    heights.push({ axis: projection.b, sign: projection.sign, plane: projection.targetBox[projection.b] });
  for (const f of heights) {
    const z = scale(sub(f.axis === axis ? box[axis] : o[f.axis], f.plane), f.sign);
    terms = terms.flatMap(([i, j, v]) => [
      [i, j, mul(v, z)],
      ...(f.axis === axis ? [] : [[i + +(f.axis === a), j + +(f.axis === b), scale(v, f.sign)]]),
    ]);
  }
  function moment(i, j, shift = 0) {
    const sum = (p) =>
      terms.reduce((s, [u, v, w]) => {
        const [A, B, C, D] = corners.map((M) => M(p - shift, u + i, v + j));
        return add(s, mul(w, add(sub(A, B), sub(D, C))));
      }, O);
    return div(add(sum(3), mul(mul(l, h), sum(5))), add(l, h));
  }
  const mass = moment(0, 0);
  if (!(mass[0] > 0)) return;
  const dx = div(moment(1, 0), mass),
    dy = div(moment(0, 1), mass);
  const mean = box.slice();
  mean[a] = add(o[a], dx);
  mean[b] = add(o[b], dy);
  const variance = sub(sub(div(moment(0, 0, 2), mass), d), add(sq(dx), sq(dy)));
  if (![mass, variance, ...mean].flat().every(Number.isFinite) || variance[1] < 0) return;
  return { mass, mean, variance };
}

// Each part has disjoint history or physical support within a channel.
// Select the same law for all moments of that part. A weight alone
// cannot specify where it lands. Collapse only after the next aperture.
const axes = [0, 1, 2];
export function depthDeparture(parts, g, target, color, sigma, work) {
  const uv = g.uv ?? axes.filter((axis) => axis !== g.a);
  const cache = new WeakMap(),
    byCell = new WeakMap(),
    channels = axes.map(() => ({ mass: O, first: [O, O, O], norm: O }));
  for (const { cell, w, chosen } of parts) {
    if (!byCell.has(cell)) byCell.set(cell, new Map());
    const seen = byCell.get(cell);
    for (const c of axes) {
      const law = chosen?.[c];
      if (!w[c] || !law || law.gain !== 1) continue;
      if (!seen.has(law)) {
        work.depthMeasures = (work.depthMeasures ?? 0) + 1;
        const factors = [law.height, { axis: g.b, sign: g.sign, plane: g.targetBox[g.b] }];
        const exact = jointRadial(cell, uv, law.center, law.v, factors);
        if (exact) work.jointRadial = (work.jointRadial ?? 0) + 1;
        const m = exact ?? projectedDepth(law, g.a, cell, g, work, cache);
        if (!m) work.depthDeclines = (work.depthDeclines ?? 0) + 1;
        seen.set(law, m);
      }
      const m = seen.get(law);
      if (!m) continue;
      const mass = scale(m.mass, law.power[c]),
        v = channels[c];
      v.mass = add(v.mass, mass);
      let norm = m.variance;
      for (const j of axes) {
        v.first[j] = add(v.first[j], mul(mass, m.mean[j]));
        norm = add(norm, sq(m.mean[j]));
      }
      v.norm = add(v.norm, mul(mass, norm));
    }
  }
  const active = channels.filter((v) => v.mass[0] > 0);
  if (!active.length) return;
  const anchor = active.reduce((a, b) => (a.mass[0] >= b.mass[0] ? a : b));
  const center = anchor.first.map((p) => {
    const r = div(p, anchor.mass);
    return I(r[0] / 2 + r[1] / 2);
  });
  let V = 0;
  for (const v of active) {
    let s = div(v.norm, v.mass);
    for (const j of axes)
      s = sub(s, add(sq(center[j]), scale(mul(target[j], sub(div(v.first[j], v.mass), center[j])), 2)));
    V = Math.max(V, s[1]);
  }
  if (!Number.isFinite(V)) return;
  const far = sqrt(axes.reduce((s, j) => add(s, sq(sub(target[j], center[j]))), I(V)));
  const power = channels.map((v, c) => {
    if (!(v.mass[0] > 0 && color[c] > 0)) return 0;
    const beer = beerEnclosure(mul(sigma[c], far)[1]);
    return Math.max(0, div(mul(scale(v.mass, color[c]), beer), pi)[0]);
  });
  if (!power.every(Number.isFinite) || !power.some(Boolean)) return;
  work.depthLaws = (work.depthLaws ?? 0) + 1;
  return {
    box: target,
    height: { axis: g.a, sign: g.donorSign, plane: g.plane },
    center,
    v: I(V),
    gain: 1,
    power,
  };
}
