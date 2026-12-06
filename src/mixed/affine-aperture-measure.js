// Projected cosine mass on the part of an authored sheet satisfying all
// affine inequalities c+a*u+b*v>=0. Integrate each physical edge directly.
import { exact, absQ, addQ, subQ, mulQ, divQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, angle, pi } from '../elementary-interval.js';
const zero = exact(0),
  one = exact(1),
  neg = (q) => ({ n: -q.n, d: q.d });
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), I(0));
const abs = ([l, h]) => [Math.max(0, l, -h), Math.max(-l, h)];
const norm = (v) => sqrt(v.map(abs).reduce((s, x) => add(s, mul(x, x)), I(0)));
const chartPoint = (c, uv) =>
  c.center.map((v, j) => addQ(v, addQ(mulQ(c.axisU[j], uv[0]), mulQ(c.axisV[j], uv[1]))));
export function affineApertureMeasure(chart, constraints, observer, axis) {
  const rows = new Map();
  let segments = 0,
    sum = I(0),
    twiceArea = I(0);
  const uv = [
    [Infinity, -Infinity],
    [Infinity, -Infinity],
  ];
  const result = (mass) => ({ mass, edges: segments, uv });
  const clipped = [];
  for (const row of constraints) {
    const [c, a, b] = row,
      w = addQ(absQ(a), absQ(b));
    if (subQ(c, w).n >= 0n) continue;
    if (addQ(c, w).n <= 0n) return result(I(0));
    clipped.push(row);
  }
  for (const [c, a, b] of [
    [one, one, zero],
    [one, neg(one), zero],
    [one, zero, one],
    [one, zero, neg(one)],
    ...clipped,
  ]) {
    if (!a.n && !b.n) {
      if (c.n < 0n) return result(I(0));
      continue;
    }
    const k = absQ(a.n ? a : b);
    const row = [c, a, b].map((x) => divQ(x, k));
    const id = row
      .slice(1)
      .map((q) => q.n + '/' + q.d)
      .join(',');
    if (!rows.has(id) || subQ(row[0], rows.get(id)[0]).n < 0n) rows.set(id, row);
  }
  for (const edge of rows.values()) {
    const [c, a, b] = edge;
    const start = a.n ? [divQ(neg(c), a), zero] : [zero, divQ(neg(c), b)];
    const direction = [b, neg(a)];
    let l,
      h,
      empty = false;
    for (const other of rows.values()) {
      if (other === edge) continue;
      const [C, A, B] = other;
      const intercept = addQ(C, addQ(mulQ(A, start[0]), mulQ(B, start[1])));
      const slope = addQ(mulQ(A, direction[0]), mulQ(B, direction[1]));
      if (!slope.n) {
        if (intercept.n < 0n) {
          empty = true;
          break;
        }
        continue;
      }
      const t = divQ(neg(intercept), slope);
      if (slope.n > 0n) {
        if (!l || subQ(t, l).n > 0n) l = t;
      } else if (!h || subQ(t, h).n < 0n) h = t;
      if (l && h && subQ(h, l).n <= 0n) {
        empty = true;
        break;
      }
    }
    if (empty || !l || !h) continue;
    const ends = [l, h].map((t) => start.map((v, j) => addQ(v, mulQ(t, direction[j]))));
    for (const end of ends)
      end.forEach((q, i) => {
        const r = I(q);
        uv[i] = [Math.min(uv[i][0], r[0]), Math.max(uv[i][1], r[1])];
      });
    const [lUV, hUV] = ends.map((p) => p.map(I));
    twiceArea = add(twiceArea, sub(mul(lUV[0], hUV[1]), mul(lUV[1], hUV[0])));
    const [p, q] = ends.map((w) => chartPoint(chart, w));
    const first = p.map((x, j) => sub(I(x), observer[j])),
      last = q.map((x, j) => sub(I(x), observer[j]));
    const delta = q.map((v, j) => I(subQ(v, p[j])));
    const cross = first.map((_, j) =>
      sub(mul(first[(j + 1) % 3], delta[(j + 2) % 3]), mul(first[(j + 2) % 3], delta[(j + 1) % 3])),
    );
    const n = norm(cross);
    segments++;
    if (n[0] <= 0)
      return {
        mass: [0, 1],
        edges: segments,
        uv: [
          [-1, 1],
          [-1, 1],
        ],
      };
    const arc = sub(mul(I(0.5), pi), angle(div(dot(first, last), n)));
    sum = add(sum, mul(div(cross[axis], n), arc));
  }
  if (segments < 3) return result(I(0));
  const mass = div(abs(sum), mul(I(2), pi));
  // Near a narrow opening the oriented spherical arcs largely cancel.
  // The same boundary gives chart area; both geometric cosines then
  // share the true distance and are positive on the admitted horizon.
  const area = mul(I(0.5), abs(twiceArea)),
    N = crossQ(chart.axisU, chart.axisV).map(I);
  const offset = chart.center.map((q, j) => sub(I(q), observer[j]));
  const d = offset.map((v, j) => add(v, add(mul(uv[0], I(chart.axisU[j])), mul(uv[1], I(chart.axisV[j])))));
  const r2 = d.map(abs).reduce((v, x) => add(v, mul(x, x)), I(0));
  if (r2[0] > 0) {
    const flat = div(mul(area, mul(abs(d[axis]), abs(dot(N, offset)))), mul(pi, mul(r2, r2)));
    mass[0] = Math.max(mass[0], flat[0]);
    mass[1] = Math.min(mass[1], flat[1]);
  }
  return result([Math.min(1, Math.max(0, mass[0])), Math.min(1, mass[1])]);
}
