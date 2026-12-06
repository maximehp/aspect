// A ray from a virtual site X reaches owner Y through opening G only if
// X = G + t(G-Y), t >= 0. Convexity makes the union exactly G+cone(G-Y).
// A supporting normal n needs max n.(G-Y) <= 0. A lateral facet touches
// an edge generator and an extreme displacement simultaneously. Keep
// those supports once for every site, flight and spectrum.
import { point, dot, cross, abs, primitive } from '../projective-geometry.js';
import { exact, addQ, subQ, divQ } from '../authored-scalar.js';
import { interval as I, add, mul, div } from '../elementary-interval.js';
const axes = [0, 1, 2],
  two = exact(2);
const neg = (x) => -x;
const sub = (a, b) => add(a, [-b[1], -b[0]]);
function owner(box, chart) {
  if (chart) return [chart.center, chart.axisU, chart.axisV];
  const bounds = box.map((r) => r.map(exact));
  return [
    bounds.map(([l, h]) => divQ(addQ(l, h), two)),
    ...axes.map((j) => axes.map((k) => (j === k ? divQ(subQ(bounds[j][1], bounds[j][0]), two) : exact(0)))),
  ];
}
function compile(g, box, chart) {
  const [center, ...extent] = owner(box, chart);
  const delta = g.center.map((x, j) => subQ(x, center[j]));
  const values = point([g.center, delta, g.axisU, g.axisV, ...extent].flat());
  const scale = values.pop();
  const origin = values.splice(0, 3),
    shift = values.splice(0, 3),
    generators = [];
  while (values.length) generators.push(values.splice(0, 3));
  const rows = new Map();
  function admit(normal) {
    const offset = dot(normal, shift);
    if (!offset && !normal.some(Boolean)) return;
    const span = generators.reduce((v, a) => v + abs(dot(normal, a)), 0n);
    if (span > abs(offset)) return;
    if (offset >= 0n) keep(normal.map(neg));
    if (offset <= 0n) keep(normal);
  }
  function keep(raw) {
    const n = primitive(raw),
      key = n.join(',');
    if (rows.has(key)) return;
    const h = dot(n, origin) + abs(dot(n, generators[0])) + abs(dot(n, generators[1]));
    const size = n.map(abs).reduce((a, b) => (a > b ? a : b));
    const a = n.map((v) => I(exact({ n: v, d: size })));
    const b = I(exact({ n: h, d: size * scale }));
    if ([...a, b].every((v) => v.every(Number.isFinite))) rows.set(key, { a, b });
  }
  admit(cross(generators[0], generators[1]));
  const active = generators.filter((v) => v.some(Boolean));
  for (const edge of active) {
    let ends = [shift];
    for (const v of active)
      if (v !== edge) ends = ends.flatMap((x) => [x.map((t, j) => t + v[j]), x.map((t, j) => t - v[j])]);
    for (const r of ends) admit(cross(edge, r));
  }
  const cuts = [...rows.values()];
  const slack = ({ a, b }, x) =>
    sub(
      b,
      a.reduce((s, v, j) => add(s, mul(v, x[j])), I(0)),
    )[1];
  // Every retained normal has infinity norm one. Along an admitted
  // direction w, n.Y >= b >= n.G implies 0 <= n.w <= slack(X)/|G-X|.
  // The absolute upper endpoint divided by |n| bounds the width in
  // spherical cosine. A linear fraction on a chord with positive affine
  // depth attains its maximum at an endpoint.
  function width(row, x, depth) {
    if (!(depth > 0)) return 1;
    const v = slack(row, x);
    if (!Number.isFinite(v) || v >= depth) return 1;
    return v <= 0 ? 0 : Math.min(1, div(I(v), I(depth))[1]);
  }
  return {
    count: cuts.length,
    admits: (cell) => !cuts.some((r) => slack(r, cell) < 0),
    cosineWidth(p, depth, q, endDepth) {
      let result = 1;
      for (const row of cuts) {
        const a = width(row, p, depth);
        if (a >= result) continue;
        result = Math.min(result, q ? Math.max(a, width(row, q, endDepth)) : a);
      }
      return result;
    },
    clip(p, q, range = [0, 1]) {
      let [lo, hi] = range;
      for (const r of cuts) {
        const a = slack(r, p),
          b = slack(r, q);
        if (!Number.isFinite(a) || !Number.isFinite(b)) continue;
        if (a < 0 && b < 0) return;
        if (a < 0) lo = Math.max(lo, div(I(-a), sub(I(b), I(a)))[0]);
        if (b < 0) hi = Math.min(hi, div(I(a), sub(I(a), I(b)))[1]);
        if (hi < lo) return;
      }
      return [lo, hi];
    },
  };
}
// Private immutable frames and boxes are shared by the air and wall laws.
const prepared = new WeakMap();
export function jointApertureCone(g, box, chart) {
  if (!g.chart) return;
  if (!prepared.has(g)) prepared.set(g, new WeakMap());
  const owners = prepared.get(g),
    key = chart ?? box;
  if (!owners.has(key)) owners.set(key, compile(g.chart, box, chart));
  return owners.get(key);
}
