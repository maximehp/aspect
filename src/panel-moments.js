// Positive finite moments on affine and Duffy charts. The binary quadrature
// rule is checked against the Chebyshev moments of uniform measure.
import { exact, addQ, subQ, mulQ, absQ, roundedNumber } from './authored-scalar.js';
import { dot } from './projective-geometry.js';
import * as iv from './elementary-interval.js';
import { transferIntegral } from './light-work.js';

const rules = new Map(),
  one = exact(1);
function gauss(n) {
  if (rules.has(n)) return rules.get(n);
  const xs = [],
    ws = [];
  for (let i = 0; i < n; i++) {
    let z = Math.cos((Math.PI * (i + 0.75)) / (n + 0.5)),
      derivative;
    for (let t = 0; t < 16; t++) {
      let p = 1,
        q = z;
      for (let j = 2; j <= n; j++) [p, q] = [q, ((2 * j - 1) * z * q - (j - 1) * p) / j];
      derivative = (n * (z * q - p)) / (z * z - 1);
      const next = z - q / derivative;
      if (next === z) break;
      z = next;
    }
    xs.push(exact((1 + z) / 2));
    ws.push(exact(1 / ((1 - z * z) * derivative * derivative)));
  }
  const S = 1n << 160n,
    moments = Array(2 * n).fill(0n);
  for (let i = 0; i < n; i++) {
    const x = xs[i],
      w = ws[i];
    if (S % x.d || S % w.d || x.n <= 0n || x.n >= x.d || w.n <= 0n) throw Error('Invalid finite Gauss rule');
    const t = 2n * x.n * (S / x.d) - S,
      mass = w.n * (S / w.d);
    let p = S,
      q = t;
    for (let k = 0; k < 2 * n; k++) {
      moments[k] += mass * p;
      [p, q] = [q, (2n * t * q) / S - p];
    }
  }
  let defect = 0;
  for (let k = 0; k < moments.length; k++) {
    const d = BigInt(k * k - 1);
    const integral = k % 2 ? exact(0) : k ? { n: -1n, d } : one;
    // Every rounded recurrence step adds <1/S. The impulse response U_j(t)
    // is at most j+1 throughout [-1,1]. All moment sums themselves are exact.
    const err = iv.interval(absQ(subQ({ n: moments[k], d: S * S }, integral)))[1];
    defect = iv.add([0, defect], [0, err + 2 ** -140])[1];
  }
  if (!(defect < 1e-8)) throw Error('Quadrature polynomial moment check failed');
  const rule = { xs, ws, n, defect };
  rules.set(n, rule);
  return rule;
}
const coords = (p) => p.slice(0, 3).map((n) => exact({ n, d: p[3] }));
const minus = (a, b) => a.map((v, k) => subQ(v, b[k]));
const distance = (a, b) => Math.hypot(...a.map((x, k) => x - b[k]));
export function boxDistance(a, b) {
  let sum = [0, 0];
  for (let k = 0; k < 3; k++) {
    const v = iv.add(
      [Math.max(a.lo[k], b.lo[k]), Math.max(a.lo[k], b.lo[k])],
      [-Math.min(a.hi[k], b.hi[k]), -Math.min(a.hi[k], b.hi[k])],
    );
    if (v[0] > 0) sum = iv.add(sum, iv.mul(v, v));
  }
  return iv.sqrt(sum)[0];
}
function chart(cell, V, plane, degree) {
  const axis = plane.slice(0, 3).findIndex((v) => v !== 0n),
    sign = Number(plane[axis] > 0n ? 1 : -1) * (cell.side ? -1 : 1);
  const t = (axis + 1) % 3,
    u = (axis + 2) % 3;
  const s = minus(V[1], V[0]),
    d = minus(V.at(-1), V[0]),
    triangle = V.length === 3;
  const jac = absQ(subQ(mulQ(s[t], d[u]), mulQ(s[u], d[t])));
  if (!jac.n) return null;
  const vr = V.map((p) => p.map(iv.interval));
  const lo = V[0].map((_, k) => Math.min(...vr.map((v) => v[k][0]))),
    hi = V[0].map((_, k) => Math.max(...vr.map((v) => v[k][1])));
  function halfLength(a, b) {
    let v = [0, 0];
    for (const x of minus(a, b)) {
      const t = iv.interval(absQ(x));
      v = iv.add(v, iv.mul(t, t));
    }
    return iv.sqrt(v)[1] * 0.5;
  }
  const length = [
    Math.max(halfLength(V[1], V[0]), triangle ? halfLength(V[1], V.at(-1)) : 0),
    halfLength(V[0], V.at(-1)),
  ];
  const orders = length.map((l) => Math.max(3, Math.ceil(degree / Math.asinh(1 / Math.max(0.01, l)))));
  if (Math.max(...orders) > 64) return null;
  const rule = orders.map(gauss),
    nodes = [];
  const offset = V[0][axis],
    planeValue = iv.interval(offset);
  for (let i = 0; i < orders[0]; i++) {
    const a = rule[0].xs[i],
      q = triangle ? subQ(one, a) : one;
    for (let j = 0; j < orders[1]; j++) {
      const b = mulQ(q, rule[1].xs[j]);
      const point = V[0].map((v, k) => addQ(v, addQ(mulQ(a, s[k]), mulQ(b, d[k]))));
      const weight = mulQ(mulQ(jac, q), mulQ(rule[0].ws[i], rule[1].ws[j]));
      nodes.push({
        point,
        weight,
        p: point.map(roundedNumber),
        bounds: point.map(iv.interval),
        w: roundedNumber(weight),
        wr: iv.interval(weight),
      });
    }
  }
  return {
    ...cell,
    axis,
    sign,
    offset,
    planeValue,
    lo,
    hi,
    triangle,
    length,
    rule,
    nodes,
    jac: iv.interval(jac)[1],
    area: iv.interval(jac)[1] * (triangle ? 0.5 : 1),
    links: [],
  };
}
export function panelCharts(partition, geometry, degree) {
  const pieces = [];
  for (const cell of partition.cells) {
    const plane = geometry[cell.owner].sheet.support;
    if (plane.slice(0, 3).filter((x) => x !== 0n).length !== 1) return null;
    const v = cell.poly.map(coords),
      rect = v.length === 4 && v[0].every((x, k) => !subQ(addQ(x, v[2][k]), addQ(v[1][k], v[3][k])).n);
    const polygons = rect ? [v] : v.slice(1, -1).map((b, i) => [v[0], b, v[i + 2]]);
    for (const V of polygons) {
      const p = chart(cell, V, plane, degree);
      if (!p) return null;
      pieces.push(p);
    }
  }
  for (const a of pieces)
    for (const b of pieces) {
      if (a.body === b.body) continue;
      const faces = (v, w) =>
        w.poly.some((p) => (v.side ? -1n : 1n) * dot(geometry[v.owner].sheet.support, p) > 0n);
      if (faces(a, b) && faces(b, a)) {
        const gap = boxDistance(a, b);
        if (!(gap > 0)) return null;
        const delta = iv.add([b.lo[a.axis], b.hi[a.axis]], [-a.planeValue[1], -a.planeValue[0]]);
        a.links.push({ b, gap, height: Math.max(-delta[0], delta[1]) });
      }
    }
  const groups = [pieces.filter((p) => p.body), pieces.filter((p) => !p.body)];
  const nodes = groups.map((g) => g.flatMap((p) => p.nodes.map((n) => ({ ...n, chart: p }))));
  const K = nodes[0].map((a) =>
    Float64Array.from(nodes[1], (b) => {
      const h = a.chart.sign * (b.p[a.chart.axis] - a.p[a.chart.axis]);
      const g = b.chart.sign * (a.p[b.chart.axis] - b.p[b.chart.axis]);
      if (h <= 0 || g <= 0) return 0;
      return (h * g) / (Math.PI * distance(a.p, b.p) ** 4);
    }),
  );
  transferIntegral();
  return { pieces, groups, nodes, K };
}
