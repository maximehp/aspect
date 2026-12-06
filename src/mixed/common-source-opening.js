// A physical supporting plane separates both endpoints of every
// admitted chord from one obstacle. Pull each condition back to the
// emitter chart. Integrate only the signed angular change on its active
// parameter interval. No tessellation or angular quadrature is needed.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { orientedTriangleAngle } from './swept-aperture.js';
import { exact } from '../authored-scalar.js';
import { projectedArc } from './projected-boundary-mass.js';
import { clearBoxFlight, flightRange } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => axes.reduce((s, j) => add(s, mul(a[j], b[j])), I(0));
const diff = (a, b) => a.map((x, j) => sub(x, b[j]));

// In the isotropic case close each oriented boundary contribution
// against the inward viewing pole. Every direction lies strictly in
// that hemisphere, so signed triangle areas add without a branch turn.
function volumeArc(a, b, normal) {
  const pole = normal.map(([l, h]) => [-h, -l]);
  const cross = axes.map((j) => {
    const k = (j + 1) % 3,
      l = (j + 2) % 3;
    return sub(mul(a[k], b[l]), mul(a[l], b[k]));
  });
  return orientedTriangleAngle(pole, a, b, I(1), sqrt(dot(a, a)), sqrt(dot(b, b)), dot(pole, cross));
}
const unit = [
  [1, 1, 0],
  [1, -1, 0],
  [1, 0, 1],
  [1, 0, -1],
];
// Dyadic coefficients permit exact comparisons of scalar crossing
// parameters, even for nested, coincident or nearly parallel supports.
function integers(line) {
  const q = line.map(exact),
    d = q.reduce((m, v) => (v.d > m ? v.d : m), 1n);
  return q.map((x) => x.n * (d / x.d));
}
function limits(lines, i) {
  const [a, b, c] = lines[i],
    D = b * b + c * c;
  let lo, hi;
  for (const [j, [p, q, r]] of lines.entries()) {
    if (i === j) continue;
    // (u,v)=(-a*(b,c)+t*(c,-b))/D. Interior stays to the left.
    const h = p * D - a * (q * b + r * c),
      s = q * c - r * b;
    if (!s) {
      if (h < 0n || (!h && (j < i || q * b + r * c < 0n))) return;
      continue;
    }
    if (s > 0n) {
      if (!lo || -h * lo.d > lo.n * s) lo = { n: -h, d: s };
    } else if (!hi || h * hi.d < hi.n * -s) hi = { n: h, d: -s };
  }
  if (!lo || !hi || lo.n * hi.d >= hi.n * lo.d) return;
  return [lo, hi].map(({ n, d }) => [
    I({ n: -a * b * d + c * n, d: D * d }),
    I({ n: -a * c * d - b * n, d: D * d }),
  ]);
}
// The chart orientation follows its emitting normal. From its front
// the positively oriented direction boundary therefore has reverse sign.
export function commonProjectedFloor(source, vertices, n, conditions) {
  if (vertices.some((p) => dot(source.unit, diff(p, source.origin))[0] <= 0)) return 0;
  const active = unit.slice();
  for (const [a, b, c] of conditions) {
    if (![a, b, c].every(Number.isFinite)) return 0;
    const width = add(I(Math.abs(b)), I(Math.abs(c)))[1];
    if (a >= width) continue;
    if (a <= -width || (!b && !c)) return 0;
    active.push([a, b, c]);
  }
  const lines = active.sort(([a, b, c], [x, y, z]) => a - x || b - y || c - z).map(integers),
    U = source.chart.axisU.map(I),
    V = source.chart.axisV.map(I);
  const total = vertices.map(() => I(0));
  for (let i = 0; i < lines.length; i++) {
    const range = limits(lines, i);
    if (!range) continue;
    const [a, b] = range.map(([u, v]) =>
      source.origin.map((x, j) => add(x, add(mul(u, U[j]), mul(v, V[j])))),
    );
    for (const [j, p] of vertices.entries()) {
      const arc = n
        ? projectedArc(diff(a, p), diff(b, p), n)
        : volumeArc(diff(a, p), diff(b, p), source.unit);
      if (!arc) return 0;
      total[j] = sub(total[j], arc);
    }
  }
  const floor = Math.min(...total.map((t) => div(t, mul(I(n ? 2 : 4), pi))[0]));
  return Number.isFinite(floor) ? Math.max(0, Math.min(1, floor)) : 0;
}
// Bound an affine form from below on the entire unit chart, including
// coefficient uncertainty. The resulting three binary numbers are exact
// inputs to the crossing comparison above.
function inward(offset, u, v) {
  const a = u[0],
    b = v[0],
    loss = add(sub(u, I(a)), sub(v, I(b)));
  return [sub(offset, loss)[0], a, b];
}
export function clearSourceFloor(source, vertices, n, box, blocks, retained) {
  const U = source.chart.axisU.map(I),
    V = source.chart.axisV.map(I);
  const horizon = I(Math.min(...vertices.map((p) => dot(n, diff(source.origin, p))[0])));
  const cuts = [inward(horizon, dot(n, U), dot(n, V))];
  for (const obstacle of blocks) {
    if (clearBoxFlight(box, source.box, [obstacle])) continue;
    let score = -Infinity,
      best;
    // A transverse slope beyond the entire possible blocker interval
    // supplies a candidate separator. The support check alone admits it.
    for (const k of axes) {
      const delta = sub(obstacle[k], box[k]);
      const sign = delta[0] > 0 ? 1 : delta[1] < 0 ? -1 : 0;
      if (!sign) continue;
      const depth = mul(I(sign), delta);
      for (const j of axes)
        if (j !== k)
          for (const side of [-1, 1]) {
            const slope = div(mul(I(side), sub(obstacle[j], box[j])), depth)[1];
            if (!Number.isFinite(slope)) continue;
            const row = axes.map((l) => I(l === j ? side : l === k ? -sign * slope : 0));
            const origin = box.map(([a, b]) => I(a / 2 + b / 2));
            const support = obstacle.supportVector
              ? obstacle.supportVector(row, origin)
              : dot(row, diff(obstacle, origin))[1];
            if (!vertices.every((p) => dot(row, diff(p, origin))[0] > support)) continue;
            const cut = inward(
              sub(dot(row, diff(source.origin, origin)), I(support)),
              dot(row, U),
              dot(row, V),
            );
            const width = Math.abs(cut[1]) + Math.abs(cut[2]);
            const value = width ? cut[0] / width : cut[0] > 0 ? Infinity : -Infinity;
            if (value > score) {
              score = value;
              best = cut;
            }
          }
    }
    if (!best || score <= -1) return 0;
    cuts.push(best);
  }
  const evaluate = () => commonProjectedFloor(source, vertices, n, cuts);
  return retained
    ? retained.measure([source.origin, source.unit, U, V, vertices, n, cuts], evaluate)
    : evaluate();
}

// Admit different parts of the emitter at different receiver extremes.
// During any possible collision time t, require the same separating
// direction across the product. Its margin is affine in t and jointly
// affine in both endpoints for fixed t. Checking the two time limits
// therefore certifies the convex hull of all admitted endpoint pairs.
function movingCuts(source, vertices, box, obstacle, span, U, V) {
  const origin = box.map(([a, b]) => I(a / 2 + b / 2));
  const relative = vertices.map((p) => diff(p, origin)),
    offset = diff(source.origin, origin);
  let best,
    score = -Infinity;
  function consider(row) {
    const support = I(
      obstacle.supportVector ? obstacle.supportVector(row, origin) : dot(row, diff(obstacle, origin))[1],
    );
    const start = relative.map((p) => sub(dot(row, p), support));
    const end = sub(dot(row, offset), support),
      u = dot(row, U),
      v = dot(row, V);
    const cuts = vertices.map(() => []);
    let value = Infinity;
    for (const t of span) {
      const a = I(t),
        b = sub(I(1), a),
        constant = mul(a, end),
        x = mul(a, u),
        y = mul(a, v);
      for (const [i, h] of start.entries()) {
        const cut = inward(add(mul(b, h), constant), x, y);
        const width = Math.abs(cut[1]) + Math.abs(cut[2]);
        if (cut[0] <= -width) return;
        if (cut[0] <= width) {
          value = Math.min(value, cut[0] / width);
          if (value <= score) return;
        }
        // Every stored inequality is sufficient on its own extreme,
        // including when conversion to binary loses a sliver at a tie.
        cuts[i].push(cut);
      }
    }
    if (value > score) {
      score = value;
      best = cuts;
    }
  }
  // A distant aperture can pass a tilted rounded blocker even when
  // both world-axis projections overlap. Cancel displacement along
  // the common heading before comparing the true support.
  const axis = source.origin.map((x, j) => x[0] - origin[j][0]);
  const k = axes.reduce((a, b) => (Math.abs(axis[a]) >= Math.abs(axis[b]) ? a : b));
  if (axis[k])
    for (const j of axes)
      if (j !== k)
        for (const side of [-1, 1]) {
          consider(axes.map((l) => I(l === j ? side : l === k ? (-side * axis[j]) / axis[k] : 0)));
          if (score === Infinity) return best;
        }
  for (const k of axes)
    for (const sign of [-1, 1]) {
      consider(axes.map((j) => I(j === k ? sign : 0)));
      if (score === Infinity) return best;
    }
  for (const k of axes) {
    const delta = sub(obstacle[k], box[k]),
      sign = delta[0] > 0 ? 1 : delta[1] < 0 ? -1 : 0;
    if (!sign) continue;
    const depth = mul(I(sign), delta);
    for (const j of axes)
      if (j !== k)
        for (const side of [-1, 1]) {
          const slope = div(mul(I(side), sub(obstacle[j], box[j])), depth)[1];
          if (Number.isFinite(slope))
            consider(axes.map((l) => I(l === j ? side : l === k ? -sign * slope : 0)));
        }
  }
  return best;
}
export function movingSourceResponse(source, vertices, n, box, blocks, required = []) {
  const U = source.chart.axisU.map(I),
    V = source.chart.axisV.map(I);
  const cuts = vertices.map((p) => (n ? [inward(dot(n, diff(source.origin, p)), dot(n, U), dot(n, V))] : []));
  for (const { span, row, origin, offset = I(0) } of required) {
    for (const t of span) {
      const a = I(t),
        b = sub(I(1), a);
      const base = add(offset, mul(a, dot(row, diff(source.origin, origin))));
      for (const [i, p] of vertices.entries())
        cuts[i].push(
          inward(add(base, mul(b, dot(row, diff(p, origin)))), mul(a, dot(row, U)), mul(a, dot(row, V))),
        );
    }
  }
  for (const o of blocks) {
    const span = flightRange(box, source.box, o);
    if (!span) continue;
    const admitted = movingCuts(source, vertices, box, o, span, U, V);
    if (!admitted) return;
    for (const [i, row] of admitted.entries()) cuts[i].push(...row);
  }
  const mass = vertices.map((p, i) => commonProjectedFloor(source, [p], n, cuts[i]));
  const minimum = Math.min(...mass);
  if (!(minimum > 0)) return;
  // H / mass is convex on this joint opening after marginalization.
  // For a uniform segment Cauchy gives E[H/A] >= E[H]^2/E[HA],
  // where A interpolates the endpoint upper prices H/mass.
  const height = vertices.map((p) => dot(source.unit, diff(p, source.origin)));
  const price = height.map((h, i) => div(h, I(mass[i])));
  function mean() {
    if (vertices.length !== 2) return;
    const [a, b] = height,
      [u, v] = price;
    const h = add(a, b);
    const denominator = add(mul(h, add(u, v)), add(mul(a, u), mul(b, v)));
    const value = div(mul(I(1.5), mul(h, h)), denominator)[0];
    return Number.isFinite(value) ? Math.max(minimum, value) : minimum;
  }
  return { minimum, mass, mean };
}
