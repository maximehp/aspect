import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
import { phase } from './sphere-rotation-aperture.js';
import { sweepTransfer } from './sphere-sweep.js';
import { dotQ, subQ } from '../authored-scalar.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0);
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b)),
  sq = (x) => mul(x, x);
const product = (...v) => v.reduce(mul, one);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const cross = (a, b) =>
  axes.map((i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
const norm = (v) => sqrt(dot(v, v)),
  unit = (v, l) => v.map((x) => div(x, l));
const linear = (a, x, b, y) => x.map((v, j) => add(mul(a, v), mul(b, y[j])));
const cosine = (x) => sqrt(sub(one, sq(x)));
const plus = (x, y) => (x && y ? Math.max(0, add(I(x), I(y))[0]) : x || y);
const positive = (x) => (Number.isFinite(x[0]) ? Math.max(0, x[0]) : 0);
// Clip a nonnegative impact parameter by a guaranteed or possible
// affine inequality. Equality has zero projected area.
function clip(span, constant, slope, possible) {
  if (!span) return;
  const c = constant[+possible],
    m = slope[+possible];
  if (!m) return c >= 0 ? span : undefined;
  const [l, h] = span;
  const next =
    m > 0
      ? [Math.max(l, div(I(-c), I(m))[possible ? 0 : 1]), h]
      : [l, Math.min(h, div(I(c), I(-m))[possible ? 1 : 0])];
  if (next[1] > next[0]) return next;
}
function remove(spans, mask) {
  if (!mask) return spans;
  return spans.flatMap(([l, h]) =>
    [
      [l, Math.min(h, mask[0])],
      [Math.max(l, mask[1]), h],
    ].filter(([x, y]) => y > x),
  );
}
export function sphereSpatialTransfer(
  authored,
  law,
  owner,
  gate,
  pane,
  tint,
  sigma,
  emitter,
  light,
  obstacles,
  sheets,
  shell,
  shutter,
  pupil,
) {
  // This reduction needs clearance outside the aperture screens over
  // the full incoming domain, as certified by the whole pupil.
  if (!pupil || pupil.unresolved.length) return;
  const C = authored.center.map(I),
    r = I(authored.radius),
    k = pane.axis,
    sign = I(-pane.inward),
    uv = axes.filter((j) => j !== k);
  const source = emitter.box.map((x, j) => sub(x, C[j])),
    L = norm(source),
    a = unit(source, L),
    u = div(r, L);
  if (!(u[1] < 1)) return;
  const groups = shutter?.centredBands?.() ?? [];
  const area = mul(I(4), sqrt(I(dotQ(emitter.normal, emitter.normal))));
  const height = mul(sign, sub(gate.box[k], owner[k]));
  return (id, side, U, V) => {
    const sheet = sheets[id];
    if (
      !sheet ||
      ![1, -1].includes(side) ||
      ![U, V].every((q) => q?.length === 2 && q[0] >= -1 && q[1] <= 1 && q[1] >= q[0])
    )
      return;
    if (sheet.range.some(([l, h], j) => subQ(l, shell[j][0]).n < 0n || subQ(h, shell[j][1]).n > 0n)) return;
    const normal = sheet.unit.map((x) => mul(I(side), x));
    const cell = sheet.origin.map((x, j) =>
      add(x, add(mul(U, I(sheet.chart.axisU[j])), mul(V, I(sheet.chart.axisV[j])))),
    );
    if (
      !clearBoxFlight(
        owner,
        cell,
        obstacles.filter((o) => o !== owner),
        id,
      )
    )
      return;
    const target = cell.map((x, j) => sub(x, C[j])),
      D = norm(target),
      b = unit(target, D),
      v = div(r, D);
    if (!(v[1] < 1)) return;
    const pole = cross(b, a),
      sine = norm(pole);
    if (!(sine[0] > 0)) return;
    const angle = phase(sine, dot(a, b));
    if (!angle?.every(Number.isFinite)) return;
    const terms = [],
      irradiance = [0, 0, 0];
    for (const orientation of [-1, 1]) {
      const K = unit(pole, sine).map((x) => mul(I(orientation), x)),
        A = cross(K, a),
        B = cross(K, b);
      const theta = mul(I(orientation), angle);
      // Divide projected edge tests by cos(source parallax). The line
      // moment contributes a constant times s/cos(parallax), independent
      // of the internal winding. Enclose its positive denominator once.
      function edge(span, j, X, Y, side, possible) {
        const M = mul(sign, I(side)),
          h = sub(X, C[k]),
          y = sub(C[j], Y);
        const constant = add(mul(y, a[k]), mul(h, a[j]));
        const wedge = cross(
          axes.map((i) => I(+(i === j))),
          axes.map((i) => I(+(i === k))),
        );
        const slope = add(mul(u, add(mul(y, A[k]), mul(h, A[j]))), mul(r, dot(wedge, K)));
        return clip(span, mul(M, constant), mul(M, div(slope, [cosine(u)[0], 1])), possible);
      }
      let admitted = [0, 1];
      for (const j of uv) {
        admitted = edge(admitted, j, gate.box[k], I(gate.range[j][0]), 1, false);
        admitted = edge(admitted, j, gate.box[k], I(gate.range[j][1]), -1, false);
      }
      if (!admitted) continue;
      let spans = [admitted];
      for (const { plane, yi, zi, outer } of groups) {
        const X = I(plane);
        function band(span, j, [l, h]) {
          return edge(edge(span, j, X, I(l), 1, true), j, X, I(h), -1, true);
        }
        const long = band(admitted, uv[zi], outer.z);
        for (const interval of outer.measure.intervals) spans = remove(spans, band(long, uv[yi], interval));
      }
      for (const span of spans) {
        const sa = mul(u, span),
          sb = mul(v, span),
          ca = cosine(sa),
          cb = cosine(sb);
        const da = linear(ca, a, sa, A),
          db = linear(neg(cb), b, sb, B);
        const sourceCos = dot(emitter.unit, da.map(neg)),
          receiverCos = dot(normal, db),
          paneCos = mul(sign, da[k]);
        if (!(sourceCos[0] > 0 && receiverCos[0] > 0 && paneCos[0] > 0)) continue;
        const T = sub(one, pane.law.range([paneCos[0], Math.min(1, paneCos[1])], true));
        const travel = add(div(height, paneCos), add(D, r));
        const jacobian = div(product(sq(v), sourceCos, receiverCos, area), product(sq(L), ca, cb, sine));
        const response = sweepTransfer(span, r, law, u, v, theta);
        const lower = axes.map((c) => {
          const beer = beerEnclosure(mul(sigma[c], travel)[1])[0];
          const gain = mul(I(0.5), add(...response[c].map(I)));
          return positive(product(I(light[c]), I(tint[c]), I(beer), T, jacobian, gain));
        });
        for (const c of axes) irradiance[c] = plus(irradiance[c], lower[c]);
        terms.push({ orientation, span, lower, response, jacobian });
      }
    }
    return { irradiance, terms };
  };
}
