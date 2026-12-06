import { subQ, mulQ, divQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { intersectRayHalfspaces } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';

const zero = I(0),
  one = I(1);
const neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const far = (a) => Math.max(-a[0], a[1]),
  near = (a) => Math.max(0, a[0], -a[1]);
const times = (x, y) => (x && y ? Math.max(0, mul(I(x), I(y))[0]) : 0);
const inverseHypot = (x) => div(one, sqrt(add(one, mul(I(x), I(x)))));
function slopes(gate, source, j) {
  const values = gate.flatMap((p) => source.map((q) => I(divQ(subQ(p[j], q[j]), subQ(p[0], q[0])))));
  return [Math.min(...values.map((r) => r[0])), Math.max(...values.map((r) => r[1]))];
}
// The slope to a is above the slope to b iff this affine form is
// positive. The common x*z term disappears before interval evaluation.
function above(a, b) {
  return [I(subQ(mulQ(a[2], b[0]), mulQ(b[2], a[0]))), I(subQ(b[2], a[2])), zero, I(subQ(a[0], b[0]))];
}
function shadow(box, slopes) {
  const planes = [[neg(I(box[0][0])), one, zero, zero]];
  for (const j of [1, 2])
    for (const e of [0, 1]) {
      const sign = I(e ? -1 : 1),
        m = I(slopes[j][e]);
      const intercept = sub(box[j], mul(m, box[0]))[e];
      const plane = [neg(mul(sign, I(intercept))), neg(mul(sign, m)), zero, zero];
      plane[j + 1] = sign;
      planes.push(plane);
    }
  return planes;
}
function clip(span, planes, p, v, outer) {
  const dot = (row, x) => add(add(mul(row[1], x[0]), mul(row[2], x[1])), mul(row[3], x[2]));
  return intersectRayHalfspaces(
    span,
    planes.map((row) => [add(row[0], dot(row, p)), dot(row, v)]),
    outer,
  );
}

// Both projected source edges must cross the transverse line. Keep
// every longitudinal slope between them wherever the gate contains
// that entire interval. Interior shadows remove possible collisions.
// The caller supplies a clear chord already clipped to the gas.
export function windowAirResidence({
  lines,
  edges,
  gas,
  boxes,
  gap,
  pane,
  tint,
  light,
  sigma,
  medium,
  local,
}) {
  if (!(gap > 0)) return;
  const [gate, source] = edges,
    plane = I(gate[0][0][0]);
  const slopesAt = [null, ...[1, 2].map((j) => slopes(gate.flat(), source.flat(), j))];
  const cos = [inverseHypot(far(slopesAt[1]))[0], inverseHypot(near(slopesAt[1]))[1]];
  const transverse = inverseHypot(far(mul(cos, slopesAt[2])))[0],
    mu = times(cos[0], transverse);
  if (!(mu > 0)) return;
  const width = times(gap, times(mu, times(transverse, transverse)));
  const T = Math.max(0, sub(one, I(pane.law.range([mu, 1])[1]))[0]);
  const gain = light.map((v, c) =>
    times(times(v, tint[c]), times(T, times(width, div(I(medium.scattering[c]), mul(I(4), pi))[0]))),
  );
  if (!gain.some(Boolean)) return;
  const start = add(plane, zero)[1],
    depth = sub(gas[0], plane)[1];
  if (!(depth > 0)) return;
  const mask = lines.downstream([[start, add(gas[0], I(depth))[1]], add(gas[1], [-depth, depth])]);
  if (!mask) return;
  const planes = [[I(-start), one, zero, zero]];
  for (const side of [0, 1])
    for (const a of gate[side]) for (const b of source[side]) planes.push(side ? above(b, a) : above(a, b));
  // Every possible incoming line passes the finite gate. These necessary
  // conditions also reject empty flights before any tangent evaluation.
  const opening = [
    plane,
    ...[1, 2].map((j) => {
      const ends = gate.flat().map((p) => I(p[j]));
      return [Math.min(...ends.map((r) => r[0])), Math.max(...ends.map((r) => r[1]))];
    }),
  ];
  const cone = shadow(opening, slopesAt);
  planes.push(...cone);
  const holes = boxes.flatMap((box) => {
    // A collision must lie inside the gate cone and between the gate
    // and observer in each coordinate, including directions near grazing.
    if (cone.some((row) => box.reduce((s, x, j) => add(s, mul(row[j + 1], x)), row[0])[1] < 0)) return [];
    const cuts = shadow(box, slopesAt);
    for (const j of [1, 2])
      for (const sign of [-1, 1]) {
        const edge = mul(I(sign), box[j])[0];
        if (edge <= mul(I(sign), opening[j])[1]) continue;
        const cut = [I(-edge), zero, zero, zero];
        cut[j + 1] = I(sign);
        cuts.push(cut);
      }
    return [cuts];
  });
  return {
    gain,
    gap,
    terms: mask.terms,
    shadows: holes.length,
    lower(from, to, length) {
      const p = local(from),
        q = local(to),
        v = q.map((x, j) => sub(x, p[j]));
      const result = [0, 0, 0],
        span = clip([0, 1], planes, p, v, false);
      if (!span) return result;
      const excluded = holes.map((h) => clip(span, h, p, v, true)).filter(Boolean);
      const at = (t) => p.map((x, j) => add(x, mul(I(t), v[j])));
      for (const [l, h] of openIntervals(...span, excluded)) {
        const a = at(l),
          b = at(h);
        // The clipping proof already gives x >= start even when endpoint
        // arithmetic straddles the lower bound.
        for (const r of [a, b]) r[0][0] = Math.max(start, r[0][0]);
        const mass = mask.alongIntervals(a.slice(0, 2), b.slice(0, 2))?.[0];
        if (!(mass > 0 && Number.isFinite(mass))) continue;
        const amount = times(mass, times(length[0], sub(I(h), I(l))[0]));
        const distance = (r) => div(sub(r[0], plane), I(mu));
        const travel = Math.max(
          add(distance(a), mul(length, I(l)))[1],
          add(distance(b), mul(length, I(h)))[1],
        );
        for (const [c, g] of gain.entries()) {
          const value = times(times(amount, g), beerEnclosure(mul(sigma[c], I(travel))[1])[0]);
          if (value) result[c] = Math.max(0, add(I(result[c]), I(value))[0]);
        }
      }
      return result;
    },
  };
}
