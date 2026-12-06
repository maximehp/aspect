// Uniform projected transfer through moving openings between finite
// sheets. A channel picks one transverse side of each physical blocker.
// At each extreme depth t the constraint on (receiver, donor) is affine.
// The allowed donor can change completely across the receiving sheet.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { minimumPupil } from './sheet-pupil.js';
import { flightRange } from './convex-flight-clearance.js';
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const zero = () => [0, 0, 0];
function depths(box, axis, P, Q) {
  const d = sub(Q[axis], P[axis]),
    x = sub(box[axis], P[axis]);
  const t = d[0] > 0 ? div(x, d) : div(neg(x), neg(d));
  return [Math.max(0, t[0]), Math.min(1, t[1])];
}
// At a fixed receiver coordinate return inward donor limits for passing
// above or below this obstacle at both ends of its entire depth interval.
function limits({ t, span }, p) {
  let above = -Infinity,
    below = Infinity;
  for (const x of t) {
    if (!x) {
      if (p <= span[1]) above = Infinity;
      if (p >= span[0]) below = -Infinity;
      continue;
    }
    const cut = add(I(p), div(sub(span, I(p)), I(x)));
    above = Math.max(above, cut[1]);
    below = Math.min(below, cut[0]);
  }
  return { above, below };
}
export function channelMinimum(g, Q, P, blocks, sigma) {
  const { a, b, uv, sign, height } = g;
  if (!(height(P)[0] > 0)) return zero();
  if (!blocks.length) return minimumPupil(Q, a, b, sign, P, height, sigma);
  // For unequal axes the crossing depth varies with both endpoints.
  // The common feasible time interval still gives affine constraints
  // at its two ends. The lifted projected kernel has convex superlevels
  // after marginalizing over this jointly convex opening.
  const active = blocks
    .map((box) => ({ box, t: a === b ? depths(box, a, P, Q) : flightRange(P, Q, box) }))
    .filter((o) => o.t && o.t[0] <= o.t[1]);
  if (!active.length) return minimumPupil(Q, a, b, sign, P, height, sigma);
  const best = zero();
  for (const j of uv) {
    const ordered = active
      .map(({ box, t }) => ({ span: box[j], t }))
      .sort((x, y) => x.span[0] + x.span[1] - (y.span[0] + y.span[1]));
    // Prefix above and suffix below are mutually exclusive between
    // different cuts. Sorting only chooses a subset of valid channels.
    const openings = Array.from({ length: ordered.length + 1 }, () => []);
    for (const p of P[j]) {
      const edges = ordered.map((o) => limits(o, p));
      const upper = [Q[j][1]];
      for (let i = edges.length - 1; i >= 0; i--) upper.push(Math.min(upper.at(-1), edges[i].below));
      let lower = Q[j][0];
      for (const [i, row] of openings.entries()) {
        row.push({ p, span: [lower, upper.pop()] });
        if (i < edges.length) lower = Math.max(lower, edges[i].above);
      }
    }
    const sum = zero();
    for (const row of openings) {
      if (row.some(({ span }) => !(span[1] > span[0]))) continue;
      const values = row.map(({ p, span }) => {
        const source = Q.slice(),
          receiver = P.slice();
        source[j] = span;
        receiver[j] = I(p);
        return minimumPupil(source, a, b, sign, receiver, height, sigma);
      });
      for (const c of [0, 1, 2]) {
        const v = Math.min(values[0][c], values[1][c]);
        if (v > 0) sum[c] = Math.max(0, add(I(sum[c]), I(v))[0]);
      }
    }
    for (const c of [0, 1, 2]) best[c] = Math.max(best[c], sum[c]);
  }
  return best;
}
