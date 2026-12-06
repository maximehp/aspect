// Each open product of two finite apertures transmits positive light
// between every pair of interior points. Two such products can exchange
// that light exactly when the common landing has positive area.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const clip = (a, b) => a.map(([l, h], j) => [Math.max(l, b[j][0]), Math.min(h, b[j][1])]);
const low = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
const span = (r) => sub(I(r[1]), I(r[0]));
function landing(box, axis, normal, plane, sign, squared) {
  let area = 1;
  for (const j of axes)
    if (j !== axis) {
      if (box[j][0] >= box[j][1]) return;
      area = low(area, span(box[j])[0]);
    }
  // Integral of a nonnegative affine height. At an intermediate
  // turnaround the same height occurs twice. Include its variance.
  const r = box[normal],
    mid = mul(I(0.5), add(I(r[0]), I(r[1])));
  let h = Math.max(0, mul(I(sign), sub(mid, plane))[0]);
  if (squared) {
    const variance = axis === normal ? 0 : div(mul(span(r), span(r)), I(12))[0];
    h = Math.max(0, add(I(low(h, h)), I(variance))[0]);
  }
  return low(area, h);
}
export function reciprocalReach(g, open, drive, aperture, albedo, other, sigma) {
  const outgoing = (box, squared) => landing(box, g.a, g.b, g.targetBox[g.b], g.sign, squared);
  const incoming = (box, squared) => landing(box, g.b, g.a, g.plane, g.donorSign, squared);
  const nodes = open.map(({ source, target }) => {
    const t = source.reduce((s, r, j) => {
      const v = sub(r, target[j]),
        d = I(Math.max(-v[0], v[1]));
      return add(s, mul(d, d));
    }, I(0))[1];
    const scale = div(I(1), mul(pi, mul(I(t), I(t))))[0],
      d = sqrt(I(t));
    const gain = sigma.map((s) => low(scale, beerEnclosure(mul(s, d)[1])[0]));
    return { source, target, gain, end: incoming(clip(target, aperture), false) };
  });
  return axes.map((c) => {
    if (!albedo[c]) return { reachable: false };
    const seen = [new Set(), new Set()],
      queue = [];
    function visit(i, order, amount) {
      const next = order % 2,
        owner = next ? albedo : other;
      if (!owner[c] || seen[next].has(i)) return;
      seen[next].add(i);
      queue.push({ i, order, amount: low(amount, low(owner[c], nodes[i].gain[c])) });
    }
    for (const [i, n] of nodes.entries()) {
      let entry,
        amount = 0;
      for (const row of drive) {
        if (!row.unit[c]) continue;
        const m = outgoing(clip(n.source, row.box), false);
        if (m === undefined) continue;
        entry = true;
        amount = Math.max(0, add(I(amount), I(low(row.unit[c], m)))[0]);
      }
      if (entry) visit(i, 1, amount);
    }
    for (let k = 0; k < queue.length; k++) {
      const { i, order, amount } = queue[k],
        n = nodes[i],
        forward = order % 2;
      if (forward && n.end !== undefined)
        return { reachable: true, order, lower: low(amount, n.end), visits: k + 1 };
      for (const [j, m] of nodes.entries()) {
        if (seen[1 - forward].has(j)) continue;
        const cross = forward
          ? incoming(clip(n.target, m.target), true)
          : outgoing(clip(n.source, m.source), true);
        if (cross !== undefined) visit(j, order + 1, low(amount, cross));
      }
    }
    return { reachable: false, visits: queue.length };
  });
}
