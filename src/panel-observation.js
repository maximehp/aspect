// A positive rational law per donor plane. The common signed height is the
// physical horizon. Its zero and the original point-lamp shadow are exact.
import { exact, subQ, mulQ } from './authored-scalar.js';
import { compileRadialTaylor, taylorRange } from './panel-taylor.js';
import * as iv from './elementary-interval.js';

const pos = (v) => [Math.max(0, v[0]), Math.max(0, v[1])];
function height(group, box) {
  const v = iv.add(box[group.axis], [-group.plane[1], -group.plane[0]]);
  return pos(group.sign > 0 ? v : [-v[1], -v[0]]);
}
export function sourceGroups(target, others, colors) {
  const groups = [];
  for (const b of others) {
    const terms = [];
    for (const node of b.nodes) {
      const z = subQ(node.point[target.axis], target.offset);
      const h = target.sign > 0 ? z : { n: -z.n, d: z.d };
      if (h.n <= 0n) continue;
      const mass = mulQ(h, node.weight);
      const weights = node.coeff.map((v, k) => mulQ(mass, mulQ(exact(v), exact(colors[k]))));
      if (weights.every((x) => !x.n)) continue;
      terms.push({ point: node.point, box: node.bounds, weights, wr: weights.map(iv.interval) });
    }
    const gates = target.seam?.filter(
      (g) =>
        g.axis !== target.axis &&
        b.poly.some((p) => (p[g.axis] * g.offset.d - p[3] * g.offset.n) * BigInt(g.sign) > 0n),
    );
    if (gates && !gates.length) continue;
    if (!terms.length) continue;
    const previous = groups.find(
      (g) =>
        g.axis === b.axis &&
        g.sign === b.sign &&
        !subQ(g.offset, b.offset).n &&
        ((!gates && !g.gates) ||
          (gates && g.gates?.length === gates.length && gates.every((v, i) => v === g.gates[i]))),
    );
    if (previous) previous.terms.push(...terms);
    else groups.push({ gates, axis: b.axis, sign: b.sign, offset: b.offset, plane: b.planeValue, terms });
  }
  return groups;
}
function denominator(box, node) {
  let low = 0,
    high = 0;
  for (let k = 0; k < 3; k++) {
    const a = box[k][0] - node[k][1],
      b = box[k][1] - node[k][0];
    low += Math.max(0, a, -b) ** 2;
    high += Math.max(-a, b) ** 2;
  }
  // All terms are nonnegative. Eight rounded operations suffice on each
  // distance path, including endpoint differences and the final square.
  return [Math.max(0, low * low * (1 - 4e-15) - 1e-300), high * high * (1 + 4e-15) + 1e-300];
}
export function compilePanelReads(groups, box, axis, budget, power) {
  for (const g of groups) {
    const scale = Math.max(...power) * height(g, box)[1] * groups.length;
    if (scale > 0) g.taylor = compileRadialTaylor(g, box, axis, budget / (4 * scale));
  }
}
export function panelRange(groups, box, power, fast = false) {
  const sum = [
    [0, 0],
    [0, 0],
    [0, 0],
  ];
  for (const g of groups) {
    if (g.gates && !g.gates.some((v) => box[v.axis][0] <= v.plane[1] && box[v.axis][1] >= v.plane[0]))
      continue;
    const h = height(g, box);
    if (g.gates) h[0] = 0;
    if (h[1] === 0) continue;
    const coarse = fast && g.taylor && taylorRange(g.taylor, box);
    if (coarse) {
      for (let k = 0; k < 3; k++) sum[k] = iv.add(sum[k], iv.mul(h, pos(coarse[k])));
      continue;
    }
    const lower = [0, 0, 0],
      upper = [0, 0, 0];
    for (const n of g.terms) {
      const [a, b] = denominator(box, n.box);
      if (!(a > 0)) return null;
      for (let k = 0; k < 3; k++) {
        lower[k] += n.wr[k][0] / b;
        upper[k] += n.wr[k][1] / a;
      }
    }
    const err = (g.terms.length + 2) * 4 * Number.EPSILON;
    for (let k = 0; k < 3; k++)
      sum[k] = iv.add(
        sum[k],
        iv.mul(h, [Math.max(0, lower[k] * (1 - err) - 1e-290), upper[k] * (1 + err) + 1e-290]),
      );
  }
  return sum.map((v, k) => iv.div(iv.mul(v, [power[k], power[k]]), iv.pi));
}
export function panelExpression(groups, p, real) {
  const terms = [];
  for (const g of groups) {
    if (g.gates && !g.gates.some((v) => !real.sign(real.sub(real.from(p[v.axis]), real.from(v.offset)))))
      continue;
    const x = real.from(p[g.axis]),
      z = real.from(g.offset);
    const h = g.sign > 0 ? real.sub(x, z) : real.sub(z, x);
    if (real.sign(h) <= 0) continue;
    terms.push({ h, group: g });
  }
  const positions = p.map((x) => real.from(x));
  return (ctx, k, power) => {
    let sum = [0n, 0n];
    for (const { h, group } of terms) {
      let a = [0n, 0n];
      for (const t of group.terms) {
        if (!t.weights[k].n) continue;
        let r = [0n, 0n];
        for (let d = 0; d < 3; d++) {
          const q = ctx.sub(real.enclose(positions[d], ctx), ctx.from(t.point[d]));
          r = ctx.add(r, ctx.times(q, q));
        }
        if (r[0] <= 0n) return null;
        a = ctx.add(a, ctx.ratio(ctx.from(t.weights[k]), ctx.times(r, r)));
      }
      sum = ctx.add(sum, ctx.times(a, real.enclose(h, ctx)));
    }
    return ctx.ratio(ctx.times(sum, ctx.from(exact(power))), ctx.pi);
  };
}
