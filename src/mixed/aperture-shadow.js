// Project a complete rectangular launch through all intervening boxes.
// At an obstacle the donor/receiver barycentric ratio t is nonnegative.
// Each lower or upper face gives a*t <= d(Y), affine in the receiver.
// Eliminate the single shared t once. Strict negative tests certify
// separation. Dropping an uncertain constraint only enlarges a shadow.
import { interval as I, add, mul } from '../elementary-interval.js';
const O = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const axes = [0, 1, 2];
function evaluate(p, box) {
  let y = p[3];
  for (const j of axes) if (p[j] !== O) y = add(y, mul(p[j], box[j]));
  return y;
}
function shadow(source, target, block) {
  const lower = [],
    upper = [],
    planes = [];
  for (const j of axes)
    for (const s of [1, -1]) {
      const edge = I(block[j][+(s < 0)]),
        x = I(source[j][+(s > 0)]);
      const a = mul(I(s), sub(edge, x));
      const d = [O, O, O, mul(I(-s), edge)];
      d[j] = I(s);
      if (a[0] >= 0) planes.push(d);
      if (a[0] > 0) upper.push({ a, d });
      if (a[1] < 0) lower.push({ a, d });
    }
  for (const p of upper)
    for (const n of lower)
      planes.push(n.d.map((v, j) => (v === O && p.d[j] === O ? O : sub(mul(p.a, v), mul(n.a, p.d[j])))));
  const kept = [];
  for (const p of planes) {
    const [l, h] = evaluate(p, target);
    if (h < 0) return;
    if (!(l >= 0)) kept.push(p);
  }
  return kept;
}
export function obstacleClearance(source, target, block, work) {
  const planes = shadow(source, target, block);
  if (!planes) return;
  work.shadowPlanes = (work.shadowPlanes ?? 0) + planes.length;
  if (!planes.length) return false;
  return (cell, counts) =>
    planes.some((p) => {
      if (counts) counts.shadowSigns = (counts.shadowSigns ?? 0) + 1;
      return evaluate(p, cell)[1] < 0;
    });
}
export function apertureClearance(source, target, blocks, work = {}) {
  const masks = blocks.map((b) => obstacleClearance(source, target, b, work));
  work.shadowPlanes ??= 0;
  if (masks.includes(false)) return;
  const active = masks.filter(Boolean);
  return (cell, counts) => active.every((clear) => clear(cell, counts));
}
