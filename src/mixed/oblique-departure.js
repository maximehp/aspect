// Perpendicular sheets have a useful joint line coordinate. At a chord
// with positive intercepts Y and Z, every point satisfies y/Y+z/Z=1.
// Above a blocker corner (u,v) in normalized units the largest product
// of far intervals maximizes (1-Y)(1-Z) subject to u/Y+v/Z=1.
// This selects a recipient aperture only. Independently project EVERY
// actual obstacle over the whole aperture before admitting any source.
import { interval as I, add } from '../elementary-interval.js';
import { possibleFlightEnd } from './convex-flight-clearance.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2],
  mid = (r) => r[0] / 2 + r[1] / 2;
const lower = (x) => add(I(x), I(0))[0],
  upper = (x) => add(I(x), I(0))[1];
const clip = (x, j, k, v) => {
  x[j][k] = k ? Math.min(x[j][k], v) : Math.max(x[j][k], v);
};
const overlaps = (x, y) => x[0] <= y[1] && y[0] <= x[1];
export function obliqueDeparture(g, box, work) {
  if (g.a === g.b || !g.blocks?.length) return;
  const { a, b, sign, donorSign, blocks } = g,
    k = 3 - a - b,
    source = box.map((r) => r.slice()),
    target = g.targetBox.map((r) => r.slice());
  source[a] = g.plane;
  clip(source, b, +(sign < 0), g.targetBox[b][+(sign > 0)]);
  clip(target, a, +(donorSign < 0), g.plane[+(donorSign > 0)]);
  // Remove grazing side walls from the requested domain. This only
  // narrows coverage. Contacts still participate in the projection.
  for (const [x, j] of [
    [target, k],
    [source, k],
  ]) {
    for (const o of blocks) {
      const r = o[j];
      if (!overlaps(x[j], r) || !axes.every((i) => overlaps(o[i], x[i]))) continue;
      if (r[0] <= x[j][0] && r[1] < mid(x[j])) clip(x, j, 0, upper(r[1]));
      else if (r[1] >= x[j][1] && r[0] > mid(x[j])) clip(x, j, 1, lower(r[0]));
    }
  }
  const valid = (x, j) => x[j][0] < x[j][1];
  if (!valid(source, k) || !valid(source, b) || !valid(target, k) || !valid(target, a)) return;
  const Y = mid(target[b]),
    Z = mid(source[a]),
    H = sign * (source[b][+(sign > 0)] - Y),
    D = donorSign * (target[a][+(donorSign > 0)] - Z);
  let far = 0;
  for (const o of blocks) {
    if (!overlaps(o[k], [Math.min(source[k][0], target[k][0]), Math.max(source[k][1], target[k][1])]))
      continue;
    const u = (sign * (o[b][+(sign > 0)] - Y)) / H,
      v = (donorSign * (o[a][+(donorSign > 0)] - Z)) / D;
    if (!(u > 0 && v > 0 && u + v < 1)) continue;
    far = Math.max(far, v + Math.sqrt((u * v * (1 - v)) / (1 - u)));
  }
  if (!far) return;
  clip(target, a, +(donorSign < 0), Z + donorSign * D * far);
  if (!valid(target, a)) return;
  // Endpoint ownership cannot be inferred from an open chord. Decline
  // this comparison if a blocker can share a receiving contact. Include
  // coplanar source coverage explicitly even at flight fraction one.
  if (blocks.some((o) => axes.every((j) => overlaps(o[j], target[j])))) return;
  const masks = blocks.map((o) => possibleFlightEnd(target, source, o, [b, k])).filter(Boolean);
  for (const o of blocks)
    if (axes.every((j) => overlaps(o[j], source[j])))
      masks.push([b, k].map((j) => [Math.max(o[j][0], source[j][0]), Math.min(o[j][1], source[j][1])]));
  const events = [...new Set([...source[b], ...masks.flatMap((m) => m[0])])].sort((a, b) => a - b);
  const cuts = [];
  for (let j = 1; j < events.length; j++) {
    const l = events[j - 1],
      h = events[j];
    const holes = masks.filter((m) => m[0][0] < h && l < m[0][1]).map((m) => m[1]);
    for (const r of openIntervals(...source[k], holes)) {
      const prior = cuts.find((c) => c[b][1] === l && c[k].every((v, i) => v === r[i]));
      if (prior) prior[b][1] = h;
      else cuts.push(axes.map((i) => (i === a ? g.plane : i === b ? [l, h] : r)));
    }
  }
  work.oblique = { blocks: blocks.length, masks: masks.length, cuts: cuts.length, target };
  return cuts.length ? { source, target, cuts } : undefined;
}
