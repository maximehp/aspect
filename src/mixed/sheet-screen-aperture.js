// Coplanar opaque sheets spanning one transverse coordinate restrict
// every straight arrival to the same union of physical openings.
import { sheetChart } from '../sheet-geometry.js';
import { absQ, addQ, subQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { rectanglePupil } from './sheet-pupil.js';
const neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const compare = (x, y) => Number(subQ(x, y).n > 0n) - Number(subQ(x, y).n < 0n);
function span(s, j) {
  const d = addQ(absQ(s.axisU[j]), absQ(s.axisV[j]));
  return [subQ(s.center[j], d), addQ(s.center[j], d)];
}
// Union exact endpoints before outward conversion. Touching authored
// edges leave zero angular measure even at non-binary coordinates.
function openings(rows, range) {
  rows.sort((a, b) => compare(a[0], b[0]));
  const gaps = [];
  let end;
  for (const [l, h] of rows) {
    if (end && compare(h, end) <= 0) continue;
    if (!end || compare(l, end) > 0) gaps.push([end ? I(end)[0] : -Infinity, I(l)[1]]);
    end = h;
  }
  gaps.push([I(end)[0], Infinity]);
  return gaps.map(([l, h]) => [Math.max(l, range[0]), Math.min(h, range[1])]).filter(([l, h]) => l < h);
}
export function screenAperture(room, g, Q, P, screens) {
  const { a, b, uv, sign } = g;
  if (a !== b) return;
  const groups = new Map();
  for (const screen of screens) {
    if (screen.planeAxis !== a) continue;
    const chart = sheetChart(room.rectangles[screen.receiver]);
    const z = chart.center[a],
      key = z.n + '/' + z.d;
    if (!groups.has(key)) groups.set(key, { z, rows: [] });
    groups.get(key).rows.push(chart);
  }
  let best;
  for (const { z, rows } of groups.values()) {
    const d = sub(Q[a], P[a]),
      h = sub(I(z), P[a]);
    const t = d[0] > 0 ? div(h, d) : div(neg(h), neg(d));
    if (!(t[0] > 0 && t[1] < 1)) continue;
    const pencil = uv.map((j) => add(mul(sub(I(1), t), P[j]), mul(t, Q[j])));
    for (const [i, j] of uv.entries()) {
      const k = uv[1 - i],
        extent = pencil[1 - i];
      const masks = rows
        .filter((s) => {
          const [l, h] = span(s, k);
          return I(l)[1] <= extent[0] && I(h)[0] >= extent[1];
        })
        .map((s) => span(s, j));
      if (!masks.length) continue;
      const gaps = openings(masks, pencil[i]);
      if (!gaps.length) return { cap: 0, upper: () => 0 };
      // The projected marginal across an infinite strip is even and
      // decreasing. Center all available width to maximize the mass.
      const width = gaps.reduce((v, [l, h]) => add(v, sub(I(h), I(l))), I(0));
      const cap = Math.min(1, div(width, sqrt(add(mul(width, width), mul(I(4), mul(h, h)))))[1]);
      if (!(cap < (best?.cap ?? 1))) continue;
      function upper(cell) {
        const H = g.height(cell);
        let total = 0;
        for (const gap of gaps) {
          const x = div(sub(gap, mul(sub(I(1), t), cell[j])), t);
          const box = Q.slice();
          box[j] = [Math.max(x[0], Q[j][0]), Math.min(x[1], Q[j][1])];
          if (box[j][0] >= box[j][1]) continue;
          total = add(I(total), I(rectanglePupil(box, a, b, sign, cell, H)[1]))[1];
        }
        return Math.min(cap, total);
      }
      best = { cap, upper };
    }
  }
  return best;
}
