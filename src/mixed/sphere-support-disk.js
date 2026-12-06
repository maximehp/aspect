// A finite sheet nearly tangent to a ball can touch the outward rounded
// box for its entire pupil. Use the concentric physical pupil on the
// near side of that sheet. Rays on the one tangent line have zero area.
import { interval as I, add } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
export function sphereSupportDisk(centre, R, blocks) {
  const full = centre.map((q) => add(q, [-R[1], R[1]]));
  let radius = 0;
  for (const b of blocks) {
    const k = b.planeAxis;
    if (k === undefined || b.some((q, j) => q[0] > full[j][1] || q[1] < full[j][0])) continue;
    const gap = sub(centre[k], b[k]),
      d = Math.max(0, gap[0], -gap[1]);
    if (d > 0 && d <= R[0]) radius = Math.max(radius, d);
  }
  if (!radius) return;
  const target = centre.map((q) => add(q, [-radius, radius])),
    supports = [];
  for (const b of blocks) {
    const k = b.planeAxis;
    if (k === undefined) continue;
    const d = sub(centre[k], b[k]);
    if (d[0] >= radius) supports.push([b, k, 1]);
    else if (-d[1] >= radius) supports.push([b, k, -1]);
  }
  target.ballSupports = new Map(supports.map(([b, k, sign]) => [b, { k, sign }]));
  return { radius, target };
}
