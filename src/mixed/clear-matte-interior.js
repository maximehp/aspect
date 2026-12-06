// A connected clear source rectangle from physical shadow inequalities.
// Sweep only projected obstacle edges; the returned region has a uniform
// lower illumination across its full area.
import { interval as I, add } from '../elementary-interval.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
const axes = [0, 1, 2];
export function clearMatteInterior(target, masks, donor) {
  const uv = axes.filter((j) => j !== target.axis);
  const inner = target.qbox.map(([l, h], j) => (j === target.axis ? [I(l)[0], I(h)[1]] : [I(l)[1], I(h)[0]]));
  const [x, z] = uv;
  if (uv.some((j) => inner[j][0] >= inner[j][1])) return;
  const clipped = masks
    .map((r) => r.map(([l, h], k) => [Math.max(l, inner[uv[k]][0]), Math.min(h, inner[uv[k]][1])]))
    .filter((r) => r.every(([l, h]) => l <= h));
  const cut = [...new Set([...inner[x], ...clipped.flatMap((r) => r[0])])].sort((a, b) => a - b);
  let best,
    score = 0;
  for (let i = 1; i < cut.length; i++) {
    const left = cut[i - 1],
      right = cut[i];
    const holes = clipped.filter((r) => r[0][0] < right && r[0][1] > left).map((r) => r[1]);
    for (const [lo, hi] of openIntervals(...inner[z], holes)) {
      const cell = inner.map((r) => r.slice());
      cell[x] = [left, right];
      cell[z] = [lo, hi];
      for (const j of uv) cell[j] = [add(I(cell[j][0]), I(0))[1], add(I(cell[j][1]), I(0))[0]];
      let H = 1;
      if (donor.axis !== target.axis) {
        const k = donor.axis,
          b = donor.sign > 0 ? 0 : 1,
          origin = I(donor.qbox[k][0]);
        const far = donor.sign * (cell[k][1 - b] - origin[b]);
        if (far <= 0) continue;
        // The guaranteed height times remaining width is maximal at
        // half the far height when the near edge would otherwise be lower.
        const split = origin[b] + (donor.sign * far) / 2;
        cell[k][b] = donor.sign > 0 ? Math.max(cell[k][b], split) : Math.min(cell[k][b], split);
        H = donor.sign * (cell[k][b] - origin[b]);
      }
      if (uv.some((j) => cell[j][0] >= cell[j][1])) continue;
      const value = H * (cell[x][1] - cell[x][0]) * (cell[z][1] - cell[z][0]);
      if (value > score) {
        score = value;
        best = cell;
      }
    }
  }
  return best;
}
