// On a complete receiving extent each projected height is affine. Its
// minimum can be zero at a contact. Sum the guaranteed contributions
// from distinct last owners BEFORE checking the corners. This proves a
// single comparison for an arbitrary number of changes of owner.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { dominance } from './spatial-landing.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const h = (law, p) => mul(I(law.height.sign), sub(p[law.height.axis], law.height.plane));
export function sideRate(first, rows, normal, work) {
  const terms = new Map();
  for (const { from, law } of rows) {
    if (first.box.some(([l, r], j) => j !== normal && (l < law.box[j][0] || r > law.box[j][1]))) continue;
    // Compare only denominators. Restore the actual projected heights
    // separately. A given last owner may contribute at most once.
    const ratio = dominance(first, { ...law, box: first.box, height: first.height });
    if (!(ratio > 0)) continue;
    const score = ratio * Math.max(...law.power);
    if ((terms.get(from)?.score ?? 0) < score) terms.set(from, { law, ratio, score });
  }
  work.covered += terms.size;
  const [a, b] = axes.filter((j) => j !== normal),
    rates = [1, 1, 1];
  for (const x of first.box[a])
    for (const y of first.box[b]) {
      const p = first.box.slice();
      p[a] = I(x);
      p[b] = I(y);
      const f = first.height,
        x0 = p[f.axis];
      const height =
        (f.sign > 0 && x0[1] <= f.plane[0]) || (f.sign < 0 && x0[0] >= f.plane[1]) ? 0 : h(first, p)[1];
      if (height <= 0) continue;
      const total = axes.map(() => I(0));
      for (const { law, ratio } of terms.values()) {
        const m = mul(I(ratio), h(law, p));
        for (const c of axes) total[c] = add(total[c], mul(I(law.power[c]), m));
      }
      for (const c of axes)
        if (first.power[c] > 0) {
          const price = mul(I(height), I(first.power[c]))[1];
          const candidate = price > 0 && total[c][0] > price ? 1 : div(total[c], I(price))[0];
          rates[c] = Math.min(rates[c], Number.isFinite(candidate) ? Math.max(0, candidate) : 0);
        }
    }
  return rates;
}
