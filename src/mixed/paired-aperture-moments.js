// Integrate receiving area and its first two moments for each distinct
// source exclusion. Endpoints come only from physical obstacle supports.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const contains = (a, b) => a.every(([l, h], i) => l <= b[i][0] && h >= b[i][1]);
export function pairedApertureMoments(masks) {
  const active = masks.filter(
    (m, i) =>
      !masks.some(
        (b, j) =>
          i !== j &&
          contains(b.birth, m.birth) &&
          contains(b.hit, m.hit) &&
          (j < i || !contains(m.birth, b.birth) || !contains(m.hit, b.hit)),
      ),
  );
  const ordered = (bounds) => [...new Set([-1, 1, ...bounds.flat()])].sort((a, b) => a - b);
  const xs = ordered(active.map((m) => m.hit[0])),
    groups = new Map();
  for (let i = 1; i < xs.length; i++) {
    const l = xs[i - 1],
      h = xs[i];
    const slab = active.filter((m) => m.hit[0][0] < h && m.hit[0][1] > l);
    const ys = ordered(slab.map((m) => m.hit[1]));
    for (let j = 1; j < ys.length; j++) {
      const a = ys[j - 1],
        b = ys[j];
      const blockers = slab.filter((m) => m.hit[1][0] < b && m.hit[1][1] > a);
      const key = blockers.map((m) => m.id).join(',');
      let group = groups.get(key);
      if (!group) {
        group = { birth: blockers.map((m) => m.birth), moments: Array.from({ length: 6 }, () => I(0)) };
        groups.set(key, group);
      }
      const width = sub(I(h), I(l)),
        height = sub(I(b), I(a)),
        mass = mul(width, height);
      const u = mul(I(0.5), add(I(l), I(h))),
        v = mul(I(0.5), add(I(a), I(b)));
      const values = [
        I(1),
        u,
        v,
        add(mul(u, u), div(mul(width, width), I(12))),
        mul(u, v),
        add(mul(v, v), div(mul(height, height), I(12))),
      ];
      for (let k = 0; k < 6; k++) group.moments[k] = add(group.moments[k], mul(mass, values[k]));
    }
  }
  return groups.values();
}
