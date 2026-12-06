// Keep all laws for transport. A weaker point comparison can still be
// sharper after a later approximation. Only point/cell reads use this list.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (x) => mul(x, x);
const envelopes = new WeakMap();
export const readAlternatives = (rows) => envelopes.get(rows) ?? rows;
// qA <= t qB suffices, t=min sqrt(powerA/powerB). Maximise
// qA-t qB over the actual box. The coordinates separate, and a
// concave quadratic may also attain its maximum at its vertex.
export function stronger(a, b) {
  let t = Infinity;
  for (let j = 0; j < 3; j++)
    if (b.power[j] > 0) {
      if (!(a.power[j] > 0)) return false;
      t = Math.min(t, sqrt(div(I(a.power[j]), I(b.power[j])))[0]);
    }
  if (!Number.isFinite(t) || !(t > 0)) return false;
  const r = I(t);
  let total = sub(a.v, mul(r, b.v));
  for (let j = 0; j < 3; j++) {
    const A = a.center[j],
      B = b.center[j],
      [l, h] = b.box[j];
    const f = (x) => sub(sq(sub(x, A)), mul(r, sq(sub(x, B))))[1];
    let m = Math.max(f(I(l)), f(I(h)));
    if (t > 1) {
      const p = div(sub(mul(r, B), A), sub(r, I(1)));
      if (!p.every(Number.isFinite)) return false;
      if (p[1] >= l && p[0] <= h) m = Math.max(m, f([Math.max(l, p[0]), Math.min(h, p[1])]));
    }
    total = add(total, I(m));
  }
  return total[1] < 0;
}
export function prepareAlternatives(rows, work) {
  const groups = new Map(),
    keep = new Set();
  for (const law of rows) {
    if (law.restrict || law.send || law.windows || law.gain !== 1 || !(law.v[0] > 0)) {
      keep.add(law);
      continue;
    }
    const key = [...law.box.flat(), law.height.axis, law.height.sign, ...law.height.plane].join(',');
    let group = groups.get(key);
    if (!group) groups.set(key, (group = []));
    let covered = false;
    for (let i = group.length - 1; i >= 0; i--) {
      work.envelopePairs = (work.envelopePairs ?? 0) + 1;
      if (stronger(group[i], law)) {
        covered = true;
        break;
      }
      if (stronger(law, group[i])) group.splice(i, 1);
    }
    if (!covered) group.push(law);
  }
  for (const group of groups.values()) for (const v of group) keep.add(v);
  const out = rows.filter((v) => keep.has(v));
  work.envelopeRemoved = (work.envelopeRemoved ?? 0) + rows.length - out.length;
  envelopes.set(rows, out);
  return rows;
}
