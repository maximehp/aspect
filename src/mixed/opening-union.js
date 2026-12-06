// A path between two diffuse sheets has FOUR endpoint coordinates.
// Products separated on any one of them are disjoint in an area read.
// For a point read use only donor coordinates. Closed receiver windows
// can touch at the very point being evaluated.
import { add, mul, div, interval as I } from '../elementary-interval.js';
const contains = ([l, h], [a, b]) => l <= a && h >= b;
const plus = (x, y) => (x && y ? Math.max(0, add(I(x), I(y))[0]) : x || y);
function schedule(parts, j) {
  const order = parts.slice().sort((a, b) => a.extent[j][1] - b.extent[j][1]);
  let useful = false;
  const steps = order.map((p, i) => {
    let l = 0,
      r = i;
    while (l < r) {
      const m = (l + r) >> 1;
      if (order[m].extent[j][1] <= p.extent[j][0]) l = m + 1;
      else r = m;
    }
    if (l) useful = true;
    return [p, l];
  });
  return useful ? steps : null;
}
export function openingUnion(group, work) {
  const byKey = new Map();
  for (const f of group)
    for (const p of f.transverse?.parts ?? []) {
      if (!byKey.has(p.key)) byKey.set(p.key, []);
      byKey.get(p.key).push(p);
    }
  const nested = new Map(),
    plans = [];
  for (const [key, parts] of byKey) {
    if (parts.length < 2) continue;
    const axes = [0, 1, 2, 3].map((j) => schedule(parts, j));
    if (axes.some(Boolean)) plans.push({ key, axes });
    // Pruning is only for an entirely competing family. Never discard
    // a narrower product which can add to a disjoint neighbour.
    if (axes[0] || axes[1]) continue;
    for (const [i, p] of parts.entries())
      for (const [j, q] of parts.entries()) {
        if (i === j || !contains(q.extent[0], p.extent[0]) || !contains(q.extent[1], p.extent[1])) continue;
        if (j > i && contains(p.extent[0], q.extent[0]) && contains(p.extent[1], q.extent[1])) continue;
        if (!nested.has(p)) nested.set(p, []);
        nested.get(p).push(q);
      }
  }
  work.nestedProducts = (work.nestedProducts ?? 0) + nested.size;
  work.disjointFamilies = (work.disjointFamilies ?? 0) + plans.length;
  return { nested, plans };
}
export function collectOpenings(union, counts, cell) {
  const values = new Map(),
    weights = new Map();
  const plans = union?.plans,
    pending = [];
  // A larger physical aperture need not give a sharper numerical lower
  // (Beer, signed cancellation). Skip only after the competing result
  // pays for the complete unattenuated narrow product in every channel.
  function covered(p, H, X) {
    const row = values.get(p.key);
    if (!row) return false;
    const [l, h] = p.extent[0],
      near = Math.max(0, add(I(l), I(-X[1]))[0], add(I(X[0]), I(-h))[0]);
    const d = add(mul(H, H), mul(I(near), I(near)));
    const width = add(I(h), I(-l)),
      depth = add(p.b, [-p.a[1], -p.a[0]]);
    const mass = div(mul(mul(width, depth), mul(H, I(p.exposureCeiling))), mul(add(d, p.a), add(d, p.b)));
    return p.power.every((v, i) => mul(v, mass)[1] <= row[i]);
  }
  return {
    defer(p, H, X, read) {
      if (!cell) return false;
      for (const q of union?.nested.get(p) ?? []) {
        if (!q.target.every(([l, h], j) => j === q.normal || (l <= cell[j][0] && cell[j][1] < h))) continue;
        if (!values.has(p.key)) values.set(p.key, [0, 0, 0]);
        pending.push({ p, H, X, read });
        return true;
      }
      return false;
    },
    take(key, i, x, part) {
      if (!(x[0] > 0 && Number.isFinite(x[0]))) return;
      if (!values.has(key)) values.set(key, [0, 0, 0]);
      const row = values.get(key);
      row[i] = Math.max(row[i], x[0]);
      if (plans?.length && part) {
        if (!weights.has(part)) weights.set(part, [0, 0, 0]);
        weights.get(part)[i] = x[0];
      }
      if (counts) counts.sourceComparisons = (counts.sourceComparisons ?? 0) + 1;
    },
    total() {
      for (const { p, H, X, read } of pending) {
        if (covered(p, H, X)) {
          if (counts) counts.savedEdges = (counts.savedEdges ?? 0) + p.edges.length;
        } else {
          if (counts) counts.replayedEdges = (counts.replayedEdges ?? 0) + p.edges.length;
          read();
        }
      }
      pending.length = 0;
      for (const { key, axes } of plans ?? []) {
        const row = values.get(key);
        if (!row) continue;
        for (let j = 0; j < (cell ? 2 : 4); j++)
          if (axes[j])
            for (let c = 0; c < 3; c++) {
              const sums = [0];
              for (const [p, k] of axes[j])
                sums.push(Math.max(sums.at(-1), plus(sums[k], weights.get(p)?.[c] ?? 0)));
              if (sums.at(-1) > row[c]) {
                row[c] = sums.at(-1);
                if (counts) counts.disjointGains = (counts.disjointGains ?? 0) + 1;
              }
            }
      }
      const out = [I(0), I(0), I(0)];
      for (const row of values.values()) for (let c = 0; c < 3; c++) out[c] = add(out[c], I(row[c]));
      return out.map((x) => Math.max(0, x[0]));
    },
  };
}
