// Discover a clear rectangular air corridor between real facing sheets.
import { interval as I, add } from '../elementary-interval.js';
import { exact, addQ, subQ } from '../authored-scalar.js';
import { prepareSettledGap } from './settled-air-gap.js';
const axes = [0, 1, 2];
const positive = (x) => (Number.isFinite(x) ? Math.max(0, x) : 0);
function axial(s) {
  const n = s.geom.normal;
  if ([s.chart.axisU, s.chart.axisV].some((v) => v.filter((x) => x.n).length !== 1)) return;
  if (n.filter((x) => x.n).length !== 1) return;
  const j = n.findIndex((x) => x.n);
  return { j, sign: s.side * (n[j].n > 0n ? 1 : -1), depth: s.chart.center[j] };
}
const intersection = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];
const width = (r) => Math.max(0, r[1] - r[0]);
function corridor(source, target, j, lo, hi, air, sheets, obstacles) {
  if (subQ(lo, air[j][0]).n < 0n || subQ(hi, air[j][1]).n > 0n) return;
  const uv = axes.filter((k) => k !== j);
  let bounds = uv.map((k) => [I(air[k][0])[1], I(air[k][1])[0]]);
  const score = (box) => uv.reduce((v, k, i) => v * width(intersection(box[i], target.geom.box[k])), 1);
  for (const b of obstacles) {
    if (b.receiver === source.id || b.receiver === target.id) continue;
    const range = sheets[b.receiver]?.range[j] ?? b[j].map(exact);
    if (subQ(range[1], lo).n <= 0n || subQ(range[0], hi).n >= 0n) continue;
    if (uv.some((k, i) => b[k][1] <= bounds[i][0] || b[k][0] >= bounds[i][1])) continue;
    let best,
      area = 0;
    for (const [i, k] of uv.entries())
      for (const end of [0, 1]) {
        const box = bounds.map((r) => r.slice());
        box[i][end] = end ? Math.min(box[i][1], b[k][0]) : Math.max(box[i][0], b[k][1]);
        const value = score(box);
        if (value > area) {
          area = value;
          best = box;
        }
      }
    if (!best) return;
    bounds = best;
  }
  return { bounds, uv };
}

export function parallelAirBridge(sides, target, medium, sheets, obstacles, cache) {
  const b = axial(target);
  if (!b || target.law) return;
  const air = axes.map((j) => {
    const c = exact(medium.center[j]),
      r = exact(medium.half[j]);
    return [subQ(c, r), addQ(c, r)];
  });

  const pairs = [];
  for (const source of sides) {
    const a = axial(source);
    if (!a || source.law || a.j !== b.j || a.sign === b.sign || !source.lamps.some((l) => l.t.lit.length))
      continue;
    const [lo, hi] = a.sign > 0 ? [a.depth, b.depth] : [b.depth, a.depth];
    if (subQ(hi, lo).n <= 0n) continue;
    const gap = corridor(source, target, a.j, lo, hi, air, sheets, obstacles);
    if (!gap) continue;
    const { bounds, uv } = gap,
      h = I(subQ(hi, lo));
    const patches = [];
    for (const [i, { t }] of source.lamps.entries()) {
      if (t.fields.length !== 1) continue;
      for (const { box, unit } of t.lit) {
        const patch = uv.map((k, j) => intersection(box[k], bounds[j]));
        if (patch.every(width)) patches.push({ i, patch, unit });
      }
    }
    if (!patches.length) continue;
    const pair = { source: source.id, bounds, uv, h, patches };
    pair.prepare = prepareSettledGap(pair, source, target, medium, a.j, a.sign, cache);
    pairs.push(pair);
  }
  if (!pairs.length) return;
  return (weights) => {
    const gaps = pairs.flatMap((pair) => (pair.prepare ? [pair.prepare(weights)] : []));
    return {
      gaps,
      settled(cell) {
        const value = [0, 0, 0];
        for (const gap of gaps) {
          const light = gap.lower(cell);
          for (const c of axes) if (light[c]) value[c] = positive(add(I(value[c]), I(light[c]))[0]);
        }
        return value;
      },
      domains: pairs.map(({ source, bounds, uv, h, patches }) => ({
        source,
        bounds,
        uv,
        h,
        regions: patches.length,
      })),
    };
  };
}
