// Inside one physical depth interval retain both projections of each
// obstacle. A finite source must clear its window and miss every shadow
// on the donor. Fully dark cores restrict the possible emitting support.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
export function parallelSolarFootprint(source) {
  const geometry = source.clearSolarDomain,
    support = source.shutterSupport();
  if (!geometry || !support) return;
  const { x, z, shear } = geometry;
  const covers = geometry.physicalMasks();
  function strips(e) {
    const donor = e ? source.box : source.innerBox;
    const envelope = e ? support.outer : support.common;
    const masks = e
      ? [
          ...support.dark.map((r) => ({ r })),
          ...geometry.parallelCores().map((r) => ({ r, worldOnly: true })),
        ]
      : covers;
    const l = Math.max(envelope[0][0], donor[x][0]),
      h = Math.min(envelope[0][1], donor[x][1]);
    if (h <= l) return [];
    const events = [...new Set([l, h, ...masks.flatMap(({ r }) => r[0]).filter((v) => v > l && v < h)])].sort(
      (a, b) => a - b,
    );
    const rows = [];
    for (let i = 1; i < events.length; i++) {
      const left = events[i - 1],
        right = events[i],
        shift = mul(I(shear), [left, right]);
      const base = [
        Math.max(donor[z][0], add(I(envelope[1][0]), shift)[1 - e]),
        Math.min(donor[z][1], add(I(envelope[1][1]), shift)[e]),
      ];
      if (base[0] >= base[1]) continue;
      const holes = [];
      for (const { r, world, worldOnly } of masks) {
        if (e ? r[0][0] > left || r[0][1] < right : r[0][0] >= right || r[0][1] <= left) continue;
        const a = worldOnly ? r[1][0] : Math.max(world?.[0] ?? -Infinity, add(I(r[1][0]), shift)[e]);
        const b = worldOnly ? r[1][1] : Math.min(world?.[1] ?? Infinity, add(I(r[1][1]), shift)[1 - e]);
        if (a <= b) holes.push([a, b]);
      }
      for (const [bottom, top] of openIntervals(...base, holes)) {
        const box = source.box.map((r) => r.slice());
        box[x] = [left, right];
        box[z] = [bottom, top];
        const power = source.unoccludedSolar(box);
        if (e && !power) return;
        if (power) rows.push({ box, unit: power[e] });
      }
    }
    return rows;
  }
  const lower = strips(0),
    upper = strips(1);
  // Physical shadow bands are disjoint from the already counted bright
  // rectangles. Only use the axial core where both rounded supports hold.
  const penumbrae = [];
  const donor = source.innerBox;
  const bands = geometry.roundedSupports?.() ?? [];
  // A connected group can illuminate one shared donor across several
  // overlapping penumbrae. Try its common longitudinal core first.
  // Individual supports can still supply the uncovered margins.
  const groups = [];
  for (const {
    r: [depth],
    solid,
  } of bands.slice().sort((a, b) => a.r[0][0] - b.r[0][0])) {
    const last = groups.at(-1);
    if (last && depth[0] < last.r[0][1]) {
      last.r[0][1] = Math.max(last.r[0][1], depth[1]);
      last.solid = [Math.max(last.solid[0], solid[0]), Math.min(last.solid[1], solid[1])];
      last.shared = true;
    } else groups.push({ r: [depth.slice()], solid });
  }
  for (const { r, solid } of [...groups.filter((g) => g.shared), ...bands]) {
    if (!(solid[0] < solid[1])) continue;
    const depth = [
      Math.max(r[0][0], donor[x][0], support.common[0][0]),
      Math.min(r[0][1], donor[x][1], support.common[0][1]),
    ];
    if (depth[0] >= depth[1]) continue;
    const shift = mul(I(shear), depth);
    const lo = Math.max(donor[z][0], add(I(Math.max(solid[0], support.common[1][0])), shift)[1]);
    const hi = Math.min(donor[z][1], add(I(Math.min(solid[1], support.common[1][1])), shift)[0]);
    if (!(lo < hi)) continue;
    const holes = [...lower, ...penumbrae]
      .filter((t) => t.box[x][0] < depth[1] && t.box[x][1] > depth[0])
      .map((t) => t.box[z]);
    const cut = new Set([lo, hi]);
    for (const hole of holes) for (const v of hole) if (v > lo && v < hi) cut.add(v);
    for (const { r: m } of covers)
      if (m[0][0] < depth[1] && m[0][1] > depth[0]) {
        for (const end of m[1]) {
          // Pulling an endpoint back through the shear rounds out again.
          // Include the neighbouring certainly separated span. The domain
          // predicate below still verifies the entire closed interval.
          const below = add(I(end), I(shift[0]))[0],
            above = add(I(end), I(shift[1]))[1];
          const over = add(I(below), I(-shift[0]))[1] - end;
          const under = end - add(I(above), I(-shift[1]))[0];
          for (const v of [add(I(below), I(-Math.max(0, over)))[0], add(I(above), I(Math.max(0, under)))[1]])
            if (v > lo && v < hi) cut.add(v);
        }
      }
    const spans = [];
    const points = [...cut].sort((a, b) => a - b);
    const cell = (l, h) => source.box.map((q, j) => (j === x ? depth : j === z ? [l, h] : q));
    for (let i = 1; i < points.length; i++) {
      const l = points[i - 1],
        h = points[i];
      if (holes.some(([a, b]) => a < h && b > l) || !geometry.illuminatedMoments(cell(l, h))) continue;
      const prev = spans.at(-1);
      if (prev && prev[1] === l && geometry.illuminatedMoments(cell(prev[0], h))) prev[1] = h;
      else spans.push([l, h]);
    }
    for (const [l, h] of spans) {
      const box = cell(l, h),
        density = source.solarDensity(box);
      if (!density) continue;
      // Nonnegative powers about the left endpoint preserve both
      // inequalities even when the signed minorant dips below zero.
      const width = add(I(depth[1]), I(-depth[0]));
      const whole = [width];
      let power = width;
      for (let k = 2; k <= 4; k++) {
        power = mul(power, width);
        whole.push(div(power, I(k)));
      }
      const exposed = geometry.illuminatedMoments(box);
      const low = exposed(depth[0], whole, 0),
        high = exposed(depth[0], whole, 1);
      if (!low || !high || !(low[0][0] > 0)) continue;
      const moments = low.map((v, k) => [Math.max(0, v[0]), Math.min(whole[k][1], high[k][1])]);
      if (moments.every(([a, b]) => a <= b)) penumbrae.push({ box, unit: density[0], moments, x });
    }
  }
  return withExposure(
    { lower, upper, x, z, penumbrae },
    () => sweptDonation(source, support, groups, lower),
    groups.length,
  );
}

// Release the source constructor once the physical measure exists.
// Retained observations need just its motion, support and primitives.
function withExposure(foot, build, groups) {
  const { z, penumbrae } = foot;
  const work = { groups, builds: 0 };
  let swept, selected;
  const prepare = () => {
    if (build) {
      const t = performance.now();
      swept = build();
      work.ms = performance.now() - t;
      work.builds++;
      work.laws = new Set(swept.map((r) => r.law)).size;
      build = undefined;
    }
    return swept;
  };
  // A restricted copy can replace lower/penumbrae. It must not inherit
  // the original whole-domain comparison or its source closure.
  return Object.defineProperties(foot, {
    exposureWork: { value: work },
    swept: { value: prepare },
    partial: {
      get() {
        if (selected) return selected;
        // The two proofs may claim the same histories. Pick one entire
        // measure by its positive RGB integral at unit input. This is
        // a cost/coverage choice, never a claim of pointwise dominance.
        const score = (rows) =>
          rows.reduce(
            (s, r) => s + r.moments[0][0] * (r.box[z][1] - r.box[z][0]) * r.unit.reduce((a, b) => a + b, 0),
            0,
          );
        const alternative = prepare();
        return (selected = score(alternative) > score(penumbrae) ? alternative : penumbrae);
      },
    },
  });
}

// Restrict one translated shadow law to disjoint physical donor extents.
// All already counted bright interiors are removed before transport.
// Outer cross sections remain safe even when an axial end falls away.
function sweptDonation(source, support, groups, lower) {
  const g = source.clearSolarDomain,
    { x, z, shear } = g,
    donor = source.innerBox;
  const stops = g.sweptStops?.();
  if (!stops) return [];
  const rows = [];
  for (const { r } of groups) {
    const depth = [
      Math.max(r[0][0], donor[x][0], support.common[0][0]),
      Math.min(r[0][1], donor[x][1], support.common[0][1]),
    ];
    if (depth[0] >= depth[1]) continue;
    const shift = mul(I(shear), depth);
    const lo = Math.max(donor[z][0], add(I(support.common[1][0]), shift)[1]);
    const hi = Math.min(donor[z][1], add(I(support.common[1][1]), shift)[0]);
    if (!(lo < hi)) continue;
    const overlaps = (q) => q[0] < depth[1] && depth[0] < q[1];
    const holes = lower.filter((q) => overlaps(q.box[x])).map((q) => q.box[z]);
    for (const { r, world } of stops)
      if (overlaps(r[0])) {
        const l = Math.max(world?.[0] ?? -Infinity, add(I(r[1][0]), shift)[0]);
        const h = Math.min(world?.[1] ?? Infinity, add(I(r[1][1]), shift)[1]);
        if (l < h) holes.push([l, h]);
      }
    const open = openIntervals(lo, hi, holes);
    if (!open.length) continue;
    const law = g.sweptExposure(depth),
      moments = law?.restrict(depth);
    if (!moments) continue;
    for (const span of open) {
      const box = source.box.map((q, j) => (j === x ? depth : j === z ? span : q));
      const density = source.solarDensity(box);
      if (density) rows.push({ box, x, unit: density[0], moments, restrict: law.restrict, law });
    }
  }
  return rows;
}
