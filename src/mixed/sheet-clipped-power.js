// The same projected blockers restrict both tangential coordinates of a
// luminous rectangle. Carry the remaining signed area and its distance
// moment to a rational minorant of the Lambertian kernel.
import { interval as I, add, mul, div, sqrt, angle, pi, beerEnclosure } from '../elementary-interval.js';
import { openIntervals } from './illuminated-diffuse-transfer.js';
import { lineLanding, sendLines } from './longitudinal-landing.js';
import { snapshot } from './extent-snapshot.js';
const axes = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const width = (r) => sub(I(r[1]), I(r[0]));
const bounds2 = (r, cell) => {
  const d = sub(r, cell),
    near = Math.max(0, d[0], -d[1]),
    far = Math.max(d[1], -d[0]);
  return [Math.max(0, mul(I(near), I(near))[0]), mul(I(far), I(far))[1]];
};
// exp(-sigma*sqrt(t)) is convex in squared distance t. One tangent
// per channel bounds Beer for every donor rectangle in this relationship.
export function sheetAirLower(extent, target, sigma) {
  const distance2 = (box) => box.reduce((s, r, j) => add(s, bounds2(r, target[j])), I(0));
  const d = sqrt(distance2(extent))[1],
    D = I(d),
    t = mul(D, D);
  if (!(d > 0)) return () => axes.map(() => I(1));
  const terms = sigma.map((q) => {
    const s = I(Math.max(0, q[1]));
    return { base: beerEnclosure(mul(s, D)[1]), slope: div(s, mul(I(2), D)) };
  });
  return (box) => {
    const gap = sub(t, I(distance2(box)[1]));
    return terms.map(({ base, slope }) => I(Math.max(0, mul(base, add(I(1), mul(gap, slope)))[0])));
  };
}
// Take the transverse expectation at fixed longitudinal coordinate.
// The resulting kernel is (D+t²)^-2. Along a receiver normal its
// numerator is linear and the endpoint difference is rational. Otherwise
// the even decreasing density gives minimum interval mass at an extreme
// receiver coordinate. Each clear span uses the same transverse law.
function longitudinalMass(line, cell, H, holes, work) {
  const { x, z, mean, variance, density, range, facing } = line;
  const spans = holes.length ? openIntervals(...range, holes) : [range];
  if (!spans.length) return 0;
  let D = I(add(mul(H, H), add(variance, bounds2(mean, cell[x])))[1]);
  // Moving the receiver plane within its enclosure changes squared
  // distance by an affine function. Its maximum is at the far end.
  if (facing && facing.near[0] !== facing.far[0]) {
    const end = I(range[Number(facing.sign > 0)]);
    const shift = mul(sub(facing.near, facing.far), add(sub(end, facing.near), sub(end, facing.far)));
    D = I(add(D, shift)[1]);
  }
  if (!(D[0] > 0)) return 0;
  const q = (t) => add(D, mul(t, t));
  const r = facing ? undefined : sqrt(D);
  const primitive = (t) => add(div(t, q(t)), div(angle(div(t, r)), r));
  const mass = (l, h, p) => div(sub(primitive(sub(I(h), I(p))), primitive(sub(I(l), I(p)))), mul(I(2), D))[0];
  let total = I(0);
  for (const [l, h] of spans) {
    let value;
    if (facing) {
      const u = sub(I(l), facing.near),
        v = sub(I(h), facing.near);
      const numerator = mul(I(facing.sign), add(u, v));
      value = div(mul(width([l, h]), numerator), mul(I(2), mul(q(u), q(v))))[0];
    } else {
      const [lo, hi] = cell[z];
      value = mass(l, h, lo);
      if (lo !== hi) value = Math.min(value, mass(l, h, hi));
    }
    if (value > 0 && Number.isFinite(value)) total = add(total, I(value));
  }
  if (work) work.longitudinalSpans = (work.longitudinalSpans ?? 0) + spans.length;
  return Math.max(0, mul(density, total)[0]);
}
// Coplanar recipients see the same clipped launch measure. The receiver
// colour, air distance and shadows enter only after this operation.
function launchMeasure(g, foot, r, height) {
  const { a, b, uv, sign } = g,
    plane = g.targetBox[b][Number(sign > 0)];

  const box = snapshot(r.box).slice();
  if (a !== b) {
    box[b] = box[b].slice();
    if (sign > 0) box[b][0] = Math.max(plane, box[b][0]);
    else box[b][1] = Math.min(plane, box[b][1]);
  }
  if (uv.some((j) => box[j][0] >= box[j][1])) return;
  // The common exposure measure holds at every longitudinal point,
  // including after a receiving plane cuts that interval. Only a cut
  // across its depth invalidates the stored transverse moments.
  let moments = r.moments;
  if (moments && box[r.x].some((v, i) => v !== r.box[r.x][i])) {
    moments = r.restrict?.(box[r.x]);
    if (!moments) return;
  }
  const h = height(box[b]);
  if (h[0] <= 0) return;
  const w = box.map((r, k) => (k === a ? I(0) : width(r)));
  let mass = mul(h, mul(w[uv[0]], w[uv[1]]));
  const centre = box.map((r, j) => (j === a ? g.plane : mul(I(0.5), add(I(r[0]), I(r[1])))));
  const variance = w.map((q) => div(mul(q, q), I(12)));
  if (a !== b) centre[b] = add(centre[b], div(mul(I(sign), variance[b]), h));
  if (r.moments) {
    const x = r.x,
      z = uv.find((j) => j !== x),
      left = I(box[x][0]);
    // Use one common exposed submeasure over the longitudinal
    // interval at each depth. Both moment bounds cover this same
    // nonnegative density, even if the actual fraction varies along
    // the edge. The density lies in [0,1], so every
    // projected mask below can still remove at most its full mass.
    // Keep the receiver cosine inside all three transverse moments.
    const weighted = moments
      .slice(0, 3)
      .map((v, i) =>
        a !== b && b === x ? mul(I(sign), add(mul(sub(left, I(plane)), v), moments[i + 1])) : mul(h, v),
      );
    if (!(weighted[0][0] > 0)) return;
    mass = mul(weighted[0], w[z]);
    const mean = div(weighted[1], weighted[0]);
    centre[x] = add(left, mean);
    variance[x] = sub(div(weighted[2], weighted[0]), mul(mean, mean));
  }
  const spread = variance.reduce(add, I(0))[1];
  const spatial = r.spatial?.onSheet(centre, spread);
  const { x, z } = foot;
  let line;
  if (uv.includes(x) && uv.includes(z) && x !== z && (!r.moments || r.x === x)) {
    const facing = b === z ? { sign, near: I(plane), far: I(g.targetBox[b][Number(sign < 0)]) } : undefined;
    const density = div(mass, facing ? mul(w[z], h) : w[z]);
    line = { x, z, mean: centre[x], variance: variance[x], range: box[z], density, facing };
  }
  return { box, centre, spread, mass, spatial, line };
}

export function clippedSheetPower(g, foot, airLower, color, shadows, measures) {
  const { a, b, sign } = g;
  const plane = g.targetBox[b][Number(sign > 0)];
  const height = (r) => (a === b ? I(1) : mul(I(sign), sub(mul(I(0.5), add(I(r[0]), I(r[1]))), I(plane))));
  // The caller owns one preparation of immutable footprint rows. Include
  // both target endpoints because the longitudinal law uses the far face.
  const key = measures && [a, ...g.plane, b, sign, ...g.targetBox[b], foot.x, foot.z].join(',');
  const entries = [];
  for (const r of [...foot.lower, ...(foot.partial ?? foot.penumbrae ?? [])]) {
    let cache = measures?.get(r);
    if (measures && !cache) {
      cache = new Map();
      measures.set(r, cache);
    }
    const measure = cache?.has(key) ? cache.get(key) : launchMeasure(g, foot, r, height);
    cache?.set(key, measure);
    if (!measure) continue;
    const { box, centre, spread, mass, spatial, line } = measure;
    const beer = airLower(box);
    const gain = spatial && color.map((v, c) => div(mul(I(v), beer[c]), pi)[0]);
    const power = color.map((v, c) => div(mul(mul(I(v), I(r.unit[c])), beer[c]), pi)[0]);
    entries.push({ box, centre, spread, mass, power, spatial, gain, line });
  }
  return bindClipped(g, entries, shadows, height);
}

function bindClipped(g, entries, shadows, height) {
  const { a, b, uv } = g;
  return {
    entries: entries.length,
    landing: entries.some((e) => e.line)
      ? (stop, work) => lineLanding(g, entries, shadows, stop, work)
      : undefined,
    send: (...args) => sendLines(g, entries, ...args),
    lower(P, work) {
      const rgb = [0, 0, 0],
        H = g.height(P);
      if (H[0] <= 0) return rgb;
      const masks = shadows(P, H, work),
        factor = a === b ? mul(H, H) : H;
      if (work) Object.assign(work, { overlapTests: 0, partialMasks: 0, positiveTerms: 0 });
      for (const { box, centre, spread, mass, power, spatial, gain, line } of entries) {
        let left = mass[0];
        const holes = [];
        for (const m of masks) {
          if (work) work.overlapTests++;
          const [i, j] = uv,
            x = [Math.max(m[i][0], box[i][0]), Math.min(m[i][1], box[i][1])],
            z = [Math.max(m[j][0], box[j][0]), Math.min(m[j][1], box[j][1])];
          if (x[0] >= x[1] || z[0] >= z[1]) continue;
          if (work) work.partialMasks++;
          if (line) holes.push(m[line.z]);
          const loss = mul(height(b === i ? x : z), mul(width(x), width(z)));
          left = sub(I(left), I(loss[1]))[0];
          if (left <= 0 && !line) break;
        }
        const longitudinal = line ? longitudinalMass(line, P, H, holes, work) : 0;
        if (left <= 0 && !longitudinal) continue;
        if (work) work.positiveTerms++;
        const D = box.reduce((s, r, j) => add(s, bounds2(r, P[j])), I(0));
        const mean = centre.reduce((s, r, j) => add(s, I(bounds2(r, P[j])[1])), I(spread))[1];
        // Each removed unit of mass carried at least D_min of the second
        // moment. The residual upper is monotone in the guaranteed clear mass.
        const near = Math.max(0, D[0]);
        const excess = Math.max(0, sub(I(mean), I(near))[1]);
        const upper = left > 0 ? Math.min(D[1], add(I(near), div(mul(mass, I(excess)), I(left)))[1]) : 0;
        const k = upper > 0 ? div(mul(factor, I(left)), mul(I(upper), I(upper))) : I(0);
        const extended = mul(factor, I(longitudinal));
        for (const c of axes) {
          // 1/(s² t²) is jointly convex on positive squared distances.
          // Both moment bounds use the same surviving height-weighted set.
          const value =
            spatial && left > 0
              ? Math.max(power[c], mul(I(gain[c]), I(spatial(mass, left, c)))[0])
              : power[c];
          const best = Math.max(mul(k, I(value))[0], mul(extended, I(power[c]))[0]);
          rgb[c] = Math.max(0, add(I(rgb[c]), I(best))[0]);
        }
      }
      return rgb;
    },
  };
}
