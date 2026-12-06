// Shear each depth interval by the incident beam. Changes of physical
// casting depth determine the intervals; every surviving aperture point
// sees the entire emitter at every depth in that interval.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { intersectRayHalfspaces, possibleFlightOrigin, possibleFlightOrigins } from './convex-flight-clearance.js';
import { clearMoments } from './illuminated-air-mass.js';
const neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
export function restrictIlluminatedBeam(beam) {
  const { k, airRange, airInner, desired } = beam;
  const axes = [0, 1, 2].filter((j) => j !== k);
  const boundary = (p) => [I(p.side * p.h), I(p.side * p.m)];
  const window = axes.map((j) => [
    [[I(airInner[j][0]), I(0)], ...desired.filter((p) => p.j === j && p.side > 0).map(boundary)],
    [[I(airInner[j][1]), I(0)], ...desired.filter((p) => p.j === j && p.side < 0).map(boundary)],
  ]);
  const shadows = [];
  for (const s of beam.shadows) {
    const conditions = [];
    for (const [t, j] of axes.entries()) {
      const lower = window[t][0].concat(s.edges.filter((p) => p.j === j && p.side < 0).map(boundary));
      const upper = window[t][1].concat(s.edges.filter((p) => p.j === j && p.side > 0).map(boundary));
      for (const [a, b] of lower) for (const [c, d] of upper) conditions.push([sub(c, a), sub(d, b)]);
    }
    const limits = intersectRayHalfspaces([Math.max(0, airRange[0], s.depth), airRange[1]], conditions, true);
    if (limits && limits[1] > limits[0]) {
      shadows.push({ ...s, depth: limits[0], end: limits[1], clearLength: s.prepareMeasure?.() });
    }
  }
  return { ...beam, shadows };
}
export function illuminatedAirCollectors(beam, depthLimits = []) {
  const { gate, k, sign, airInner, desired, shadows, slopes } = beam;
  const transverse = [0, 1, 2].filter((j) => j !== k);
  const depth = mul(I(sign), sub(airInner[k], gate));
  const start = Math.max(0, depth[0]),
    end = depth[1];
  // Keep the slab strictly on the air side even for a rounded gate height.
  const inner =
    sign > 0
      ? [sub(I(airInner[k][0]), gate)[1], sub(I(airInner[k][1]), gate)[0]]
      : [sub(gate, I(airInner[k][1]))[1], sub(gate, I(airInner[k][0]))[0]];
  const loRoom = Math.max(start, inner[0]),
    hiRoom = Math.min(end, inner[1]);
  if (!(loRoom < hiRoom)) return [];
  const cuts = [
    ...new Set([
      loRoom,
      hiRoom,
      ...[...shadows.flatMap((s) => [s.depth, s.end]), ...depthLimits].filter(
        (v) => v > loRoom && v < hiRoom,
      ),
    ]),
  ].sort((a, b) => a - b);
  const result = [];
  for (let i = 1; i < cuts.length; i++) {
    const lo = cuts[i - 1],
      hi = cuts[i],
      band = [lo, hi];
    function edge(p) {
      return add(mul(I(p.side), I(p.h)), mul(sub(I(p.side * p.m), slopes[p.j]), band));
    }
    const domain = transverse.map((j) => {
      const shear = mul(slopes[j], band);
      const a = sub(I(airInner[j][0]), shear)[1],
        b = sub(I(airInner[j][1]), shear)[0];
      return [
        Math.max(a, ...desired.filter((p) => p.j === j && p.side > 0).map((p) => edge(p)[1])),
        Math.min(b, ...desired.filter((p) => p.j === j && p.side < 0).map((p) => edge(p)[0])),
      ];
    });
    if (domain.some((q) => q[1] <= q[0])) continue;
    const masks = [];
    for (const shadow of shadows) {
      if (shadow.depth >= hi || shadow.end <= lo) continue;
      const rect = transverse.map((j, t) => [
        Math.max(domain[t][0], ...shadow.edges.filter((p) => p.j === j && p.side < 0).map((p) => edge(p)[0])),
        Math.min(domain[t][1], ...shadow.edges.filter((p) => p.j === j && p.side > 0).map((p) => edge(p)[1])),
      ]);
      if (rect.every(([l, h]) => h > l)) masks.push(rect);
    }
    const area = clearMoments(domain, masks).area;
    if (!(area[0] > 0)) continue;
    const footprint = airInner.map((v) => v.slice());
    footprint[k] = add(gate, mul(I(sign), band));
    for (const [t, j] of transverse.entries()) footprint[j] = add(domain[t], mul(slopes[j], band));
    result.push({
      k,
      sign,
      gate,
      transverse,
      domain,
      slopes,
      origin: 0,
      lo,
      hi,
      masks,
      footprint,
      metric: beam.metric,
      near: beam.airRange[0],
      floor: beam.floor,
      volume: mul(area, sub(I(hi), I(lo)))[0],
    });
  }
  return result;
}

const axes=[0,1,2], zero=I(0);
const sq=r=>{const a=[Math.max(0,r[0],-r[1]),Math.max(-r[0],r[1])];return mul(a,a);};
// Project any physical occluder back onto the continuous aperture. All
// surviving coordinates illuminate the full receiving family for every
// admitted depth and incident direction.
export function visibleMass(p, target, blocks, lo, hi, project, measured) {
  const { slopes, k, sign, gate, transverse, origin, domain } = p;
  const footprint = p.footprint.map((q) => q.slice());
  footprint[k] = add(gate, mul(I(sign), [lo, hi]));
  for (const [i, j] of transverse.entries())
    footprint[j] = add(domain[i], mul(slopes[j], sub([lo, hi], I(origin))));
  const depth = sub(I(hi), I(lo)),
    travel = sub([lo, hi], I(origin)),
    masks = [...p.masks];
  const from = axes.map((j) => (j === k ? [lo, hi] : domain[transverse.indexOf(j)])),
    to = project(p, target);
  const pull = (world, j) => sub(world, mul(slopes[j], travel));
  for (const b of blocks) {
    // Exclude a whole joining hull before transforming a stop into
    // source coordinates. Strict separation preserves all contacts.
    if (axes.some(j => (b[j][1] < footprint[j][0] && b[j][1] < target[j][0]) ||
                       (b[j][0] > footprint[j][1] && b[j][0] > target[j][1]))) continue;
    const mask = possibleFlightOrigins(footprint, target, b, transverse, {
      from,
      to,
      obstacle: project(p, b),
      pull,
    });
    if (mask && mask.every(([l, h]) => l < h)) masks.push(mask);
  }
  const m = measured ?? clearMoments(domain, masks);
  if (!(m.area[0] > 0)) return;
  const volume = mul(m.area, depth),
    middle = mul(I(0.5), add(I(lo), I(hi))),
    varDepth = div(sq(depth), I(12));
  const centre = axes.map(() => zero);
  centre[k] = add(gate, mul(I(sign), middle));
  let variance = varDepth;
  for (const [i, j] of transverse.entries()) {
    const u = div(m.first[i], m.area);
    centre[j] = add(u, mul(slopes[j], sub(middle, I(origin))));
    const base = sub(div(m.second[i], m.area), sq(u));
    variance = add(variance, add(base, mul(sq(slopes[j]), varDepth)));
  }
  const incoming = p.metric ? mul(I(p.metric), sub(middle, I(p.near))) : zero;
  const incomingMax = p.metric ? mul(I(p.metric), sub(I(hi), I(p.near))) : zero;
  return { volume, centre, variance, footprint, incoming, incomingMax, moments:m, varDepth, middle };
}

export function visibleVolumes(p, target, blocks, project) {
  if (p.metric) {
    const part = visibleMass(p, target, blocks, p.lo, p.hi, project);
    return part ? [part] : [];
  }
  // The same physical depth interval that creates an event also
  // certifies where this stop can participate. A stop touching just
  // the end cannot remove positive volume from the open interval.
  const cuts = [p.lo, p.hi], spans = [];
  for (const b of blocks) {
    const x = possibleFlightOrigin(p.footprint, target, b, p.k);
    if (!x) continue;
    const h = mul(I(p.sign), sub(x, p.gate));
    spans.push({b,h});
    for (const v of h) if (v > p.lo && v < p.hi) cuts.push(v);
  }
  const edge = [...new Set(cuts)].sort((a, b) => a - b);
  return edge.slice(1).flatMap((hi, i) => {
    const lo=edge[i], active=[];
    for(const {b,h} of spans) if(h[0]<hi && h[1]>lo) active.push(b);
    return visibleMass(p, target, active, lo, hi, project) ?? [];
  });
}
