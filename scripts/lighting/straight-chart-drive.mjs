// Decode the ballistic part of a registered transfer between facing matte
// planes. The original terminal ordinal supplies a launch stratum. A matching
// plane endpoint and separation from delta interfaces identify a straight
// leg without a room intersection or a tetrahedral integral.
import { at, dot, sub, unit, frame, scale, span, firstHit } from '../../src/mixed/geometry.js';

function bounds(s) {
  if (s.vertices)
    return s.center.map((_, k) => [
      Math.min(...s.vertices.map((p) => p[k])),
      Math.max(...s.vertices.map((p) => p[k])),
    ]);
  if (s.radius) return s.center.map((x) => [x - s.radius, x + s.radius]);
  return;
}
function separated(p, d, end, box) {
  let a = 0,
    b = end;
  for (let k = 0; k < 3; k++) {
    const lo = box[k][0] - 1e-7,
      hi = box[k][1] + 1e-7;
    if (d[k] === 0) {
      if (p[k] < lo || p[k] > hi) return true;
      continue;
    }
    const l = (lo - p[k]) / d[k],
      h = (hi - p[k]) / d[k];
    a = Math.max(a, Math.min(l, h));
    b = Math.min(b, Math.max(l, h));
    if (a > b + 1e-8) return true;
  }
  return false;
}
function radical(i) {
  let sum = 0,
    weight = 0.5;
  while (i) {
    if (i & 1) sum += weight;
    weight *= 0.5;
    i >>>= 1;
  }
  return sum;
}
export function facingChartRegistration(base, target, side, samples, seed) {
  const g = base.g,
    normal = scale(target.n, side ? -1 : 1);
  const stats = {
    boundarySearches: 0,
    boundaryCandidates: 0,
    rows: 0,
    eligible: 0,
    baseOrdinals: 0,
    differentEndpoint: 0,
    volumeBoxTests: 0,
    interfaceBoxes: 0,
    interfaceDeclines: 0,
    media: 0,
    weights: 0,
  };
  const interfaces = g.shapes
    .filter((s) => ['mirror', 'thinGlass', 'dielectric'].includes(s.m.kind))
    .map((s) => ({ s, b: bounds(s) }));
  if (
    interfaces.some((i) => !i.b) ||
    samples % 2 ||
    !g.interfaces ||
    g.regions.filter((r) => !r.ball && !r.facets).length > 1
  )
    return;
  const solids = g.regions
    .filter((r) => r.ball || r.facets)
    .map((r) => r.center.map((v, k) => [v - r.half[k], v + r.half[k]]));
  const aims = [
    ...g.lamps,
    ...g.shapes.filter((s) => s.region && (s.radius || s === s.region.facets?.[0])),
  ].map((s) => ({
    center: s.region?.center ?? s.center,
    r:
      s.radius ??
      (s.region
        ? Math.hypot(...s.region.half)
        : Math.max(...s.vertices.map((v) => Math.hypot(...sub(v, s.center))))),
  }));
  const caustics = [];
  for (const l of g.lamps)
    for (const b of g.shapes.filter((s) => s.radius)) {
      const axis = unit(sub(b.center, l.center));
      const hit = firstHit(g, at(b.center, axis, b.radius + 1e-7), axis);
      stats.boundarySearches++;
      stats.boundaryCandidates += g.shapes.length;
      if (hit?.shape.m.kind === 'diffuse')
        caustics.push({ center: hit.point, r: b.radius * 0.6, owner: hit.shape });
    }
  const samplesBase = samples / 2,
    seq = Array.from({ length: samplesBase }, (_, i) => [Math.sqrt((i + 0.5) / samplesBase), radical(i)]);
  return {
    stats,
    row(index) {
      const r = base.rows[index];
      if (
        !r.s?.vertices ||
        r.s.profile ||
        r.s.m.kind !== 'diffuse' ||
        r.s.contacts?.length ||
        dot(r.n, normal) > -0.999999 ||
        r.s === target
      )
        return;
      stats.rows++;
      // Reject any configuration where the registrar might add its grazing
      // component. No refracted proposal exists if the first aimed segment
      // misses every dielectric. In particular this needs no inverse solve.
      if (
        g.shapes.some(
          (s) =>
            s !== r.s &&
            s.vertices &&
            s.m.kind === 'diffuse' &&
            Math.abs(dot(s.n, r.n)) >= 0.99999 &&
            dot(r.n, sub(s.center, r.p)) > 1e-8 &&
            dot(r.n, sub(s.center, r.p)) <= 0.035 * Math.min(...s.max.map((v, k) => v - s.min[k])),
        )
      )
        return;
      for (const l of g.lamps) {
        const delta = sub(l.center, r.p),
          d = unit(delta),
          len = Math.hypot(...delta);
        if (interfaces.some(({ s, b }) => s.m.kind === 'dielectric' && !separated(r.p, d, len, b))) return;
      }
      const caps = [];
      for (const aim of [...aims, ...caustics]) {
        if (aim.owner === r.s) continue;
        const delta = sub(aim.center, r.p),
          dist = Math.hypot(...delta);
        if (dist <= aim.r * (aim.owner ? 1.05 : 1.002)) continue;
        const cos = Math.sqrt(1 - (aim.r / dist) ** 2);
        caps.push({ axis: scale(delta, 1 / dist), cos, pdf: 1 / (2 * Math.PI * (1 - cos)) });
      }
      if (!caps.length) return;
      // Preserve the registrar's cumulative rounding of proposal counts.
      let cumulative = 0.5,
        total = samplesBase;
      for (const cap of caps) {
        cumulative += 0.5 / caps.length;
        const allocated = Math.round(samples * cumulative);
        cap.mass = (allocated - total) / samples;
        total = allocated;
      }
      const [u, v] = frame(r.n),
        state =
          (Math.imul((seed + Math.imul(65537, r.seedIndex ?? index)) >>> 0, 1664525) + 1013904223) >>> 0,
        phase = (state + 0.5) / 4294967296;
      stats.eligible++;
      return (ordinal, p) => {
        if (ordinal >= samplesBase) return;
        stats.baseOrdinals++;
        const [cos, a] = seq[ordinal],
          phi = 2 * Math.PI * ((a + phase) % 1),
          sin = Math.sqrt(Math.max(0, 1 - cos * cos));
        const d = at(at(scale(r.n, cos), u, sin * Math.cos(phi)), v, sin * Math.sin(phi));
        const end = dot(sub(target.center, r.p), target.n) / dot(d, target.n);
        const q = at(r.p, d, end);
        if (!(end > 1e-8) || q.some((x, k) => x !== p[k])) {
          stats.differentEndpoint++;
          return;
        }
        for (const { b } of interfaces) {
          stats.interfaceBoxes++;
          if (!separated(r.p, d, end, b)) {
            stats.interfaceDeclines++;
            return;
          }
        }
        for (const b of solids) {
          stats.volumeBoxTests++;
          if (!separated(r.p, d, end, b)) return;
        }
        const cosine = dot(r.n, d) / Math.PI;
        let pdf = 0.5 * cosine;
        for (const cap of caps) if (dot(cap.axis, d) >= cap.cos) pdf += cap.mass * cap.pdf;
        const w = scale(r.s.rho, cosine / (samples * pdf));
        for (const region of g.regions) {
          // A segment certified outside every dielectric cannot cross one
          // of its displaced solids. The remaining box is homogeneous.
          if (region.ball || region.facets) continue;
          if (region.displacedBy?.some((s) => !s.ball && !s.facets)) return;
          const chord = span(region, r.p, d, end);
          if (chord) for (let k = 0; k < 3; k++) w[k] *= Math.exp(-region.sigma[k] * (chord[1] - chord[0]));
          stats.media++;
        }
        stats.weights++;
        return { w, radius: w.map((x) => 64 * Number.EPSILON * Math.abs(x) + 1e-300) };
      };
    },
  };
}
