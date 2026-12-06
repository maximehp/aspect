// Across a right-angle joint, a lit strip of width h on one sheet changes the
// other's irradiance over distance h. Grade both directions of the finite joint.
import { dot, sub } from '../../../src/cpu-geometry.js';
import { edgeDomains, sourceDomain } from './wall-study/edge-domain.mjs';
import { silhouetteIntervals } from './wall-study/silhouette-events.mjs';

function split(c, axis, cuts) {
  const k = 2 * axis,
    lo = c.bounds[k],
    hi = c.bounds[k + 1];
  const ends = [
    lo,
    ...cuts
      .filter((x) => x > lo + 1e-10 && x < hi - 1e-10)
      .sort((a, b) => a - b)
      .filter((x, i, a) => i === 0 || x - a[i - 1] > 1e-10),
    hi,
  ];
  return ends.slice(1).map((x, i) => {
    const bounds = c.bounds.slice();
    bounds.splice(k, 2, ends[i], x);
    return { ...c, bounds };
  });
}

export function litEdgeElements(w, packet) {
  let charts = packet.charts;
  const domain = sourceDomain(w);
  for (const edge of edgeDomains(w)) {
    const origin = edge.origin.map((x, i) => x + 1e-9 * (edge.normals[0][i] + edge.normals[1][i]));
    const section = silhouetteIntervals(w, origin, edge.axis, edge.length, edge.ids, domain);
    if (section.events.length <= 2) continue;
    const intervals = [];
    for (let j = 1; j < section.events.length; j++) {
      if (Boolean(j % 2 === 1) !== section.litAtStart) continue;
      const a = section.events[j - 1],
        b = section.events[j];
      const center = origin.map((x, i) => x + ((a + b) / 2) * edge.axis[i]);
      const widths = edge.tangent.map(
        (t, k) => silhouetteIntervals(w, center, t, edge.depth[k], edge.ids, domain).events[1],
      );
      const h = Math.min(b - a, ...widths, edge.H);
      if (h > 1e-8) intervals.push({ a, b, h });
    }
    if (!intervals.length) continue;
    for (let k = 0; k < 2; k++) {
      const owner = edge.ids[k],
        face = w.faces[owner],
        dual = [face.dualU, face.dualV];
      const q = dual.map((v) => dot(v, sub(edge.origin, face.center)));
      const d = dual.map((v) => dot(v, edge.axis)),
        t = dual.map((v) => dot(v, edge.tangent[k]));
      const u = Math.abs(d[0]) > Math.abs(d[1]) ? 0 : 1,
        v = 1 - u;
      if (Math.abs(d[v]) + Math.abs(t[u]) > 1e-10) continue;
      const depth = (c) => ((c.bounds[2 * v] + c.bounds[2 * v + 1]) / 2 - q[v]) / t[v];
      const tangential = (x) => q[u] + x * d[u],
        inward = (x) => q[v] + x * t[v];
      const span = intervals
        .flatMap(({ a, b, h }) => [a - h, a, a + h / 3, b - h / 3, b, b + h])
        .filter((x) => x >= 0 && x <= edge.length);
      charts = charts.flatMap((c) => {
        if (c.axes || c.owner !== owner || c.sign !== edge.signs[k] || c.uvQuad || c.dead) return [c];
        return split(c, v, [inward(edge.H)]).flatMap((band) => {
          if (depth(band) > edge.H + 1e-9) return [band];
          return split(band, u, span.map(tangential)).flatMap((cell) => {
            const x = ((cell.bounds[2 * u] + cell.bounds[2 * u + 1]) / 2 - q[u]) / d[u];
            const cuts = intervals
              .filter((z) => x >= z.a - z.h && x <= z.b + z.h)
              .flatMap(({ h }) => [h / 4, h, 3 * h])
              .filter((y) => y < edge.H);
            return split(cell, v, cuts.map(inward));
          });
        });
      });
    }
  }
  return { ...packet, charts };
}
