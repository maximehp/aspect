// Finite parallel donors hide a rapidly varying part of the incident hemisphere.
// Grade the facing surface over physical gap distances on both sides of each rim.
import { dot, sub } from '../../../src/cpu-geometry.js';
export function gapElements(w, packet) {
  const footprints = w.faces.map((f, i) =>
    w.faces.flatMap((g, j) => {
      if (i === j || Math.abs(dot(f.normal, g.normal)) < 1 - 1e-12) return [];
      const d = sub(g.center, f.center),
        h = dot(f.normal, d),
        gap = Math.abs(h);
      if (
        gap < 1e-9 ||
        gap > 0.22 * Math.min(...[f.axisU, f.axisV, g.axisU, g.axisV].map((v) => Math.hypot(...v)))
      )
        return [];
      const projected = [f.dualU, f.dualV].map((a) => [dot(a, g.axisU), dot(a, g.axisV)]);
      if (projected.some((v) => Math.min(...v.map(Math.abs)) > 1e-12)) return [];
      const box = projected.map((v, k) => {
        const a = k ? f.dualV : f.dualU,
          x = dot(a, d),
          r = v.reduce((s, y) => s + Math.abs(y), 0);
        return [x - r, x + r];
      });
      return [
        { box, distances: [f.dualU, f.dualV].map((v) => gap * Math.hypot(...v)), sign: Math.sign(h) },
      ];
    }),
  );
  const charts = [];
  for (const c of packet.charts) {
    if (c.axes || c.dead || c.uvQuad) {
      charts.push(c);
      continue;
    }
    const cuts = [
      [c.bounds[0], c.bounds[1]],
      [c.bounds[2], c.bounds[3]],
    ];
    for (const { box, distances, sign } of footprints[c.owner]) {
      if (sign !== c.sign) continue;
      if (box.some(([a, b], k) => cuts[k][1] < a - 4 * distances[k] || cuts[k][0] > b + 4 * distances[k]))
        continue;
      for (let k = 0; k < 2; k++)
        for (const rim of box[k])
          for (const scale of [-4, -1, 0, 1, 4]) {
            const x = rim + scale * distances[k];
            if (x > cuts[k][0] + 1e-10 && x < cuts[k][1] - 1e-10) cuts[k].push(x);
          }
    }
    const [u, v] = cuts.map((values) =>
      values.sort((a, b) => a - b).filter((x, i, a) => i === 0 || x - a[i - 1] > 1e-10),
    );
    for (let i = 1; i < u.length; i++)
      for (let j = 1; j < v.length; j++) charts.push({ ...c, bounds: [u[i - 1], u[i], v[j - 1], v[j]] });
  }
  return { ...packet, charts };
}
