// Use the first visible lamp interval on the edges of a three-sheet corner
// to set the length scale of its receiving fields. The physical segment
// tests and the coupled modal equations still cover every incoming donor.
import { dot, sub, cross } from '../../../src/cpu-geometry.js';
import { edgeDomains, sourceDomain } from './wall-study/edge-domain.mjs';
import { silhouetteIntervals } from './wall-study/silhouette-events.mjs';

export function illuminatedCornerCharts(world, source, overlays = null) {
  const w = { ...world, room: { ...world.room, lightPosition: source } };
  const edges = edgeDomains(w, true),
    domain = sourceDomain(w),
    vertices = [];
  for (const edge of edges) {
    for (const end of [0, edge.length]) {
      const p = edge.origin.map((v, k) => v + end * edge.axis[k]);
      let vertex = vertices.find((v) => Math.hypot(...sub(p, v.p)) < 1e-8);
      if (!vertex) {
        vertex = { p, incident: [] };
        vertices.push(vertex);
      }
      vertex.incident.push({ edge, end });
    }
  }
  const seen = new Map(),
    corners = [];
  for (const { p, incident } of vertices) {
    if (incident.length !== 3) continue;
    const sides = new Map(incident.flatMap(({ edge }) => edge.ids.map((id, i) => [id, edge.signs[i]])));
    if (sides.size !== 3) continue;
    const directions = incident.map(({ edge }) => edge.axis);
    if (Math.abs(dot(directions[0], cross(directions[1], directions[2]))) < 1e-8) continue;
    let scale = Infinity;
    for (const { edge, end } of incident) {
      let section = seen.get(edge);
      if (!section) {
        const eye = edge.origin.map((v, k) => v + 1e-9 * (edge.normals[0][k] + edge.normals[1][k]));
        section = silhouetteIntervals(w, eye, edge.axis, edge.length, edge.ids, domain);
        seen.set(edge, section);
      }
      const { events, litAtStart } = section;
      if (events.length === 2) continue;
      const lit = end === 0 ? litAtStart : Boolean(Number(litAtStart) ^ (events.length - 2) % 2);
      if (lit) scale = Math.min(scale, end === 0 ? events[1] : end - events.at(-2));
    }
    if (!Number.isFinite(scale)) continue;
    for (const [owner, sign] of sides) {
      const face = w.faces[owner],
        d = sub(p, face.center);
      const uv = [dot(face.dualU, d), dot(face.dualV, d)];
      if (dot(face.normal, sub(source, p)) * sign > 0) corners.push({ owner, sign, uv, scale });
    }
  }
  return (c, parent) => {
    if (c.dead || c.axes || !c.bounds || c.uvQuad || c.polarSheet) return [c];
    const cuts = [c.bounds.slice(0, 2), c.bounds.slice(2)],
      face = w.faces[c.owner];
    for (const { owner, sign, uv, scale } of corners) {
      if (owner !== c.owner || sign !== c.sign) continue;
      const at = cuts.map(([a, b], k) =>
        Math.abs(uv[k] - a) < 1e-10 ? 1 : Math.abs(uv[k] - b) < 1e-10 ? -1 : 0,
      );
      if (at.includes(0)) continue;
      if (overlays) {
        const widths = [face.axisU, face.axisV].map((axis, k) => scale / Math.hypot(...axis));
        if (widths.some((v, k) => v >= (cuts[k][1] - cuts[k][0]) / 2)) continue;
        const bounds = widths.flatMap((width, k) => {
          const e = at[k] > 0 ? cuts[k][0] : cuts[k][1];
          return at[k] > 0 ? [e, e + width] : [e - width, e];
        });
        overlays.push({ ...c, degree: 0, bounds, cornerParent: parent });
        continue;
      }
      for (const [k, axis] of [face.axisU, face.axisV].entries()) {
        const width = scale / Math.hypot(...axis),
          [a, b] = cuts[k];
        if (width < (b - a) / 2) {
          const cut = uv[k] + at[k] * width;
          if (!cuts[k].some((x) => Math.abs(x - cut) < 1e-10)) cuts[k].push(cut);
        }
      }
    }
    if (cuts.every((e) => e.length === 2)) return [c];
    const [x, y] = cuts.map((e) => e.sort((a, b) => a - b));
    return x
      .slice(1)
      .flatMap((hi, i) => y.slice(1).map((top, j) => ({ ...c, bounds: [x[i], hi, y[j], top] })));
  };
}
