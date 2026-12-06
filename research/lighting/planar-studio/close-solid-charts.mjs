// The apparent extent of a close flat face changes over its clearance from a
// receiving sheet. Resolve both sides of the projected fillet without masking
// light or changing the first-hit kernel.
import { cross, dot, sub, unit } from '../../../src/cpu-geometry.js';
import { clipHalfPlane, materialCells } from './contact-charts.mjs';
const square = (b) => [
  [b[0], b[2]],
  [b[1], b[2]],
  [b[1], b[3]],
  [b[0], b[3]],
];
function doubleArea(v) {
  return v.reduce((s, p, i) => {
    const a = v[(i + 1) % v.length];
    return s + (p[0] - v[0][0]) * (a[1] - v[0][1]) - (p[1] - v[0][1]) * (a[0] - v[0][0]);
  }, 0);
}
export function splitConvexFootprint(poly, planes) {
  let inside = poly;
  const pieces = [];
  for (const plane of planes) {
    const d = inside.map((v) => plane[0] * v[0] + plane[1] * v[1] + plane[2]);
    const hi = Math.max(...d),
      lo = Math.min(...d);
    if (hi <= 1e-11) return [poly];
    if (lo >= -1e-11) continue;
    const out = clipHalfPlane(inside, d, -1),
      next = clipHalfPlane(inside, d, 1);
    if (out.length < 3 || next.length < 3 || doubleArea(next) < 1e-9 * doubleArea(poly)) return [poly];
    if (doubleArea(out) < 1e-9 * doubleArea(poly)) continue;
    pieces.push(out);
    inside = next;
  }
  return [...pieces, inside];
}
export function closeSolidCharts(w, packet) {
  const rings = w.faces.map((f, owner) => {
    const result = [[], []];
    for (const s of w.shapes) {
      if (!s.axes) continue;
      const axial = s.axes.findIndex((a) => Math.abs(dot(f.normal, a)) > 1 - 64 * Number.EPSILON);
      if (axial < 0) continue;
      const tangents = [0, 1, 2].filter((j) => j !== axial);
      const widths = tangents.map((j) => s.halfSize[j] - s.radius);
      const signed = dot(f.normal, sub(s.center, f.center));
      const gap = Math.abs(signed) - s.halfSize[axial];
      if (!(gap > 0 && gap < Math.min(...widths))) continue;
      const normal = unit(cross(f.axisU, f.axisV)),
        first = unit(s.axes[tangents[0]]),
        second = unit(cross(normal, first));
      for (const inset of [s.radius + 2 * gap, s.radius, 0]) {
        const planes = [first, second].flatMap((a, j) =>
          [-1, 1].map((sg) => [
            sg * dot(a, f.axisU),
            sg * dot(a, f.axisV),
            widths[j] + inset + sg * dot(a, sub(f.center, s.center)),
          ]),
        );
        result[Number(signed < 0)].push(planes);
      }
    }
    return result;
  });
  let splits = 0;
  const charts = packet.charts.flatMap((c) => {
    if (c.dead || c.axes || c.polarSheet) return [c];
    let polys = [c.uvQuad ?? square(c.bounds)];
    for (const planes of rings[c.owner][Number(c.sign < 0)])
      polys = polys.flatMap((poly) => splitConvexFootprint(poly, planes));
    if (polys.length === 1) return [c];
    splits += polys.length - 1;
    return polys.flatMap((poly) => materialCells(c, poly));
  });
  return { charts, splits };
}
