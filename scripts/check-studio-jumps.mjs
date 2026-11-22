// Geometry selects candidate witnesses. The independent rational checker
// recomputes both one-sided limits, including all coincident support edges.
import { buildRoom } from '../src/room.js';
import { sceneGeometry, dot } from '../src/cpu-geometry.js';
import { compileSurfaceLight } from '../research/lighting/compile-surface-light.js';
import { loadCavityResponse } from './studio-response-file.mjs';
const [opts, file] = process.argv.slice(2),
  room = buildRoom(JSON.parse(opts)),
  pose = sceneGeometry(room);
const f = compileSurfaceLight(pose, undefined, loadCavityResponse(file, room));
const windows = [];
function edgeMid(edge, edges) {
  const [a, b, c] = edge,
    den = a * a + b * b;
  if (!den) return;
  const u = (-c * a) / den,
    v = (-c * b) / den;
  let lo = -Infinity,
    hi = Infinity;
  for (const line of [...edges, [1, 0, 1], [-1, 0, 1], [0, 1, 1], [0, -1, 1]]) {
    if (line === edge) continue;
    const [x, y, z] = line,
      s = a * y - b * x,
      d = x * u + y * v + z;
    if (!s) {
      if (d < -1e-12) return;
      continue;
    }
    if (s > 0) lo = Math.max(lo, -d / s);
    else hi = Math.min(hi, -d / s);
  }
  if (!(hi > lo && Number.isFinite(lo + hi))) return;
  const t = (lo + hi) / 2;
  return [u - b * t, v + a * t];
}
function limit(side, uv, p, dir) {
  let value = 0;
  for (const g of side.groups) {
    if (
      !g.edges.every(([a, b, c]) => {
        const z = a * uv[0] + b * uv[1] + c;
        return Math.abs(z) < 1e-12 * Math.hypot(a, b) ? a * dir[0] + b * dir[1] >= 0 : z >= 0;
      })
    )
      continue;
    const h = dot(g.n, p) - g.offset;
    if (h <= 0) continue;
    for (const t of g.terms) {
      const r = Math.hypot(...p.map((v, k) => v - t[k]));
      value +=
        h * t[4] * (t[7] ? ((2 * t[7]) / (Math.sqrt(4 * t[3] + r * r) + r)) ** 4 : 1 / (t[3] + r * r) ** 2);
    }
  }
  return value;
}
const axes = pose.shapes.map((s) =>
  [0, 1, 2].map((k) =>
    s.axes
      ? s.axes.reduce((z, a, i) => z + Math.abs(a[k]) * s.halfSize[i], 0)
      : Math.abs(s.axisU[k]) + Math.abs(s.axisV[k]),
  ),
);
for (const [i, s] of f.surfaces.entries()) {
  if (!s.n || !s.axesUV.every((d) => d.filter((x) => x !== 0).length === 1)) continue;
  const face = pose.shapes[i];
  for (const [j, side] of s.sides.entries()) {
    if (side.region.constant) continue;
    let best = null;
    for (const g of side.groups)
      for (const edge of g.edges) {
        const uv = edgeMid(edge, g.edges);
        if (!uv || Math.max(...uv.map(Math.abs)) >= 0.999999) continue;
        const p = s.center.map(
          (c, k) => c + uv.reduce((z, v, m) => z + (s.axesUV[m][k] ? v / s.axesUV[m][k] : 0), 0),
        );
        if (
          pose.shapes.some(
            (body, id) => id !== i && !p.some((v, k) => Math.abs(v - body.center[k]) - axes[id][k] > 1e-7),
          )
        )
          continue;
        if (side.cuts.some((c) => c.edges.every(([a, b, w]) => a * uv[0] + b * uv[1] + w >= -1e-8)))
          continue;
        const jump = Math.abs(
          limit(side, uv, p, edge) -
            limit(
              side,
              uv,
              p,
              edge.map((x) => -x),
            ),
        );
        if (jump > 1e-8 && (!best || jump > best.jump))
          best = { face: face.id, i, side: j, edge, uv, jump };
      }
    if (best) windows.push(best);
  }
}
const selected = windows
  .sort((a, b) => b.jump - a.jump)
  .slice(0, 4)
  .map((w) => ({
    ...w,
    chart: f.surfaces[w.i].axesUV,
    groups: f.surfaces[w.i].sides[w.side].groups,
    cuts: f.surfaces[w.i].sides[w.side].cuts.map((c) => c.edges),
  }));
console.log(JSON.stringify({ edits: JSON.parse(opts), shapes: pose.shapes, selected }));
