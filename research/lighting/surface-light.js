// Offline evaluation of the compiled whole-room comparison.
import { dot, sub } from '../../src/cpu-geometry.js';
import { obstructed } from '../../src/optical-incidence.js';

import { cavityLight } from './cavity-response.js';
function contains(edges, u, v) {
  for (const e of edges) if (e[0] * u + e[1] * v + e[2] < 0) return false;
  return true;
}
export function surfaceLight(field, i, p, n, mode = 'total', account) {
  const s = field.surfaces[i],
    side = s.n && dot(s.n, n) < 0 ? 1 : 0,
    trace = s.sides[side];
  const rel = sub(p, s.center);
  const u = s.axesUV ? dot(rel, s.axesUV[0]) : 0,
    v = s.axesUV ? dot(rel, s.axesUV[1]) : 0;
  let region = trace.region;
  for (const cut of trace.cuts)
    if (contains(cut.edges, u, v)) {
      region = cut.region;
      break;
    }
  const { constant, upper, lamp } = region;
  if (mode === 'upper') return { color: constant ?? upper, settled: !!constant };
  if (constant && mode === 'total') return { color: constant, settled: true };
  const rgb = [0, 0, 0],
    needDirect = mode !== 'indirect';
  if (needDirect || constant) {
    for (const term of s.emission) {
      const g = rel[0] ** term.powers[0] * rel[1] ** term.powers[1] * rel[2] ** term.powers[2];
      for (let k = 0; k < 3; k++) rgb[k] += g * term.rgb[k];
    }
    if (lamp && field.lampOn) {
      const d = sub(field.lamp, p),
        height = dot(d, n);
      if (
        height > 0 &&
        (!trace.lit || trace.lit.some((edges) => contains(edges, u, v))) &&
        (!trace.shadow.groups.length || !obstructed(trace.shadow, p, i))
      ) {
        const f = height / dot(d, d) ** 1.5;
        for (let k = 0; k < 3; k++) rgb[k] += f * s.color[k] * field.lampRGB[k];
      }
    }
  }
  if (mode === 'direct') return { color: rgb, settled: !!constant };
  if (constant) return { color: constant.map((x, k) => x - rgb[k]), settled: true };
  for (const group of trace.groups) {
    if (!contains(group.edges, u, v)) continue;
    const h = dot(group.n, p) - group.offset;
    if (h <= 0) continue;
    const before = account && rgb.slice();
    for (const t of group.terms) {
      const x = p[0] - t[0],
        y = p[1] - t[1],
        z = p[2] - t[2],
        d = t[3] + x * x + y * y + z * z;
      const gain = t[7]
        ? h * ((2 * t[7]) / (Math.sqrt(d + 3 * t[3]) + Math.hypot(x, y, z))) ** 4
        : h / (d * d);
      rgb[0] += gain * t[4];
      rgb[1] += gain * t[5];
      rgb[2] += gain * t[6];
    }
    if (account)
      account(
        group.sourceOwner,
        rgb.map((x, k) => x - before[k]),
      );
  }
  const node = 2 * i + side;
  if (field.cavity && (node === field.cavity.paperNode || node === field.cavity.wallNode)) {
    const add = cavityLight(field.cavity, node, p, u, v);
    for (let k = 0; k < 3; k++) rgb[k] += add[k];
    if (account)
      account((node === field.cavity.paperNode ? field.cavity.wallNode : field.cavity.paperNode) >> 1, add);
  }
  return { color: rgb, settled: false };
}
