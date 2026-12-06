// An escaped pencil sees one nearest exterior sheet. For a translated
// finite rectangle its depth and the four edge tests are affine in travel.
import { dot, sub, firstHit, eps } from '../../src/mixed/geometry.js';
function upper(a, x) {
  let lo = 0,
    hi = a.length;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (a[mid] <= x) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}
function compile(record, nom, id, axis, reach, work) {
  const start = performance.now(),
    e = record.escape,
    body = nom.g.shapes[id],
    stationary = { shapes: nom.exterior.shapes.filter((s) => s.index !== id) },
    events = [],
    guards = [],
    states = new Float64Array(e.length / 3);
  for (let at = 0; at < e.length; at += 9) {
    const p = e.subarray(at, at + 3),
      d = e.subarray(at + 3, at + 6),
      w = e.subarray(at + 6, at + 9);
    const fixed = firstHit(stationary, p, d),
      light = fixed && !fixed.side ? fixed.shape.le : [0, 0, 0];
    work.stationaryShapeTests += stationary.shapes.length;
    const fixedRGB = light.map((v, k) => v * w[k]);
    states.set(fixedRGB, at / 3);
    const den = dot(body.n, d);
    if (Math.abs(den) < 1e-13) continue;
    if (Math.abs(den) < 1e-6) {
      guards.push([-reach, reach]);
      continue;
    }
    const a = dot(body.n, sub(body.center, p)) / den,
      b = body.n[axis] / den,
      scale =
        1 +
        Math.abs(a) +
        reach * (1 + Math.abs(b)) +
        Math.max(...body.center.map(Math.abs), ...p.map(Math.abs));
    const margin = (128 * Number.EPSILON * scale) / Math.abs(den) + 1e-9;
    let lo = -Infinity,
      hi = Infinity,
      uncertain = false;
    function cut(height, slope) {
      if (slope === 0) {
        if (Math.abs(height) <= margin) uncertain = true;
        if (height < 0) lo = Infinity;
        return;
      }
      const edge = -height / slope,
        collar = margin / Math.abs(slope);
      if (slope > 0) lo = Math.max(lo, edge);
      else hi = Math.min(hi, edge);
      if (edge + collar >= -reach && edge - collar <= reach) guards.push([edge - collar, edge + collar]);
    }
    cut(a - eps, b);
    if (fixed) cut(fixed.t - a, -b);
    for (const [j, n] of body.sides.entries()) {
      cut(dot(n, sub(p, body.vertices[j])) + a * dot(n, d) + 1e-12, b * dot(n, d) - n[axis]);
    }
    if (uncertain) guards.push([-reach, reach]);
    lo = Math.max(lo, -reach);
    hi = Math.min(hi, reach);
    if (!(lo <= hi)) continue;
    events.push([lo, at / 3, body.le.map((v, k) => (den < 0 ? v * w[k] : 0))], [hi, at / 3, fixedRGB]);
    guards.push([lo, lo], [hi, hi]);
  }
  events.sort((a, b) => a[0] - b[0]);
  const stops = new Float64Array(events.length),
    sum = new Float64Array(3 * (events.length + 1));
  function gather(at) {
    // Re-sum the positive terms at construction, preserving exact darkness
    // even if a bright foreground sheet masks every stationary emitter.
    for (let j = 0; j < states.length; j++) sum[at + (j % 3)] += states[j];
    work.setupAdds += states.length;
  }
  gather(0);
  for (const [i, [edge, at, rgb]] of events.entries()) {
    stops[i] = edge;
    states.set(rgb, at);
    gather(3 * i + 3);
  }
  guards.sort((a, b) => a[0] - b[0]);
  const intervals = [];
  for (const [a, b] of guards) {
    if (intervals.length && a <= intervals.at(-1))
      intervals[intervals.length - 1] = Math.max(intervals.at(-1), b);
    else intervals.push(a, b);
  }
  const collar = Float64Array.from(intervals);
  work.setupMs += performance.now() - start;
  work.rays += e.length / 9;
  work.bytes += sum.byteLength + stops.byteLength + collar.byteLength;
  return { stops, sum, collar };
}
export function escapeTravel(nom, field) {
  const id = field.certificate.moved,
    body = nom.g.shapes[id],
    live = field.g.shapes[id];
  if (!body || !live || field.certificate.colors.length || !body.sides || !live.sides) return;
  const offset = sub(live.center, body.center),
    axis = offset.findIndex((x) => x !== 0);
  if (
    axis < 0 ||
    offset.some((x, k) => x !== 0 && k !== axis) ||
    body.n.some((x, k) => x !== live.n[k]) ||
    body.sides.some((v, j) => v.some((x, k) => x !== live.sides[j][k])) ||
    body.vertices.some((p, j) => p.some((v, k) => Math.abs(live.vertices[j][k] - v - offset[k]) > 1e-11))
  )
    return;
  const reach = Math.hypot(...sub(field.certificate.box.high, field.certificate.box.low));
  if (Math.abs(offset[axis]) >= reach) return;
  return {
    key: id + '/' + axis,
    t: offset[axis],
    build: () => {
      const rows = new WeakMap();
      return (row, t, work) => {
        if (!row.escape.length) return [0, 0, 0];
        if (!rows.has(row)) rows.set(row, compile(row, nom, id, axis, reach, work));
        const { stops, sum, collar } = rows.get(row);
        work.lookups++;
        const j = upper(collar, t);
        if (j % 2 || (j && collar[j - 1] === t)) {
          work.fallbackRows++;
          return;
        }
        const i = 3 * upper(stops, t);
        return sum.subarray(i, i + 3);
      };
    },
  };
}
export const escapeWork = () => ({
  rays: 0,
  stationaryShapeTests: 0,
  bytes: 0,
  lookups: 0,
  fallbackRows: 0,
  setupMs: 0,
  setupAdds: 0,
});
