// A closed source-free cavity is a complete homogeneous transport problem.
// Find its physical boundary before inspecting any registered directions.
import { enclosedPoint } from './glazed-enclosures.js';
export function closedEquation() {
  return { source: [0, 0, 0], indices: new Uint32Array(), weights: new Float64Array(), closed: true };
}
function panels(g, vertices) {
  return g.shapes.flatMap((s) => {
    if (
      s.le ||
      !s.vertices ||
      !['diffuse', 'glossy'].includes(s.m.kind) ||
      !(s.m.kind === 'diffuse' ? s.m.color : s.m.reflectance).every((v) => v >= 0 && v < 1)
    )
      return [];
    const v = vertices(s),
      lo = v[0].map((_, k) => Math.min(...v.map((p) => p[k]))),
      hi = v[0].map((_, k) => Math.max(...v.map((p) => p[k])));
    const axis = lo.findIndex((a, k) => a === hi[k]);
    if (
      axis < 0 ||
      v.length !== 4 ||
      new Set(v.map((p) => p.join(','))).size !== 4 ||
      !v.every((p) => p.every((x, k) => x === lo[k] || x === hi[k]))
    )
      return [];
    return [{ lo, hi, axis }];
  });
}
function closed(box, faces) {
  for (let k = 0; k < 3; k++)
    for (const depth of [box.lo[k], box.hi[k]]) {
      const a = (k + 1) % 3,
        b = (k + 2) % 3;
      const spans = faces.filter(
        (s) =>
          s.axis === k &&
          s.lo[k] === depth &&
          s.hi[a] > box.lo[a] &&
          s.lo[a] < box.hi[a] &&
          s.hi[b] > box.lo[b] &&
          s.lo[b] < box.hi[b],
      );
      const cuts = [
        box.lo[a],
        box.hi[a],
        ...spans.flatMap((s) => [s.lo[a], s.hi[a]]).filter((x) => x > box.lo[a] && x < box.hi[a]),
      ].sort((l, h) => l - h);
      for (let j = 1; j < cuts.length; j++) {
        if (cuts[j] === cuts[j - 1]) continue;
        let end = box.lo[b];
        for (const s of spans
          .filter((s) => s.lo[a] <= cuts[j - 1] && s.hi[a] >= cuts[j])
          .sort((u, v) => u.lo[b] - v.lo[b])) {
          if (s.lo[b] > end) break;
          end = Math.max(end, s.hi[b]);
        }
        if (end < box.hi[b]) return false;
      }
    }
  return true;
}
export function opaqueEnclosures(g) {
  const authored = panels(g, (s) => s.enclosureVertices ?? s.vertices),
    physical = panels(g, (s) => s.vertices),
    packed = panels(g, (s) => s.vertices.map((p) => p.map(Math.fround))),
    found = new Map();
  for (const a of authored)
    for (const b of authored) {
      const k = a.axis;
      if (
        k !== b.axis ||
        a.lo[k] >= b.lo[k] ||
        a.lo.some((x, j) => j !== k && (x < b.lo[j] || a.hi[j] > b.hi[j]))
      )
        continue;
      const lo = a.lo.slice(),
        hi = a.hi.slice();
      hi[k] = b.lo[k];
      const box = { lo, hi },
        gpu = { lo: lo.map(Math.fround), hi: hi.map(Math.fround) },
        id = [...lo, ...hi].join(',');
      if (found.has(id) || !closed(box, authored) || !closed(box, physical) || !closed(gpu, packed)) continue;
      // Every supported source is a finite planar emitter. Reject emissive
      // inputs touching this closed set in either geometry representation.
      const outside = (s) =>
        s.vertices &&
        lo.some(
          (v, j) =>
            s.vertices.every((p) => p[j] < v && Math.fround(p[j]) < gpu.lo[j]) ||
            s.vertices.every((p) => p[j] > hi[j] && Math.fround(p[j]) > gpu.hi[j]),
        );
      if (!g.shapes.filter((s) => s.le).every(outside)) continue;
      // A coincident transmitting face can win the renderer's first-hit tie.
      // Require an unambiguous opaque owner on the open interior of each face.
      const coincident = g.shapes.some(
        (s) =>
          s.vertices &&
          ['dielectric', 'thinGlass'].includes(s.m.kind) &&
          [false, true].some((pack) => {
            const v = pack ? s.vertices.map((p) => p.map(Math.fround)) : s.vertices,
              b = pack ? gpu : box;
            return b.lo.some(
              (x, k) =>
                [x, b.hi[k]].some((depth) => v.every((p) => p[k] === depth)) &&
                b.lo.every(
                  (z, j) =>
                    j === k ||
                    (Math.max(...v.map((p) => p[j])) > z && Math.min(...v.map((p) => p[j])) < b.hi[j]),
                ),
            );
          }),
      );
      if (coincident) continue;
      found.set(id, box);
    }
  return [...found.values()];
}
export function closedSide(boxes, p, n, s) {
  return boxes.findIndex((b) => enclosedPoint(b, p, n, s));
}

// At a boundary the sign of each incident velocity component selects the
// open interior. This also distinguishes a ray entering at a box corner.
export function closedRay(boxes, p, d) {
  return boxes.some(({ lo, hi }) =>
    p.every((v, k) => (v > lo[k] || (v === lo[k] && d[k] > 0)) && (v < hi[k] || (v === hi[k] && d[k] < 0))),
  );
}
export function bindClosedReads(field, boxes) {
  if (!boxes.length) return;
  field.closedDomains = boxes;
  const { surface, radiance, ray } = field;
  field.surface = (s, p, side, wo) =>
    closedSide(
      boxes,
      p,
      s.n?.map((x) => (side ? -x : x)),
      s,
    ) >= 0
      ? [0, 0, 0]
      : surface(s, p, side, wo);
  field.radiance = (p, d) => (closedRay(boxes, p, d) ? [0, 0, 0] : radiance(p, d));
  field.ray = (p, d, ...rest) => (closedRay(boxes, p, d) ? [0, 0, 0] : ray(p, d, ...rest));
}
