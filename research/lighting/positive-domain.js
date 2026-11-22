// A lit open source neighborhood can certify strict positive return on a
// complete regular sheet interior. Use separating planes for the entire cone
// of open segments. No brightness value is attached to any witness.
import { dot, cross, primitive, plane } from '../../src/projective-geometry.js';
import { planeExtrema } from '../../src/shape-support.js';
const sign = (x) => (x < 0n ? -1 : x > 0n ? 1 : 0);
const difference = (p, q) => p.slice(0, 3).map((x, k) => x * q[3] - q[k] * p[3]);
const oriented = (l, v) => (dot(l, v) >= 0n ? l : l.map((x) => -x));
export function entireSheetFrom(geometry, witness, side, target) {
  const receiver = geometry[target],
    w = witness.q,
    vertices = receiver.vertices;
  if (!vertices || target === witness.i) return null;
  const receiving = sign(dot(receiver.sheet.support, w));
  if (!receiving) return null;
  const facing = vertices.map((p) => sign(dot(witness.normal, p)) * (side ? -1 : 1));
  if (Math.min(...facing) < 0 || Math.max(...facing) <= 0) return null;
  const planes = [oriented(receiver.sheet.support, w)];
  vertices.forEach((p, k) => {
    const v = vertices[(k + 1) % 4],
      inner = vertices[(k + 2) % 4];
    planes.push(oriented(plane(cross(difference(p, w), difference(v, w)), w), inner));
  });
  const points = [w, ...vertices];
  for (const g of geometry) {
    if (g.owner === target || g.owner === witness.i) continue;
    const separated = planes.some((l) => {
      if (g.sheet) return g.vertices.every((p) => dot(l, p) <= 0n);
      return planeExtrema(g.support, l)[1] <= 0;
    });
    if (separated) continue;
    // Also try the blocker's own supporting half-spaces. Strictly outside
    // at the eye or in the relative interior of the receiving chart suffices.
    if (g.sheet) {
      if (
        [g.sheet.support, g.sheet.support.map((x) => -x), ...g.sheet.sides].some((l) => {
          const h = points.map((p) => dot(l, p));
          return h.every((x) => x <= 0n) && h.some((x) => x < 0n);
        })
      )
        continue;
    }
    return null;
  }
  return receiving > 0 ? 'front' : 'back';
}
