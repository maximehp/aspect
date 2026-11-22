// Receiver domain from which a complete convex source aperture is visible.
// The possible shadow of B is B + cone(B-Q). Facets away from B's own
// supporting planes touch an edge on one body and a vertex on the other.
import { dot, cross, sub, unit } from '../../src/cpu-geometry.js';
import { at } from '../../src/angular-aperture.js';
import { square, split, partitionReceiver } from './aperture-partition.js';
export function blockersFor(shapes) {
  return shapes.map((s) => {
    const verts = s.axes
      ? Array.from({ length: 8 }, (_, j) =>
          s.axes.reduce(
            (p, a, k) => p.map((v, l) => v + ((j >> k) & 1 ? 1 : -1) * s.halfSize[k] * a[l]),
            s.center,
          ),
        )
      : square.map(([u, v]) => at(s, u, v));
    const edges = s.axes
      ? verts.flatMap((p, i) => [1, 2, 4].flatMap((bit) => (i & bit ? [] : [[p, verts[i | bit]]])))
      : verts.map((p, i) => [p, verts[(i + 1) % 4]]);
    const n = s.axes ?? [unit(cross(s.axisU, s.axisV))];
    const axes = s.axes ?? [n[0], unit(cross(n[0], s.axisU)), unit(cross(n[0], s.axisV))];
    const slabs = axes.map((axis) => {
      const v = verts.map((p) => dot(axis, p));
      return { axis, lo: Math.min(...v), hi: Math.max(...v) };
    });
    return { verts, edges, n, slabs };
  });
}
function mask(receiver, start, rv, Q, B) {
  // Separating slabs also handle shared supporting planes at an endpoint.
  if (
    B.slabs.some(({ axis, lo, hi }) => {
      const a = rv.map((p) => dot(axis, p)),
        b = Q.map((p) => dot(axis, p));
      return (
        (Math.min(...a, ...b) >= hi && (Math.min(...a) > hi || Math.min(...b) > hi)) ||
        (Math.max(...a, ...b) <= lo && (Math.max(...a) < lo || Math.max(...b) < lo))
      );
    })
  )
    return null;
  let poly = start;
  function support(n) {
    if (poly.length < 3) return;
    const len = Math.hypot(...n);
    if (!len) return;
    const axis = n.map((x) => x / len),
      values = B.verts.map((p) => dot(axis, p));
    const lo = Math.min(...values),
      hi = Math.max(...values),
      q = Q.map((p) => dot(axis, p));
    // A support is admitted only if every recession direction points inward.
    const err = 128 * Number.EPSILON * (1 + Math.max(Math.abs(lo), Math.abs(hi), ...q.map(Math.abs)));
    for (const sign of [1, -1]) {
      const bound = sign === 1 ? lo : -hi,
        limit = sign === 1 ? Math.max(...q) : -Math.min(...q);
      // Discard a plane with any outward recession direction.
      if (limit > bound) continue;
      const u = sign * dot(axis, receiver.axisU),
        v = sign * dot(axis, receiver.axisV),
        c = sign * dot(axis, receiver.center) - bound + err;
      poly = split(poly, u, v, c, 0, false)[0];
    }
  }
  for (const n of B.n) support(n);
  for (const [a, b] of B.edges) for (const q of Q) support(cross(sub(b, a), sub(q, a)));
  for (let i = 0; i < Q.length; i++)
    for (const b of B.verts) support(cross(sub(Q[(i + 1) % Q.length], Q[i]), sub(b, Q[i])));
  return poly.length < 3 ? null : poly;
}
export function clearReceiver(target, source, Q, blockers) {
  const face = target.face,
    n = source.side ? source.n.map((x) => -x) : source.n;
  const start = split(
    square,
    dot(n, face.axisU),
    dot(n, face.axisV),
    dot(n, sub(face.center, source.face.center)),
    0,
    false,
  )[0];
  const rv = start.map(([u, v]) => at(face, u, v));
  const masks = [];
  for (let i = 0; i < blockers.length; i++) {
    if (i === source.owner || i === target.owner) continue;
    const m = mask(face, start, rv, Q, blockers[i]);
    if (m) masks.push(m);
  }
  return partitionReceiver(masks, [{ uv: start, lit: true }])
    .filter((c) => c.lit)
    .map((c) => c.uv);
}
