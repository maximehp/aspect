// For parallel layers, a blocker edge is affine in the four free endpoint
// coordinates. Project the actual open relation, retaining both endpoints.
import { exact, addQ, subQ, mulQ, divQ } from './authored-scalar.js';
import { point, primitive, dot, cross } from './projective-geometry.js';
import { planeHull } from './optical-topology.js';
const q = (n, d = 1n) => ({ n, d }),
  one = exact(1);
const value = (row, p) => q(dot(row, p), p[3]);
const charts = (g) => [g.vertices[0], g.vertices[1], g.vertices[3]];
function endpointChart(g) {
  const [a, b, c] = charts(g).map((p) => p.slice(0, 3).map((n) => q(n, p[3])));
  return (v, k) =>
    point(
      a.map((x, i) =>
        addQ(x, addQ(mulQ(subQ(b[i], x), q(v[k], v[4])), mulQ(subQ(c[i], x), q(v[k + 1], v[4])))),
      ),
    );
}
function liftedEdge(l, a, b, t) {
  const [p, u, v] = charts(a).map((x) => value(l, x)),
    [r, s, w] = charts(b).map((x) => value(l, x)),
    z = subQ(one, t);
  return primitive(
    point([
      mulQ(z, subQ(u, p)),
      mulQ(z, subQ(v, p)),
      mulQ(t, subQ(s, r)),
      mulQ(t, subQ(w, r)),
      addQ(mulQ(z, p), mulQ(t, r)),
    ]).slice(0, -1),
  );
}
// Two distinct vertices share an edge if three independent supporting
// hyperplanes contain both. A count of common planes fails at degeneracies.
function edges(rows) {
  const cache = new Map();
  return (mask) => {
    if (cache.has(mask)) return cache.get(mask);
    const common = rows.filter((_, i) => mask & (1n << BigInt(i)));
    let edge = false;
    for (let drop = 0; drop < 4 && !edge; drop++) {
      const v = common.map((l) => l.slice(0, 4).filter((_, i) => i !== drop));
      if (v.length < 3) break;
      const a = v.find((l) => l.some(Boolean));
      if (!a) continue;
      const b = v.find((l) => cross(a, l).some(Boolean));
      if (!b) continue;
      const n = cross(a, b);
      edge = v.some((l) => dot(n, l) !== 0n);
    }
    cache.set(mask, edge);
    return edge;
  };
}
function productCube(rows) {
  for (let k = 0; k < 4; k++)
    for (const side of [1n, -1n]) {
      const row = [0n, 0n, 0n, 0n, side === 1n ? 0n : 1n];
      row[k] = side;
      rows.push(row);
    }
  return Array.from({ length: 16 }, (_, i) => {
    const p = Array.from({ length: 4 }, (_, k) => BigInt((i >> k) & 1));
    const active = p.reduce((m, v, k) => m | (1n << BigInt(2 * k + Number(v))), 0n);
    return { p: [...p, 1n], active };
  });
}
function split(vertices, row, bit, edge) {
  const h = vertices.map((v) => dot(row, v.p)),
    pos = [],
    neg = [];
  if (!h.some((v) => v < 0n)) return [vertices, []];
  if (!h.some((v) => v > 0n)) return [[], vertices];
  for (const [i, v] of vertices.entries()) {
    if (h[i] === 0n) {
      const on = { p: v.p, active: v.active | bit };
      pos.push(on);
      neg.push(on);
      continue;
    }
    (h[i] > 0n ? pos : neg).push(v);
    for (let j = 0; j < i; j++) {
      if (h[i] * h[j] >= 0n) continue;
      const w = vertices[j],
        common = w.active & v.active;
      if (!edge(common)) continue;
      const x = v.p.map((c, k) => h[i] * w.p[k] - h[j] * c);
      const cut = { p: primitive(x, x[4] < 0n ? -1n : 1n), active: common | bit };
      pos.push(cut);
      neg.push(cut);
    }
  }
  return [pos, neg];
}
export function projectedIncidence(geometry, a, b) {
  if (!a.sheet || !b.sheet || cross(a.sheet.support, b.sheet.support).some(Boolean)) return null;
  const row = a.sheet.support,
    start = a.vertices[0],
    end = b.vertices[0],
    delta = value(row, end);
  if (!delta.n) return [];
  const blockers = [];
  for (const g of geometry) {
    if (g === a || g === b) continue;
    if (g.solid) return null;
    // An interfering nonparallel plane needs the general moving aperture.
    // Reject transverse contacts at either endpoint as well.
    const heights = g.vertices.map((p) => mulQ(value(row, p), q(delta.n > 0n ? 1n : -1n)));
    const depth = mulQ(delta, q(delta.n > 0n ? 1n : -1n));
    if (heights.every((h) => h.n < 0n) || heights.every((h) => subQ(h, depth).n > 0n)) continue;
    if (cross(row, g.sheet.support).some(Boolean)) return null;
    const t = divQ(value(row, g.vertices[0]), delta);
    if (t.n <= 0n || t.n >= t.d) continue;
    blockers.push(g.sheet.sides.map((l) => liftedEdge(l, a, b, t)));
  }
  const rows = [],
    cube = productCube(rows),
    edge = edges(rows);
  let cells = [cube];
  for (const block of blockers) {
    const cuts = block.map((l) => {
      const bit = 1n << BigInt(rows.length);
      rows.push(l);
      return [l, bit];
    });
    const free = [];
    for (const cell of cells) {
      let inside = cell;
      for (const [l, bit] of cuts) {
        const [keep, out] = split(inside, l, bit, edge);
        if (out.length) free.push(out);
        inside = keep;
        if (!inside.length) break;
      }
    }
    cells = free;
    if (!cells.length) break;
  }
  const p = endpointChart(a),
    r = endpointChart(b);
  return cells.map((v) => [
    planeHull(
      v.map((x) => p(x.p, 0)),
      row,
    ),
    planeHull(
      v.map((x) => r(x.p, 2)),
      b.sheet.support,
    ),
  ]);
}
