import { add, at, dot, scale, sub, unit } from './geometry.js';
import { uvOf } from './sheet-coordinates.js';
// Admit one-sided traces where opaque walls meet a receiving sheet and
// enclose a corner. Only axis-aligned traces of its material chart fit the
// tensor basis. Edges along the perimeter already have a one-sided limit.
function contactTraces(s, g, side) {
  const segments = [];
  for (const f of g.shapes) {
    if (!f.vertices || f === s || !['diffuse', 'glossy', 'mirror'].includes(f.m.kind)) continue;
    const heights = f.vertices.map((p) => (1 - 2 * side) * dot(s.n, sub(p, s.center)));
    const tol =
      64 * Number.EPSILON * Math.max(1, ...f.vertices.flat().map(Math.abs), ...s.center.map(Math.abs));
    if (Math.max(...heights) <= tol) continue;
    for (let i = 0; i < heights.length; i++) {
      const j = (i + 1) % heights.length;
      if (Math.abs(heights[i]) > tol || Math.abs(heights[j]) > tol) continue;
      const a = uvOf(s, f.vertices[i]),
        b = uvOf(s, f.vertices[j]);
      if (![...a, ...b].every(Number.isFinite)) continue;
      for (let axis = 0; axis < 2; axis++) {
        const q = a[axis],
          lo = Math.max(0, Math.min(a[1 - axis], b[1 - axis])),
          hi = Math.min(1, Math.max(a[1 - axis], b[1 - axis]));
        if (Math.abs(q - b[axis]) < 1e-10 && hi - lo > 1e-7 && q >= -1e-10 && q <= 1 + 1e-10)
          segments.push({ axis, q, lo, hi });
      }
    }
  }
  return segments.filter(
    (a) =>
      a.q > 1e-7 &&
      a.q < 1 - 1e-7 &&
      segments.some(
        (b) =>
          b.axis !== a.axis &&
          b.q >= a.lo - 1e-10 &&
          b.q <= a.hi + 1e-10 &&
          a.q >= b.lo - 1e-10 &&
          a.q <= b.hi + 1e-10,
      ),
  );
}
// Find open-ended enclosures facing a nearby plane. Three connected opaque
// edges must surround the same clearance. A capping sheet closes the mouth.
export function cavityMouths(g) {
  const opaque = g.shapes.filter((s) => s.vertices && ['diffuse', 'glossy', 'mirror'].includes(s.m.kind));
  const mouths = [];
  for (const wall of opaque) {
    const edges = [];
    for (const f of opaque) {
      if (Math.abs(dot(f.n, wall.n)) > 1e-9) continue;
      const h = f.vertices.map((p) => dot(wall.n, sub(p, wall.center)));
      for (let i = 0; i < h.length; i++) {
        const j = (i + 1) % h.length,
          a = f.vertices[i],
          b = f.vertices[j],
          d = sub(b, a),
          len = Math.hypot(...d);
        const z = h[i],
          gap = Math.abs(z);
        if (
          gap <= 1e-7 ||
          gap > 0.05 * len ||
          Math.abs(h[j] - z) > 1e-10 ||
          h.some((v) => v * Math.sign(z) < gap - 1e-10)
        )
          continue;
        const mid = at(a, d, 0.5),
          proj = at(mid, wall.n, -z);
        if (wall.sides.some((n, k) => dot(n, sub(proj, wall.vertices[k])) < -1e-10)) continue;
        edges.push({ a, b, d: unit(d), z, gap, wall });
      }
    }
    const meet = (e, p) => Math.min(Math.hypot(...sub(e.a, p)), Math.hypot(...sub(e.b, p))) < 1e-9;
    for (const e of edges) {
      const adjacent = (p) =>
        edges.filter((f) => Math.abs(f.z - e.z) < 1e-10 && Math.abs(dot(e.d, f.d)) < 1e-9 && meet(f, p));
      for (const a of adjacent(e.a))
        for (const b of adjacent(e.b)) {
          const opposite = (f, p) => (Math.hypot(...sub(f.a, p)) > 1e-9 ? f.a : f.b);
          const c = opposite(a, e.a),
            d = opposite(b, e.b);
          if (dot(sub(c, e.a), sub(d, e.b)) <= 0) continue;
          const center = scale([e.a, e.b, c, d].reduce(add), 0.25);
          if (
            opaque.some(
              (s) =>
                Math.abs(dot(s.n, sub(center, s.center))) < 1e-10 &&
                Math.abs(dot(s.n, wall.n)) > 0.999999 &&
                s.sides.every((n, k) => dot(n, sub(center, s.vertices[k])) >= 0),
            )
          )
            continue;
          for (const f of [e, a, b]) if (!mouths.includes(f)) mouths.push(f);
        }
    }
  }
  return mouths;
}
function openingVertices(s, mouths) {
  const vertices = [];
  for (const { a, b, wall, z, gap } of mouths)
    for (const tip of [a, b])
      for (const p of [tip, at(tip, wall.n, -z)]) {
        if (
          Math.abs(dot(s.n, sub(p, s.center))) <= 1e-9 &&
          s.sides.every((n, i) => dot(n, sub(p, s.vertices[i])) >= -1e-9)
        )
          vertices.push({ uv: uvOf(s, p), gap });
      }
  return vertices;
}
function openingKnots(s, axis, knots, vertices) {
  const out = knots.slice(),
    extent = Math.hypot(...sub(s.vertices[axis ? 3 : 1], s.vertices[0]));
  for (const { uv, gap } of vertices) {
    for (const factor of [-243, -81, -27, -9, -3, -1, 0, 1, 3, 9, 27, 81, 243]) {
      const x = uv[axis] + (factor * gap) / extent;
      if (x > 1e-6 && x < 1 - 1e-6 && out.every((v) => Math.abs(v - x) > 1e-5)) out.push(x);
    }
  }
  return out.sort((a, b) => a - b);
}
// A separated wall has a penumbra in the incident field. Resolve the
// finite opening on both sides of its projected edge without splitting it.
function clearanceKnots(s, g, side, axis, knots) {
  const out = knots.slice();
  const extent = Math.hypot(...sub(s.vertices[axis ? 3 : 1], s.vertices[0]));
  for (const f of g.shapes) {
    if (!f.vertices || !['diffuse', 'glossy', 'mirror'].includes(f.m.kind) || Math.abs(dot(s.n, f.n)) > 1e-8)
      continue;
    const h = f.vertices.map((p) => (1 - 2 * side) * dot(s.n, sub(p, s.center)));
    for (let i = 0; i < h.length; i++) {
      const j = (i + 1) % h.length,
        gap = h[i],
        length = Math.hypot(...sub(f.vertices[i], f.vertices[j]));
      if (
        gap <= 1e-7 ||
        gap > 0.05 * Math.min(extent, length) ||
        Math.abs(gap - h[j]) > 1e-10 ||
        Math.min(...h) < gap - 1e-10
      )
        continue;
      const uv = [i, j].map((k) => uvOf(s, at(f.vertices[k], s.n, -(1 - 2 * side) * gap)));
      const q = uv[0][axis],
        across = uv.map((x) => x[1 - axis]);
      if (Math.abs(q - uv[1][axis]) > 1e-9 || Math.max(...across) <= 0 || Math.min(...across) >= 1) continue;
      for (const factor of [-8, -2, -0.5, 0, 0.5, 2, 8]) {
        const x = q + (factor * gap) / extent;
        if (x > 0 && x < 1 && out.every((v) => Math.abs(v - x) > 1e-5)) out.push(x);
      }
    }
  }
  return out.sort((a, b) => a - b);
}
function traceKnots(knots, segments, axis) {
  const result = knots.slice();
  function insert(q) {
    const found = result.find((x) => Math.abs(x - q) < 1e-9);
    if (found !== undefined) return found;
    result.push(q);
    return q;
  }
  for (const cut of segments) {
    if (cut.axis === axis) {
      const q = insert(cut.q);
      if (result.indexOf(q) === result.lastIndexOf(q)) result.push(q);
    } else {
      insert(cut.lo);
      insert(cut.hi);
    }
  }
  return result.sort((a, b) => a - b);
}
export function tracePosition(knots, i, across, segments, axis) {
  const q = knots[i],
    previous = knots[i - 1],
    next = knots[i + 1];
  if (
    (q === previous || q === next) &&
    segments.some(
      (c) => c.axis === axis && Math.abs(c.q - q) < 1e-9 && across >= c.lo - 1e-10 && across <= c.hi + 1e-10,
    )
  ) {
    const inside = q === next ? previous : next;
    return q + Math.sign(inside - q) * Math.min(0.00005, Math.abs(inside - q) * 0.025);
  }
  // Retain the uncut interior coordinate. Endpoints approach from inside.
  return q === 0 || q === 1 ? 0.00005 + 0.9999 * q : q;
}
export function sheetOpening(s, g, mouths) {
  const opening = openingVertices(s, mouths);
  const traces = [[], []];
  if (!opening.length) return traces;
  for (let side = 0; side < 2; side++) {
    const cuts = contactTraces(s, g, side);
    traces[side] = cuts;
    for (const [axis, knots] of [s.ku, s.kv].entries()) {
      const clearance = clearanceKnots(s, g, side, axis, knots[side]);
      knots[side] = traceKnots(openingKnots(s, axis, clearance, opening), cuts, axis);
    }
  }
  return traces;
}
