// Lower and upper supports of a convex obstacle's shadow for a whole pencil.
// All incidence and planar Boolean operations use binary64 inputs as dyadics.
import { planeHull, subtractFootprint } from '../../src/optical-topology.js';
import { primitive } from '../../src/projective-geometry.js';
const scale = 2 ** 128,
  S = BigInt(scale),
  plane = [0n, 0n, 1n, 0n];
const hull = (ps) => planeHull(ps, plane);
const lo = (x, y) => (x < y ? x : y),
  hi = (x, y) => (x > y ? x : y);
const integer = (v) => {
  if (!Number.isInteger(v * scale)) throw RangeError('Coordinate outside exact footprint range');
  return BigInt(v * scale);
};
function mask(vertices) {
  const edges = vertices.map((p, i) => {
    const q = vertices[(i + 1) % vertices.length];
    return primitive([p[1] * q[3] - p[3] * q[1], p[3] * q[0] - p[0] * q[3], 0n, p[0] * q[1] - p[1] * q[0]]);
  });
  return { edges };
}
function intersection(poly, clip) {
  return poly.length && clip.length ? subtractFootprint(poly, mask(clip), plane).inside : [];
}
function subtract(parts, clip) {
  if (!clip.length) return parts;
  const sheet = mask(clip);
  return parts.flatMap((poly) => {
    const cut = subtractFootprint(poly, sheet, plane);
    return cut.inside.length ? cut.remainder : [poly];
  });
}
function bounds(ps) {
  return ps[0].map((_, k) => [
    ps.reduce((v, p) => lo(v, p[k]), ps[0][k]),
    ps.reduce((v, p) => hi(v, p[k]), ps[0][k]),
  ]);
}
const cart = [
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1],
];
function obstacle(s, inner) {
  if (s.vertices) return s.vertices;
  if (!s.radius && !s.fillet) throw Error('Unknown convex surface');
  const axes = s.axes ?? cart,
    h = s.halfSize ?? [s.radius, s.radius, s.radius],
    r = s.fillet ?? s.radius;
  // The inner box's corner lies strictly within the Minkowski ball. Expand
  // the outer and shrink the inner by more than basis and corner roundoff.
  if (
    axes.some((a, i) =>
      axes.some((b, j) => Math.abs(a.reduce((v, x, k) => v + x * b[k], 0) - Number(i === j)) > 1e-13),
    )
  )
    return;
  const guard = 1e-10 * (1 + Math.max(...h, ...s.center.map(Math.abs)));
  const sizes = h.map((v) => (inner ? v - 0.43 * r - guard : v + guard));
  if (sizes.some((v) => v <= 0)) return [];
  return Array.from({ length: 8 }, (_, j) =>
    s.center.map((x, k) => axes.reduce((v, a, i) => v + ((j >> i) & 1 ? 1 : -1) * a[k] * sizes[i], x)),
  );
}
export function floorFootprints(g, floor, axis) {
  const a = (axis + 1) % 3,
    b = (axis + 2) % 3,
    depth = integer(floor.vertices[0][axis]);
  const point = (p) => [integer(p[a]), integer(p[b]), integer(p[axis]) - depth];
  const floorPoints = floor.vertices.map(point),
    carrier = hull(floorPoints.map((p) => [p[0], p[1], 0n, S]));
  const stats = { projections: 0, frusta: 0, obstacles: 0 };
  function shadow(eyes, body) {
    if (!body.length) return [];
    const e = bounds(eyes),
      o = bounds(body);
    if (o[2][1] <= 0n || o[2][0] >= e[2][1]) return [];
    const points = [];
    if (o[2][1] < e[2][0] && o[2][0] >= 0n) {
      for (const q of eyes)
        for (const p of body)
          points.push(
            primitive([q[2] * p[0] - p[2] * q[0], q[2] * p[1] - p[2] * q[1], 0n, (q[2] - p[2]) * S]),
          );
      stats.projections += points.length;
    } else {
      // conv(B, T B -(T-1) Q) is the swept cone truncated beyond the carrier.
      // Its section by the carrier plane includes every allowed line segment.
      const gap = o.reduce((d, [l, h], k) => hi(d, hi(l - e[k][1], e[k][0] - h)), 0n);
      if (!gap) return undefined;
      const extent = bounds(floorPoints);
      const reach = e.reduce((d, [l, h], k) => d + hi(h - extent[k][0], extent[k][1] - l), 0n);
      const T = 2n + reach / gap;
      const ends = body.concat(
        eyes.flatMap((q) => body.map((p) => p.map((v, k) => T * v - (T - 1n) * q[k]))),
      );
      for (const p of ends) {
        if (p[2] === 0n) points.push(primitive([p[0], p[1], 0n, S]));
        if (p[2] <= 0n) continue;
        for (const q of ends)
          if (q[2] < 0n)
            points.push(
              primitive([p[2] * q[0] - q[2] * p[0], p[2] * q[1] - q[2] * p[1], 0n, (p[2] - q[2]) * S]),
            );
      }
      stats.frusta++;
      stats.projections += points.length;
    }
    return intersection(carrier, hull(points));
  }
  function pencil(eyes, s) {
    const inner = obstacle(s, true),
      outer = obstacle(s, false);
    if (!inner || !outer) return { inner: [], outer: carrier };
    const ps = inner.map(point),
      qs = eyes.map(point);
    const possible = shadow(qs, outer.map(point)) ?? carrier;
    let definite = possible;
    // For a fixed carrier point, the rays that pass through a convex blocker
    // form a convex shadow beyond it. Checking all extreme eyes suffices.
    for (const q of qs) {
      if (!definite.length) break;
      definite = intersection(definite, shadow([q], ps) ?? []);
    }
    stats.obstacles++;
    return { outer: possible, inner: definite };
  }
  function restrictAll(families, eyes, skip) {
    for (const shape of g.shapes) {
      if (skip.has(shape)) continue;
      const block = pencil(eyes, shape);
      for (const parts of families) {
        parts.inner = subtract(parts.inner, block.outer);
        parts.outer = subtract(parts.outer, block.inner);
      }
    }
  }
  function restrict(parts, eyes, skip) {
    restrictAll([parts], eyes, skip);
    return parts;
  }
  function opening(eyes, gate) {
    const p = pencil(eyes, gate);
    return { inner: p.inner.length ? [p.inner] : [], outer: p.outer.length ? [p.outer] : [] };
  }
  function numeric(p) {
    const v = floor.center.slice();
    v[axis] = floor.vertices[0][axis];
    v[a] = Number(p[0]) / Number(p[3]);
    v[b] = Number(p[1]) / Number(p[3]);
    return v;
  }
  function angularImage(triangle, positions, center, upper) {
    const c = point(center);
    // Use central-eye floor coordinates as a chart of directions. At fixed
    // slope, membership in a carrier half-plane is affine in eye and height.
    const images = positions.map((position) => {
      const p = point(position);
      return triangle.map((v) =>
        primitive([
          c[0] * p[2] * v[3] + c[2] * (S * v[0] - p[0] * v[3]),
          c[1] * p[2] * v[3] + c[2] * (S * v[1] - p[1] * v[3]),
          0n,
          S * p[2] * v[3],
        ]),
      );
    });
    const polygon = upper ? hull(images.flat()) : images.reduce(intersection);
    return polygon.map(numeric);
  }
  return { opening, restrict, restrictAll, numeric, angularImage, stats };
}

// A source can replace a background emitter along exactly the same rays.
// Test the continuation past the entire swept emitting surface, including the
// unoccupied part of each leg and the emitting side of the background.
export function unobstructedEmitterBehind(g, carrier, front, eyes) {
  if (
    !front.m.color?.every((v) => v === 0) ||
    !carrier.vertices.every((p) =>
      eyes.every((q) => front.n.reduce((z, v, k) => z + v * (p[k] - q[k]), 0) > 1e-8),
    )
  )
    return;
  const far = g.lamps.filter((s) => s !== front);
  for (const s of far) {
    const k = s.n.findIndex((v) => Math.abs(v) === 1);
    if (k < 0 || !s.vertices.every((p) => p[k] === s.vertices[0][k])) continue;
    const dir = s.n[k],
      z = s.center[k];
    const fore = Math.max(...eyes.map((p) => dir * (p[k] - z)));
    if (
      !eyes.every((v) => dir * (v[k] - z) > 1e-7) ||
      !carrier.vertices.every((p) => dir * (p[k] - z) > fore + 1e-7)
    )
      continue;
    const roomward = (ps) => ps.every((p) => dir * (p[k] - z) > fore + 1e-7);
    if (
      !g.shapes.every((o) => o === s || o === front || roomward(obstacle(o, false) ?? [[NaN, NaN, NaN]])) ||
      !g.regions.every((r) => dir * (r.center[k] - z) - r.half[k] > fore + 1e-7)
    )
      continue;
    let margin = Infinity;
    // Every edge determinant is affine separately in the two endpoints.
    // Multiplying by the positive axial separation removes the division.
    for (const p of carrier.vertices)
      for (const q of eyes) {
        const D = dir * (p[k] - q[k]),
          H = dir * (p[k] - z);
        const edgeHeights = s.sides.map((n, j) =>
          n.reduce((v, u, i) => v + u * ((p[i] - s.vertices[j][i]) * D + (q[i] - p[i]) * H), 0),
        );
        margin = Math.min(margin, ...edgeHeights.map((v) => v / D));
      }
    const scale =
      1 +
      Math.max(
        ...eyes.flat().map(Math.abs),
        ...s.vertices.flat().map(Math.abs),
        ...carrier.vertices.flat().map(Math.abs),
      );
    const minD = Math.min(...carrier.vertices.flatMap((p) => eyes.map((q) => dir * (p[k] - q[k]))));
    if (margin > (1024 * Number.EPSILON * scale * scale) / minD) return { source: s.index, margin };
  }
}

export function shapeExtent(s) {
  const v = obstacle(s, false);
  if (!v?.length) return;
  return v[0].map((_, k) => [Math.min(...v.map((p) => p[k])), Math.max(...v.map((p) => p[k]))]);
}
