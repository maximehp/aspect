// Convex planar boundaries in metres. One open loop can retain water below
// its lowest edge. The cap closes volume integrals only; it is never a wall.
import { cross, dot, sub } from '../cpu-geometry.js';

export { cross, dot, sub };
export const scale = (v, s) => v.map(x => x * s);
export const plus = (a, b, s = 1) => a.map((x, i) => x + s * b[i]);
export const length = v => Math.hypot(...v);
export const normalise = v => scale(v, 1 / length(v));
const average = points => scale(points.reduce((s, p) => plus(s, p), [0, 0, 0]), 1 / points.length);

function areaVector(points) {
  const sum = [0, 0, 0];
  for (let i = 1; i < points.length - 1; i++) {
    const v = cross(sub(points[i], points[0]), sub(points[i + 1], points[0]));
    for (let j = 0; j < 3; j++) sum[j] += v[j] / 2;
  }
  return sum;
}

function makeFace(points, inside, tolerance) {
  let area = areaVector(points);
  if (length(area) <= tolerance * tolerance) throw RangeError('Degenerate water boundary face.');
  if (inside && dot(area, sub(inside, points[0])) > 0) {
    points = points.slice().reverse();
    area = scale(area, -1);
  }
  const normal = normalise(area);
  for (let i = 0; i < points.length; i++) {
    if (Math.abs(dot(normal, sub(points[i], points[0]))) > tolerance)
      throw RangeError('Water boundary faces must be planar.');
    const edge = sub(points[(i + 1) % points.length], points[i]);
    const inward = cross(normal, edge);
    if (points.some(p => dot(inward, sub(p, points[i])) < -tolerance * length(edge)))
      throw RangeError('Water boundary faces must be convex and ordered around their perimeter.');
  }
  return { points, normal };
}

// A room rectangle is authored by two half-axes. Join coincident corners
// when several of these ordinary sheets belong to the same rigid object.
export function fromRectangles(rectangles) {
  const vertices = [], faces = [];
  for (const { center, axisU, axisV } of rectangles) {
    const tolerance = 32 * Number.EPSILON * Math.max(length(center), length(axisU), length(axisV));
    faces.push([[-1, -1], [1, -1], [1, 1], [-1, 1]].map(([u, v]) => {
      const p = plus(plus(center, axisU, u), axisV, v);
      const index = vertices.findIndex(q => length(sub(q, p)) <= tolerance);
      if (index !== -1) return index;
      vertices.push(p);
      return vertices.length - 1;
    }));
  }
  return { vertices, faces };
}

function compileFaces(vertices, faces, loops) {
  const rim = loops.flat();
  const middle = average(vertices), extent = Math.max(...vertices.map(p => length(sub(p, middle))));
  const eps = 64 * Number.EPSILON * Math.max(extent, ...middle.map(Math.abs));
  const sheet = faces.length === 1;
  const indexed = indices => {
    const face = makeFace(indices.map(i => vertices[i]), sheet ? null : middle, eps);
    return { indices: face.points.map(p => vertices.indexOf(p)), normal: face.normal };
  };
  const walls = faces.map(indexed);
  if (sheet) return { walls, hull: walls, openings: [] };
  if (walls.some(f => vertices.some(p => dot(f.normal, sub(p, vertices[f.indices[0]])) > eps)))
    throw RangeError('Water boundary must enclose a convex region.');
  if (!rim.length) return { walls, hull: walls, openings: [] };

  // A low notch or a sloping bank can have a nonplanar rim. Cap the convex
  // hull for integration. The original wall polygons alone intercept water.
  const planar = loop => {
    const n = areaVector(loop.map(i => vertices[i]));
    return length(n) > eps * extent && loop.every(i =>
      Math.abs(dot(n, sub(vertices[i], vertices[loop[0]]))) <= eps * length(n));
  };
  if (loops.every(planar)) {
    const caps = loops.map(indexed);
    if (caps.some(cap => vertices.some(p => dot(cap.normal, sub(p, vertices[cap.indices[0]])) > eps)))
      throw RangeError('Open rim intersects its retaining boundary.');
    return { walls, hull: [...walls, ...caps], openings: caps.map(cap => ({
      normal: cap.normal, points: cap.indices.map(i => vertices[i]) })) };
  }
  const planes = new Map();
  function addPlane(normal, origin) {
    if (vertices.some(p => dot(normal, sub(p, origin)) > eps)) return;
    const ids = vertices.flatMap((p, i) => Math.abs(dot(normal, sub(p, origin))) <= eps ? [i] : []);
    if (ids.length >= 3) planes.set(ids.join(','), { ids, normal });
  }
  for (const f of walls) addPlane(f.normal, vertices[f.indices[0]]);
  for (let i = 0; i < rim.length - 2; i++) for (let j = i + 1; j < rim.length - 1; j++)
    for (let k = j + 1; k < rim.length; k++) {
      const p = vertices[rim[i]], a = sub(vertices[rim[j]], p), b = sub(vertices[rim[k]], p);
      const raw = cross(a, b);
      if (length(raw) <= eps * extent) continue;
      const n = normalise(raw);
      addPlane(dot(n, sub(middle, p)) > 0 ? scale(n, -1) : n, p);
    }
  const hull = [];
  for (const { ids, normal } of planes.values()) {
    const o = vertices[ids[0]], u = normalise(sub(vertices[ids[1]], o)), v = cross(normal, u);
    const points = ids.map(i => ({ i, x: dot(sub(vertices[i], o), u), y: dot(sub(vertices[i], o), v) }))
      .sort((a, b) => a.x - b.x || a.y - b.y);
    const chain = seq => {
      const stack = [];
      for (const p of seq) {
        while (stack.length >= 2) {
          const b = stack.at(-1), a = stack.at(-2);
          if ((b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x) > eps * extent) break;
          stack.pop();
        }
        stack.push(p);
      }
      stack.pop();
      return stack;
    };
    const indices = [...chain(points), ...chain(points.slice().reverse())].map(p => p.i);
    hull.push({ indices, normal });
  }
  const openings = [];
  for (const { indices, normal } of hull) {
    const polygon = indices.map(i => vertices[i]);
    let parts = [polygon];
    for (const wall of walls) {
      if (!wall.indices.every(i => Math.abs(dot(normal, sub(vertices[i], polygon[0]))) <= eps)) continue;
      const points = wall.indices.map(i => vertices[i]);
      parts = parts.flatMap(part => partition(part, edgePlanes({ points, normal }), eps).outside);
    }
    for (const points of parts) openings.push({ points, normal });
  }
  return { walls, hull, openings };
}

export function boundary({ vertices, faces }) {
  if (!vertices?.length || !faces?.length || vertices.some(p => p.length !== 3 || !p.every(Number.isFinite)))
    throw RangeError('Supply finite XYZ vertices and indexed polygon faces.');
  // Adjacent authored panels may subdivide only one side of a shared edge.
  // Split the longer edge at existing corners before finding free loops.
  if (faces.some(f => !Array.isArray(f) || f.length < 3 || new Set(f).size !== f.length ||
      f.some(i => !Number.isSafeInteger(i) || i < 0 || i >= vertices.length))) throw RangeError('Invalid face loop.');
  faces = faces.map(face => face.flatMap((index, i) => {
    const a = vertices[index], next = face[(i + 1) % face.length], e = sub(vertices[next], a);
    const size = dot(e, e), eps = 32 * Number.EPSILON * Math.max(length(a), Math.sqrt(size));
    const cuts = [];
    for (let j = 0; j < vertices.length; j++) {
      if (j === index || j === next) continue;
      const q = sub(vertices[j], a), u = dot(q, e) / size;
      if (u > 0 && u < 1 && length(plus(q, e, -u)) <= eps) cuts.push([u, j]);
    }
    return [index, ...cuts.sort((x, y) => x[0] - y[0]).map(x => x[1])];
  }));
  const edges = new Map(), used = new Set();
  for (const face of faces) {
    if (new Set(face).size !== face.length || face.length < 3) throw RangeError('Invalid face loop.');
    face.forEach((a, i) => {
      if (!Number.isInteger(a) || a < 0 || a >= vertices.length) throw RangeError('Invalid vertex index.');
      used.add(a);
      const b = face[(i + 1) % face.length], key = a < b ? a + ',' + b : b + ',' + a;
      const edge = edges.get(key) ?? { a, b, count: 0 };
      if (++edge.count > 2) throw RangeError('A boundary edge has more than two incident faces.');
      edges.set(key, edge);
    });
  }
  if (used.size !== vertices.length) throw RangeError('Unused water boundary vertex.');
  const free = [...edges.values()].filter(e => e.count === 1);
  const neighbors = new Map();
  for (const { a, b } of free) for (const [from, to] of [[a, b], [b, a]]) {
    if (!neighbors.has(from)) neighbors.set(from, []);
    neighbors.get(from).push(to);
  }
  const loops = [], visited = new Set();
  if ([...neighbors.values()].some(n => n.length !== 2)) throw RangeError('Open edges must form separate loops.');
  for (const first of neighbors.keys()) {
    if (visited.has(first)) continue;
    const loop = [];
    let previous = -1, next = first;
    do {
      visited.add(next);
      loop.push(next);
      const neighbor = neighbors.get(next).find(i => i !== previous);
      previous = next;
      next = neighbor;
    } while (next !== first);
    loops.push(loop);
  }
  return { vertices: vertices.map(p => [...p]), faces: faces.map(f => [...f]), rim: loops.flat(), loops,
    ...compileFaces(vertices, faces, loops) };
}

export const identityAxes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

export function place(mesh, center = [0, 0, 0], axes = identityAxes) {
  if (center.length !== 3 || !center.every(Number.isFinite) || axes.length !== 3 ||
      axes.some(v => v.length !== 3 || !v.every(Number.isFinite)) ||
      axes.some((a, i) => axes.some((b, j) => Math.abs(dot(a, b) - Number(i === j)) > 1e-8)))
    throw RangeError('Supply a finite position and orthonormal body axes.');
  if (dot(cross(axes[0], axes[1]), axes[2]) < 0) throw RangeError('Body axes must be right-handed.');
  const orient = p => [0, 1, 2].map(j => axes[0][j] * p[0] + axes[1][j] * p[1] + axes[2][j] * p[2]);
  const vertices = mesh.vertices.map(p => plus(center, orient(p)));
  const middle = average(vertices), extent = Math.max(...vertices.map(p => length(sub(p, middle))));
  const tolerance = 64 * Number.EPSILON * Math.max(extent, ...middle.map(Math.abs), Number.MIN_VALUE);
  const sheet = mesh.faces.length === 1;
  const face = f => ({ points: f.indices.map(i => vertices[i]), normal: orient(f.normal) });
  const walls = mesh.walls.map(face);
  const hull = mesh.hull === mesh.walls ? walls : mesh.hull.map(face);
  const min = [0, 1, 2].map(i => Math.min(...vertices.map(p => p[i])));
  const max = [0, 1, 2].map(i => Math.max(...vertices.map(p => p[i])));
  const openings = mesh.openings.map(f => ({ normal: orient(f.normal), points: f.points.map(p => plus(center, orient(p))) }));
  return { mesh, center, axes, vertices, walls, hull, openings, min, max, middle, extent, tolerance, sheet,
    pocket: !sheet && mesh.rim.length > 0, lip: Math.min(...mesh.rim.map(i => vertices[i][1])) };
}

export const signedDistance = (face, p) => dot(face.normal, sub(p, face.points[0]));
export const contains = (shape, p) => shape.hull.every(f => signedDistance(f, p) <= shape.tolerance);

export function insideFace(face, p, tolerance) {
  return face.points.every((a, i) => {
    const edge = sub(face.points[(i + 1) % face.points.length], a);
    return dot(cross(edge, sub(p, a)), face.normal) >= -tolerance * length(edge);
  });
}

function clipped(points, distance, intersections) {
  const out = [];
  let a = points[points.length - 1], da = distance(a);
  for (const b of points) {
    const db = distance(b);
    if ((da < 0 && db > 0) || (da > 0 && db < 0)) {
      const p = plus(a, sub(b, a), da / (da - db));
      out.push(p);
      intersections?.push(p);
    }
    if (db <= 0) out.push(b);
    if (db === 0) intersections?.push(b);
    a = b;
    da = db;
  }
  return out;
}

export function edgePlanes(face) {
  return face.points.map((p, i) => {
    const edge = sub(face.points[(i + 1) % face.points.length], p);
    return { points: [p], normal: normalise(cross(edge, face.normal)) };
  }).filter(f => f.normal.every(Number.isFinite));
}

// Cut once by the intersection of half-spaces. Outside pieces have disjoint
// interiors, so several overlapping gates cannot block the same discharge twice.
export function partition(polygon, planes, tolerance) {
  let inside = polygon;
  const outside = [];
  for (const plane of planes) {
    const d = p => signedDistance(plane, p);
    if (!inside.length || !inside.some(p => d(p) > tolerance)) continue;
    if (!inside.some(p => d(p) < -tolerance)) {
      outside.push(inside);
      return { outside, inside: [] };
    }
    const piece = clipped(inside, p => -d(p));
    if (piece.length >= 3) outside.push(piece);
    inside = clipped(inside, d);
  }
  return { outside, inside };
}

// Intersect a closed polyhedron with the pocket once per changed pose.
// Every new cut face must participate in later displacement and moment sums.
export function intersectHull(solid, pocket) {
  if (solid.min.some((v, i) => v >= pocket.max[i] || solid.max[i] <= pocket.min[i])) return [];
  let polygons = solid.hull.map(f => f.points);
  for (const plane of pocket.hull) {
    polygons = clipHull(polygons, plane, pocket.tolerance);
    if (!polygons.length) break;
  }
  return polygons;
}

export function clipHull(polygons, plane, tolerance) {
  const d = p => signedDistance(plane, p);
  if (!polygons.some(poly => poly.some(p => d(p) > tolerance))) return polygons;
  if (!polygons.some(poly => poly.some(p => d(p) < -tolerance))) return [];
  const cuts = [];
  const result = polygons.map(poly => clipped(poly, d, cuts)).filter(poly => poly.length >= 3);
  const cut = sortedSection(cuts, plane.normal, tolerance);
  if (cut.length >= 3) result.push(cut);
  return result;
}

function sortedSection(points, normal, tolerance) {
  const unique = points.filter((p, i) => points.slice(0, i).every(q => length(sub(p, q)) > tolerance));
  if (unique.length < 3) return [];
  const c = average(unique);
  const u = normalise(sub(unique.reduce((best, p) => length(sub(p, c)) > length(sub(best, c)) ? p : best), c));
  const v = cross(normal, u), angle = p => Math.atan2(dot(sub(p, c), v), dot(sub(p, c), u));
  return unique.sort((a, b) => angle(a) - angle(b));
}

export function subtractHull(polygons, other, tolerance) {
  let inside = polygons;
  const outside = [];
  for (const plane of other.hull) {
    const kept = clipHull(inside, plane, tolerance);
    if (kept === inside) continue;
    if (!kept.length) { outside.push(inside); break; }
    const side = clipHull(inside, { points: plane.points, normal: scale(plane.normal, -1) }, tolerance);
    if (side.length) outside.push(side);
    inside = kept;
  }
  return outside;
}

export function waterline(shape, plane) {
  const cuts = [];
  for (const face of shape.hull) clipped(face.points, p => signedDistance(plane, p), cuts);
  return sortedSection(cuts, plane.normal, shape.tolerance);
}

export function surfaceFaces(body) {
  const { shape, level, slope } = body, m = shape.middle;
  const plane = { points: [[m[0], level, m[2]]], normal: normalise([-slope[0], 1, -slope[1]]) };
  const section = waterline(shape, plane);
  let parts = section.length ? [section] : [];
  for (const b of body.cache.excluded)
    parts = parts.flatMap(points => partition(points, b.shape.hull, shape.tolerance).outside);
  return parts.map(points => ({ points, normal: plane.normal }));
}

// The omitted horizontal cap has zero tetrahedral volume relative to this
// origin on the cut. Accumulate first moments locally to preserve precision.
const flat = [0, 0];
export const riseAt = (slope, middle, p) =>
  slope[0] * (p[0] - middle[0]) + slope[1] * (p[2] - middle[2]);

export function submerged(polygons, level, middle, slope = flat, inertia = false) {
  const second = inertia ? Array(9).fill(0) : null;
  const origin = [middle[0], level, middle[2]], moment = [0, 0, 0];
  let volume = 0;
  for (const polygon of polygons) {
    const wet = clipped(polygon, p => p[1] - level - riseAt(slope, middle, p));
    if (wet.length < 3) continue;
    const a = sub(wet[0], origin);
    for (let i = 1; i < wet.length - 1; i++) {
      const b = sub(wet[i], origin), c = sub(wet[i + 1], origin);
      const dv = dot(a, cross(b, c)) / 6;
      volume += dv;
      if (second) {
        const sum = plus(plus(a, b), c);
        for (let j = 0; j < 3; j++) for (let k = 0; k < 3; k++)
          second[3*j+k] += dv / 20 * (sum[j]*sum[k] + a[j]*a[k] + b[j]*b[k] + c[j]*c[k]);
      }
      for (let k = 0; k < 3; k++) moment[k] += dv * (a[k] + b[k] + c[k]) / 4;
    }
  }
  if (second) {
    const d = sub(origin, middle);
    for (let j = 0; j < 3; j++) for (let k = 0; k < 3; k++)
      second[3*j+k] += volume * d[j]*d[k] + moment[j]*d[k] + moment[k]*d[j];
  }
  return { volume: Math.max(0, volume), center: volume > 0 ? plus(origin, moment, 1 / volume) : origin, second };
}

export function fillGeometry(shape, solids) {
  const polygons = shape.hull.map(f => f.points);
  const intrusions = [];
  for (const body of solids) {
    const overlap = intersectHull(body.shape, shape);
    if (!overlap.length) continue;
    let fragments = [overlap];
    for (const prior of intrusions) {
      if (body.shape.min.some((v, i) => v >= prior.body.shape.max[i] || body.shape.max[i] <= prior.body.shape.min[i])) continue;
      fragments = fragments.flatMap(poly => subtractHull(poly, prior.body.shape, shape.tolerance));
    }
    if (fragments.length) intrusions.push({ body, polygons: fragments.flat() });
  }
  return { intrusions, section: (slope = flat) => section(shape, polygons, intrusions, slope) };
}

function section(shape, polygons, intrusions, slope) {
  const height = p => p[1] - riseAt(slope, shape.middle, p);
  const lip = Math.min(...shape.mesh.rim.map(i => height(shape.vertices[i])));
  const bottom = Math.min(...shape.vertices.map(height)), top = Math.max(...shape.vertices.map(height));
  const content = (y, inertia = false) => {
    const hull = submerged(polygons, y, shape.middle, slope, inertia);
    let volume = hull.volume;
    const moment = scale(sub(hull.center, shape.middle), volume);
    for (const part of intrusions) {
      const wet = submerged(part.polygons, y, shape.middle, slope, inertia);
      if (inertia) for (let i = 0; i < 9; i++) hull.second[i] -= wet.second[i];
      volume -= wet.volume;
      for (let i = 0; i < 3; i++) moment[i] -= wet.volume * (wet.center[i] - shape.middle[i]);
    }
    return { volume: Math.max(0, volume), center: volume > 0 ? plus(shape.middle, moment, 1 / volume) : shape.middle, second: hull.second };
  };
  const capacity = content(lip).volume, full = top === lip ? capacity : content(top).volume;
  // When incoming water briefly exceeds the entire geometric envelope, use
  // its mean horizontal section as storage until the rim can carry it away.
  const area = full > 0 ? full / (top - bottom) : shape.extent ** 2;
  function level(amount) {
    if (amount <= 0) return bottom;
    if (amount >= full) return top + (amount - full) / area;
    if (amount === capacity) return lip;
    let lo = bottom, hi = amount < capacity ? lip : top;
    // For an upright prism, interpolation terminates on the first iteration.
    let vl = 0, vh = amount < capacity ? capacity : full;
    for (let i = 0; i < 54 && hi - lo > shape.tolerance; i++) {
      const f = (amount - vl) / (vh - vl);
      const y = lo + (hi - lo) * (i === 0 || (f > .2 && f < .8) ? f : .5);
      const v = content(y).volume;
      if (Math.abs(v - amount) <= 8 * Number.EPSILON * amount) return y;
      if (v < amount) { lo = y; vl = v; } else { hi = y; vh = v; }
    }
    return (lo + hi) / 2;
  }
  return { capacity, content, level, lip, height };
}

export function contactFaces(solid, pocket) {
  return solid.walls.map(face => {
    let points = face.points;
    for (const plane of pocket.hull) {
      if (!points.length) break;
      points = clipped(points, p => signedDistance(plane, p));
    }
    return { points, normal: face.normal };
  }).filter(face => face.points.length >= 3);
}

// Integral of a linearly varying positive pressure head and its application
// point over a convex wetted face. The wet/dry boundary cuts the face first.
export function pressurePatch(face, head) {
  const points = clipped(face.points, p => -head(p));
  if (points.length < 3) return null;
  const a = points[0], total = [0, 0, 0], pressureMoment = [0, 0, 0];
  let area = 0, integral = 0;
  for (let i = 1; i < points.length - 1; i++) {
    const b = points[i], c = points[i + 1], ab = sub(b, a), ac = sub(c, a);
    const da = length(cross(ab, ac)) / 2;
    const pa = Math.max(0, head(a)), pb = Math.max(0, head(b)), pc = Math.max(0, head(c));
    const sum = pa + pb + pc;
    area += da;
    integral += da * sum / 3;
    for (let j = 0; j < 3; j++) {
      total[j] += da * (ab[j] + ac[j]) / 3;
      pressureMoment[j] += da / 12 * ((sum + pb) * ab[j] + (sum + pc) * ac[j]);
    }
  }
  return area > 0 ? { area, integral, center: plus(a, total, 1 / area),
    pressureCenter: integral > 0 ? plus(a, pressureMoment, 1 / integral) : a } : null;
}
