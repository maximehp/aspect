// Clip a finite world segment to the closed occupied set. A segment lying
// along a face contributes length; an isolated tangency contributes none.
// The union across touching parts therefore also covers their shared face.
import { cubicExtrema, restrict } from './curve-fibers.js';
import { cross, dot, normalise, plus, scale, sub } from './geometry.js';

const span = (lo, hi, entry = null, exit = null) => ({lo, hi, entry, exit});

// Opposite owners may traverse the same polygon from different vertices.
// A common anchor and well-separated defining triangle give both of them
// identical plane arithmetic up to sign, including through a curved map.
const planeCache = new WeakMap();
export function rayPlanes(shape) {
  if (planeCache.has(shape)) return planeCache.get(shape);
  const result = shape.hull.map(face => {
    const points = [...face.points].sort((a, b) => a[0]-b[0] || a[1]-b[1] || a[2]-b[2]);
    const edges = points.slice(1).map(p => sub(p, points[0]));
    const longest = vectors => vectors.reduce((best, v) => Math.hypot(...v) > Math.hypot(...best) ? v : best);
    const axis = longest(edges);
    const area = longest(edges.map(v => cross(axis, v)));
    const unit = normalise(area);
    return {origin:points[0], normal:dot(unit, face.normal) < 0 ? scale(unit, -1) : unit};
  });
  planeCache.set(shape, result);
  return result;
}

// Snap only cancellation at the scale of the dot products. This keeps a
// small resolved clearance from an axis-aligned plane even in a large scene.
function faceDistance(face, point, offset, other = point, fraction = 0) {
  let value = 0, magnitude = 0;
  for (let i = 0; i < 3; i++) {
    const left = (point[i] - face.origin[i]) * (1 - fraction);
    const right = (other[i] - face.origin[i]) * fraction;
    value += face.normal[i] * (left + right - offset[i]);
    magnitude += Math.abs(face.normal[i]) * (Math.abs(left) + Math.abs(right) + Math.abs(offset[i]));
  }
  return Math.abs(value) <= 8 * Number.EPSILON * magnitude ? 0 : value;
}

function linearSpan(a, b, face) {
  if (a === b) return a <= 0 ? span(0, 1) : null;
  if (a >= 0 && b >= 0) return null;
  if (a >= 0) return span(a === 0 ? 0 : a / (a - b), 1, face);
  if (b >= 0) return span(0, b === 0 ? 1 : a / (a - b), null, face);
  return span(0, 1);
}

function intersection(a, b) {
  const lo = Math.max(a.lo, b.lo), hi = Math.min(a.hi, b.hi);
  if (lo >= hi) return null;
  const entry = a.lo === b.lo ? a.entry ?? b.entry : a.lo > b.lo ? a.entry : b.entry;
  const exit = a.hi === b.hi ? a.exit ?? b.exit : a.hi < b.hi ? a.exit : b.exit;
  return span(lo, hi, entry, exit);
}

function cubicValue(c, t) {
  const u = 1 - t;
  return u*u*(u*c[0] + 3*t*c[1]) + t*t*(3*u*c[2] + t*c[3]);
}

// Each pair of consecutive stationary points brackets a monotone cubic.
// Bisect changes of sign until there is no representable interior parameter.
function root(c, lo, hi, increasing) {
  for (;;) {
    const mid = lo + (hi - lo) / 2;
    if (mid === lo || mid === hi) return mid;
    const value = cubicValue(c, mid);
    if (value === 0) return mid;
    if ((value < 0) === increasing) lo = mid;
    else hi = mid;
  }
}

function cubicSpans(values, face) {
  const size = Math.max(...values.map(Math.abs));
  if (!size) return [span(0, 1)];
  if (values.every(v => v <= 0))
    return [span(0, 1, values[0] === 0 ? face : null, values[3] === 0 ? face : null)];
  if (values.every(v => v >= 0)) return [];
  const c = values.map(v => v / size), absolute = c.map(Math.abs);
  const points = cubicExtrema(c).sort((a, b) => a.t - b.t);
  for (const point of points) {
    if (Math.abs(point.value) <= 16 * Number.EPSILON * cubicValue(absolute, point.t)) point.value = 0;
  }
  const wet = [];
  for (let i = 1; i < points.length; i++) {
    const a = points[i-1], b = points[i];
    if (a.t === b.t || (a.value >= 0 && b.value >= 0)) continue;
    const lo = a.value > 0 ? root(c, a.t, b.t, false) : a.t;
    const hi = b.value > 0 ? root(c, a.t, b.t, true) : b.t;
    if (lo >= hi) continue;
    const part = span(lo, hi, a.value >= 0 ? face : null, b.value >= 0 ? face : null);
    const last = wet.at(-1);
    if (last?.hi === lo) {
      last.hi = hi;
      last.exit = part.exit;
    } else wet.push(part);
  }
  return wet;
}

const zero = [0, 0, 0];

function outward(face, shear, depth) {
  if (!face) return null;
  if (!shear) return [...face.normal];
  const d = shear.displacement, t = depth, u = 1 - t;
  const slope = d[0].map((_, k) => 3 * (u*u*(d[1][k]-d[0][k]) +
    2*u*t*(d[2][k]-d[1][k]) + t*t*(d[3][k]-d[2][k])));
  return normalise(plus(face.normal, shear.coordinate, -dot(face.normal, slope)));
}

function flatIntervals(faces, origin, destination) {
  let wet = span(0, 1);
  for (const face of faces) {
    const limit = linearSpan(faceDistance(face, origin, zero), faceDistance(face, destination, zero), face);
    if (!limit) return [];
    wet = intersection(wet, limit);
    if (!wet) return [];
  }
  return [{lo:wet.lo, hi:wet.hi, entryNormal:outward(wet.entry), exitNormal:outward(wet.exit)}];
}

export function occupiedIntervals(shape, shear, origin, destination, faces = rayPlanes(shape)) {
  if (origin.every((v, i) => v === destination[i])) return [];
  if (!shear?.displacement?.some(d => d.some(v => v !== 0))) return flatIntervals(faces, origin, destination);

  // Depth is invariant under transverse displacement. Restrict the segment
  // before composing the cubic so a long exterior ray never extrapolates
  // its controls far beyond the validated material domain.
  const depth = p => dot(shear.coordinate, sub(p, shear.origin));
  const a = depth(origin), b = depth(destination);
  // Use a common exterior bracket for adjacent parts. Different padding
  // in each part would change the parameterization of their shared cubic.
  const coordinateTolerance = 128 * Number.EPSILON + Math.hypot(...shear.coordinate) * shape.tolerance;
  const pad = Math.max(1, 2 ** Math.ceil(Math.log2(coordinateTolerance)));
  const lower = linearSpan(-pad-a, -pad-b, null);
  const upper = linearSpan(a-1-pad, b-1-pad, null);
  const range = lower && upper && intersection(lower, upper);
  if (!range) return [];

  const direction = sub(destination, origin);
  const along = t => t <= .5 ? plus(origin, direction, t) : plus(destination, direction, t-1);
  const start = along(range.lo), end = along(range.hi);
  const first = depth(start), last = depth(end);
  const displacements = restrict(shear.displacement, first, last);
  let wet = [span(0, 1)];
  for (const face of faces) {
    // The inverse map x - D(depth(x)) gives a cubic inequality in segment
    // position for each *original* face, including along its deformed rim.
    const offsets = displacements.map(d => dot(face.normal, d));
    let limits;
    if (offsets.every(x => x === offsets[0])) {
      const limit = linearSpan(faceDistance(face, start, displacements[0]),
        faceDistance(face, end, displacements[3]), face);
      if (!limit) return [];
      limits = [limit];
    } else {
      const values = displacements.map((d, i) => faceDistance(face, start, d, end, i/3));
      limits = cubicSpans(values, face);
    }
    const next = [];
    for (const part of wet) for (const limit of limits) {
      const overlap = intersection(part, limit);
      if (overlap) next.push(overlap);
    }
    if (!next.length) return [];
    wet = next;
  }
  const parameter = t => t === 1 ? range.hi : range.lo + (range.hi - range.lo) * t;
  return wet.map(({lo, hi, entry, exit}) => ({
    lo:parameter(lo), hi:parameter(hi),
    entryNormal:outward(entry, shear, first+(last-first)*lo),
    exitNormal:outward(exit, shear, first+(last-first)*hi),
  })).filter(s => s.lo < s.hi);
}
