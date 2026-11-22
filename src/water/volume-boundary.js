import { chartBox } from './curve-fibers.js';
import { occupiedIntervals } from './volume-ray.js';

// An observer reads only the last committed pose. Placed physics supports
// are shared with the velocity query. Curved pieces retain the displacement
// of each material section, even when the velocity vanishes.
export function volumeBoundary(records) {
  const parts = [];
  const min = [Infinity, Infinity, Infinity], max = [-Infinity, -Infinity, -Infinity];
  for (const { owner, s } of records) {
    for (const shape of owner.shapes) {
      const box = s ? chartBox(shape, s) : { lo: shape.min, hi: shape.max, eps: shape.tolerance };
      const lower = box.lo.map(x => x - box.eps), upper = box.hi.map(x => x + box.eps);
      for (let i = 0; i < 3; i++) {
        min[i] = Math.min(min[i], lower[i]);
        max[i] = Math.max(max[i], upper[i]);
      }
      parts.push({ shape, shear: s, lower, upper });
    }
  }
  const bounds = Object.freeze({ min: Object.freeze(min), max: Object.freeze(max) });
  return {
    bounds,
    occupiedIntervals(origin, destination) {
      for (const p of [origin, destination]) {
        if (!(Array.isArray(p) || ArrayBuffer.isView(p)) || p.length !== 3 || !p.every(Number.isFinite))
          throw RangeError('A water segment needs two finite three-dimensional endpoints.');
      }
      if (origin.every((x, i) => x === destination[i])) return [];
      const lo = Array.from(origin, (x, i) => Math.min(x, destination[i]));
      const hi = Array.from(origin, (x, i) => Math.max(x, destination[i]));
      const spans = [];
      for (const { shape, shear, lower, upper } of parts) {
        if (lower.some((x, i) => x > hi[i] || upper[i] < lo[i])) continue;
        for (const span of occupiedIntervals(shape, shear, origin, destination)) spans.push(span);
      }
      spans.sort((a, b) => a.lo - b.lo || b.hi - a.hi);
      const union = [];
      for (const span of spans) {
        const previous = union.at(-1);
        if (!previous || span.lo > previous.hi) {
          union.push(span);
        } else if (span.hi > previous.hi) {
          previous.hi = span.hi;
          previous.exitNormal = span.exitNormal;
        }
      }
      // The segment has no exterior sample beyond its endpoints. In
      // particular, starting on a material seam cannot introduce a normal.
      if (union[0]?.lo === 0) union[0].entryNormal = null;
      if (union.at(-1)?.hi === 1) union.at(-1).exitNormal = null;
      return union;
    },
  };
}
