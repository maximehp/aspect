import { transferIntegral } from './light-work.js';
// Exact cosine measure of the visible part of a finite planar aperture at a
// free receiver position. Angular overlap is evaluated before spatial weighting.
import { cross, dot, sub, unit } from './cpu-geometry.js';
import { shadowVolume } from './visibility.js';
import { projectedFootprint, partitionReceiver, square, split } from '../research/lighting/aperture-partition.js';
const add = (a, b) => a.map((x, i) => x + b[i]),
  scale = (p, s) => p.map((x) => x * s);
export const at = (s, u, v) => add(s.center, add(scale(s.axisU, u), scale(s.axisV, v)));
function masksFrom(faces, p, source) {
  return faces.map((b) => projectedFootprint(source, shadowVolume(b, p))).filter(Boolean);
}
function boxFaces(center, axes, h) {
  const faces = [];
  for (let d = 0; d < 3; d++)
    for (const side of [-1, 1]) {
      const i = (d + 1) % 3,
        j = (d + 2) % 3;
      if (!h[i] || !h[j]) continue;
      faces.push({
        center: add(center, scale(axes[d], side * h[d])),
        axisU: scale(axes[i], h[i]),
        axisV: scale(axes[j], h[j]),
      });
    }
  return faces;
}
export function obstacleFaces(shapes) {
  return shapes.map((s) =>
    s.axes
      ? {
          inner: boxFaces(
            s.center,
            s.axes,
            s.halfSize.map((v) => v - s.radius),
          ),
          outer: boxFaces(s.center, s.axes, s.halfSize),
        }
      : { inner: [s], outer: [s] },
  );
}
export function visibleAperture(objects, point, sourceOwner, receiverOwner, source, initial, kind) {
  const masks = [];
  for (const [i, o] of objects.entries()) {
    if (!o || i === sourceOwner || i === receiverOwner) continue;
    masks.push(...masksFrom(o[kind], point, source));
  }
  return partitionReceiver(masks, initial)
    .filter((v) => v.lit)
    .map((v) => v.uv);
}
export function cosineMeasure(p, n, source, polygon = square) {
  transferIntegral();
  const c = dot(n, sub(source.center, p)),
    a = dot(n, source.axisU),
    b = dot(n, source.axisV);
  const poly = polygon.some(([x, y]) => a * x + b * y + c < 0)
    ? split(polygon, a, b, c, 0, false)[0]
    : polygon;
  if (poly.length < 3) return 0;
  const vertices = poly.map(([u, v]) => unit(sub(at(source, u, v), p)));
  let sum = 0;
  for (let i = 0; i < vertices.length; i++) {
    const v = vertices[i],
      w = vertices[(i + 1) % vertices.length],
      axis = cross(v, w),
      len = Math.hypot(...axis);
    if (len) sum += (dot(n, axis) * Math.atan2(len, dot(v, w))) / len;
  }
  return Math.abs(sum) / (2 * Math.PI);
}
