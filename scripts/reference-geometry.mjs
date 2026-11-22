import { currentEdges } from '../src/sheet-geometry.js';
import { hitRoundedBox } from '../src/rounded-intersection.js';
import { roundedBoxExtent } from '../src/rounded-box.js';
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const scale = (a, s) => a.map((x) => x * s);
const unit = (a) => scale(a, 1 / Math.hypot(...a));
const advance = (a, b, s) => a.map((x, k) => x + s * b[k]);
export function referenceGeometry(room) {
  const faces = room.rectangles.map((rect) => {
    const area = cross(rect.axisU, rect.axisV),
      normal = unit(area),
      tangent = unit(rect.axisU);
    const jacobian = Math.hypot(...area);
    return {
      ...rect,
      normal,
      tangent,
      limits: currentEdges(rect)?.map(([a, b], k) => [
        (k ? rect.axisV : rect.axisU).findIndex((v) => v !== 0),
        Math.min(a, b),
        Math.max(a, b),
      ]),
      jacobian,
      bitangent: cross(normal, tangent),
      dualU: scale(cross(rect.axisV, normal), 1 / jacobian),
      dualV: scale(cross(normal, rect.axisU), 1 / jacobian),
    };
  });

  const bounds = room.roundedBoxes.map((box) => {
    const extent = roundedBoxExtent(box);
    return {
      min: box.center.map((x, i) => x - extent[i]),
      max: box.center.map((x, i) => x + extent[i]),
    };
  });
  // Quickly reject closed solids before evaluating the analytic fillet.
  function intersectsBounds({ min, max }, origin, direction, maximum) {
    let start = 0,
      end = maximum;
    for (let k = 0; k < 3; k++) {
      if (direction[k] === 0) {
        if (origin[k] < min[k] || origin[k] > max[k]) return false;
        continue;
      }
      const a = (min[k] - origin[k]) / direction[k],
        b = (max[k] - origin[k]) / direction[k];
      start = Math.max(start, Math.min(a, b));
      end = Math.min(end, Math.max(a, b));
      if (start > end) return false;
    }
    return true;
  }
  function trace(origin, direction, skip, shadow = false) {
    let hit = -1,
      distance = shadow ? 1 - 1e-10 : Infinity;
    for (let i = 0; i < faces.length; i++) {
      if (i === skip) continue;
      const f = faces[i],
        den = dot(f.normal, direction);
      if (den === 0) continue;
      const x = f.center[0] - origin[0],
        y = f.center[1] - origin[1],
        z = f.center[2] - origin[2];
      const t = (x * f.normal[0] + y * f.normal[1] + z * f.normal[2]) / den;
      if (!(t > 1e-10 && t < distance)) continue;
      const a = t * direction[0] - x,
        b = t * direction[1] - y,
        c = t * direction[2] - z;
      const inside = (dual) => Math.abs(a * dual[0] + b * dual[1] + c * dual[2]) <= 1;
      if (f.limits) {
        if (
          !f.limits.every(([k, lo, hi]) => {
            const v = origin[k] + t * direction[k];
            return v >= lo && v <= hi;
          })
        )
          continue;
      } else if (!inside(f.dualU) || !inside(f.dualV)) continue;
      if (shadow) return true;
      hit = i;
      distance = t;
    }
    let curvedFace;
    for (let j = 0; j < room.roundedBoxes.length; j++) {
      const box = room.roundedBoxes[j],
        i = faces.length + j;
      if (i === skip || !intersectsBounds(bounds[j], origin, direction, distance)) continue;
      const result = hitRoundedBox(box, origin, direction, 1e-10, distance);
      if (!result) continue;
      if (shadow) return true;
      const normal = result.normal;
      const tangent = unit(cross(Math.abs(normal[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0], normal));
      hit = i;
      distance = result.t;
      curvedFace = { normal, tangent, bitangent: cross(normal, tangent), color: box.color };
    }
    return shadow ? false : [hit, distance, curvedFace || faces[hit]];
  }

  return { faces, trace };
}
export { dot, cross, unit, scale, advance };
