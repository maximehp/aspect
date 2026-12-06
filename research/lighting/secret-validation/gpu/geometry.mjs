// Pack the analytic sheet and fillet equations in authored owner order.
import { referenceGeometry } from '../../../../scripts/reference-geometry.mjs';
export function geometry(room) {
  const { faces } = referenceGeometry(room);
  const values = [];
  const put = (v = [], w = 0) => values.push(v[0] ?? 0, v[1] ?? 0, v[2] ?? 0, w);
  const low = (v) => v?.map((q) => q - Math.fround(q));
  for (const face of faces) {
    put(face.center);
    put(face.dualU);
    put(face.dualV);
    put(face.normal);
    put(face.limits ? [] : low(face.normal));
    put(face.color);
    put(face.limits?.[0] ?? low(face.dualU), face.limits ? 1 : 0);
    put(face.limits?.[1] ?? low(face.dualV), face.limits ? 1 : 0);
    put(
      low(face.center),
      face.normal.findIndex((q) => q !== 0),
    );
    put(low(face.limits?.[0]));
    put(low(face.limits?.[1]));
  }
  for (const s of room.roundedBoxes) {
    put(s.center, 1);
    for (const axis of s.axes) put(axis);
    put(s.halfSize, s.radius);
    put(s.color);
    put(low(s.axes[0]));
    put(low(s.axes[1]));
    put(low(s.center));
    put(low(s.axes[2]));
    put(low(s.halfSize), s.radius - Math.fround(s.radius));
  }
  return new Float32Array(values);
}
export { viewBytes } from './camera.mjs';
