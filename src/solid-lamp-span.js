// Enclose the exact direct field on a scanline of a convex offset box.
// A valid nearest-core feature with an entering root identifies the first hit.
import { interval, add, mul, div, sqrt } from './elementary-interval.js';
import { exactBoxGeometry } from './rounded-box.js';
import { exact, dotQ, subQ, divQ } from './authored-scalar.js';

const zero = [0, 0];
const one = [1, 1];
const neg = ([a, b]) => [-b, -a];
const sub = (a, b) => add(a, neg(b));
const square = (a) => {
  const v = mul(a, a);
  return [Math.max(0, v[0]), v[1]];
};
const dot = (a, b) => a.reduce((v, t, k) => add(v, mul(t, b[k])), zero);
const norm2 = (a) => a.reduce((v, t) => add(v, square(t)), zero);

export function solidLampSpan(field, id, frame) {
  const trace = field.sides[id][0],
    shape = field.pose.shapes[id];
  if (!shape.axes || field.pose.shapes.length !== 1 || !trace.supplied || trace.laws?.length) return null;
  const emission = field.emission[id].exactConstant;
  if (!emission) return null;
  const base = emission.map(interval);
  const power = shape.color.map((v, k) => mul(interval(v), interval(field.pose.lampRGB[k])));
  const { center, axes, radius, halfSize } = exactBoxGeometry(shape);
  const h = halfSize.map((v) => interval(divQ(subQ(v, radius), radius)));
  const eye = frame.eye.map(exact);
  const origin = axes.map((v) =>
    interval(
      divQ(
        dotQ(
          v,
          eye.map((a, k) => subQ(a, center[k])),
        ),
        radius,
      ),
    ),
  );
  const ray = [frame.base, frame.dx, frame.dy].map((row) => row.map(exact));
  const dirs = axes.map((v) => ray.map((r) => interval(divQ(dotQ(v, r), radius))));
  const gradients = axes.map((v) => v.map(interval));
  const features = field.incidence[id].solid.features
    .filter((f) => f.some((s) => s !== null))
    .map((f) => {
      const fixed = [],
        free = [];
      for (const [k, sign] of f.entries()) {
        if (sign === null) free.push(k);
        else {
          const s = Number(sign);
          fixed.push({ k, s, offset: sub(origin[k], mul([s, s], h[k])) });
        }
      }
      return { fixed, free, C: sub(norm2(fixed.map((a) => a.offset)), one) };
    });
  const worldRays = [0, 1, 2].map((k) => [frame.base[k], frame.dx[k], frame.dy[k]].map(interval));
  const eyeRanges = eye.map(interval),
    lamp = field.pose.lightPosition.map(interval);
  let row = -1,
    localIntercept,
    worldIntercept,
    last;
  const rowAt = (a, y) => add(a[0], mul(a[2], [y, y]));
  return (l, r, y) => {
    if (row !== y) {
      row = y;
      localIntercept = dirs.map((v) => rowAt(v, y));
      worldIntercept = worldRays.map((v) => rowAt(v, y));
    }
    const columns = [l, r];
    const d = dirs.map((v, k) => add(localIntercept[k], mul(v[1], columns)));
    function onFeature(feature) {
      const { fixed, free, C } = feature;
      let t, local;
      if (fixed.length === 1 && fixed[0].s) {
        const { k, s, offset } = fixed[0];
        const entering = s === 1 ? neg(d[k]) : d[k];
        if (entering[0] <= 0) return null;
        t = div(sub(s === 1 ? offset : neg(offset), one), entering);
        local = [[s, s]];
      } else {
        if (C[0] <= 0) return null;
        const B = dot(
          fixed.map((v) => v.offset),
          fixed.map((v) => d[v.k]),
        );
        if (B[1] >= 0) return null;
        const A = norm2(fixed.map((v) => d[v.k]));
        const disc = sub(square(B), mul(A, C));
        if (disc[0] <= 0 || A[0] <= 0) return null;
        t = div(C, add(neg(B), sqrt(disc)));
        local = fixed.map(({ k, offset }) => add(offset, mul(d[k], t)));
        if (fixed.some(({ s }, j) => (s > 0 ? local[j][0] < 0 : s < 0 && local[j][1] > 0))) return null;
      }
      if (!(t[0] > 0 && Number.isFinite(t[1]))) return null;
      for (const k of free) {
        const v = add(origin[k], mul(t, d[k]));
        if (v[0] < -h[k][0] || v[1] > h[k][0]) return null;
      }
      const n = [0, 1, 2].map((k) =>
        dot(
          local,
          fixed.map((v) => gradients[v.k][k]),
        ),
      );
      const delta = worldRays.map((v, k) =>
        sub(lamp[k], add(eyeRanges[k], mul(t, add(worldIntercept[k], mul(v[1], columns))))),
      );
      const height = dot(n, delta);
      if (height[1] <= 0) return base;
      const ds = norm2(delta),
        ns = norm2(n);
      if (!(ds[0] > 0 && ns[0] > 0)) return null;
      const flux = div([Math.max(0, height[0]), height[1]], mul(ds, sqrt(mul(ds, ns))));
      return base.map((v, k) => add(v, mul(flux, power[k])));
    }
    if (last) {
      const v = onFeature(last);
      if (v) return v;
    }
    for (const f of features)
      if (f !== last) {
        const v = onFeature(f);
        if (v) {
          last = f;
          return v;
        }
      }
    return null;
  };
}
