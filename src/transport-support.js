// Bounds on the measure of whole physical destinations. A positive separating
// distance also bounds the pair's true kernel in L², including its visibility jumps.
import { cross, dot, sub, unit } from './cpu-geometry.js';
export function opticalExtent(s, n) {
  return s.axes
    ? s.radius + s.axes.reduce((a, v, i) => a + Math.abs(dot(n, v)) * (s.halfSize[i] - s.radius), 0)
    : Math.abs(dot(n, s.axisU)) + Math.abs(dot(n, s.axisV));
}
export function opticalSupports(shapes, planes) {
  const area = shapes.map((s) => {
    if (!s.axes) return 4 * Math.hypot(...cross(s.axisU, s.axisV));
    const a = s.halfSize.map((v) => v - s.radius);
    return (
      8 * (a[0] * a[1] + a[1] * a[2] + a[2] * a[0]) + 4 * Math.PI * s.radius * (a[0] + a[1] + a[2] + s.radius)
    );
  });
  const axes = shapes.map((s) => s.axes ?? [unit(cross(s.axisU, s.axisV)), unit(s.axisU), unit(s.axisV)]);
  const normals = shapes.map((s, i) => (s.axes ? null : axes[i][0]));
  const pairs = shapes.map(() => []);
  for (let i = 0; i < shapes.length; i++)
    for (let j = 0; j < i; j++) {
      const left = shapes[i],
        right = shapes[j],
        d = sub(left.center, right.center);
      let gap = 0;
      const lines = [...axes[i], ...axes[j], d, ...axes[i].flatMap((a) => axes[j].map((b) => cross(a, b)))];
      for (const axis of lines) {
        const len = Math.hypot(...axis);
        if (!len) continue;
        const n = axis.map((v) => v / len),
          offset = Math.abs(dot(n, d)),
          x = opticalExtent(left, n),
          y = opticalExtent(right, n);
        const guard =
          128 * Number.EPSILON * (1 + Math.hypot(...left.center) + Math.hypot(...right.center) + x + y);
        gap = Math.max(gap, offset - x - y - guard);
      }
      const coplanar = planes[i] != null && planes[i] === planes[j];
      const maxDensity = coplanar ? 0 : gap ? 1 / (Math.PI * gap * gap) : Infinity;
      pairs[i][j] = pairs[j][i] = { gap, maxDensity };
    }
  const capacity = pairs.map((row, i) =>
    Float64Array.from(shapes, (_, j) =>
      i === j
        ? 0
        : Math.min(
            1,
            normals[i] && normals[j]
              ? (1 + Math.abs(dot(normals[i], normals[j]))) / 2 + 64 * Number.EPSILON
              : 1,
            area[j] * row[j].maxDensity * (1 + 128 * Number.EPSILON),
          ),
    ),
  );
  return { pairs, area, capacity, normals };
}
// Optimize the allowed cosine measure, with zero for open or unused directions.
export function allocatedMass(order, capacities, groups, limits) {
  let fraction = 1;
  const remaining = limits?.slice();
  const masses = new Float64Array(capacities.length);
  for (const j of order) {
    const m = Math.min(fraction, capacities[j], remaining ? remaining[groups[j]] : 1);
    if (remaining) remaining[groups[j]] -= m;
    masses[j] = m;
    fraction -= m;
    if (fraction <= 0) break;
  }
  return masses;
}
export function incidentCeiling(order, capacities, values, fraction = 1) {
  let sum = 0;
  for (const j of order) {
    const m = Math.min(fraction, capacities[j]);
    if (m > 0) sum += m * values.get(j);
    fraction -= m;
    if (fraction <= 0) break;
  }
  return sum;
}

// Each plane has independent outgoing traces on its two sides. A finite
// source can occupy both sides of a different supporting plane.
export function sidedCapacity(supports, halfspaces) {
  const N = halfspaces.length;
  return Array.from({ length: 2 * N }, (_, a) => {
    const i = a >> 1,
      si = a % 2,
      ni = supports.normals[i],
      row = new Float64Array(2 * N);
    if (!ni && si) return row;
    for (let j = 0; j < N; j++) {
      if (i === j || (ni && !halfspaces[i][si].includes(j))) continue;
      const nj = supports.normals[j];
      for (let sj = 0; sj < (nj ? 2 : 1); sj++) {
        if (nj && !halfspaces[j][sj].includes(i)) continue;
        const cap = ni && nj ? (1 - (si === sj ? 1 : -1) * dot(ni, nj)) / 2 + 64 * Number.EPSILON : 1;
        row[2 * j + sj] = Math.min(cap, supports.capacity[i][j]);
      }
    }
    return row;
  });
}
