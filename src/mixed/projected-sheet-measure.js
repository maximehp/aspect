// The projected solid angle of one physical sheet, divided by 4*pi. Each
// oriented edge contributes its great-circle arc to the vector-area identity.
import { interval as I, add, mul, div, sqrt, angle, pi } from '../elementary-interval.js';
import { projectedStripUpper } from './projected-strip-bound.js';
import { addQ, subQ, mulQ, exact, crossQ, dotQ } from '../authored-scalar.js';
const dims = [0, 1, 2],
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => dims.reduce((s, j) => add(s, mul(a[j], b[j])), I(0));
const norm = (v) =>
  sqrt(
    v.reduce((s, x) => {
      const a = [Math.max(0, x[0], -x[1]), Math.max(-x[0], x[1])];
      return add(s, mul(a, a));
    }, I(0)),
  );
export function projectedSheetMeasure(chart) {
  const corners = [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ].map(([u, v]) =>
    dims.map((j) =>
      addQ(chart.center[j], addQ(mulQ(exact(u), chart.axisU[j]), mulQ(exact(v), chart.axisV[j]))),
    ),
  );
  const edges = corners.map((p, i) => corners[(i + 1) % 4].map((q, j) => I(subQ(q, p[j]))));
  const v = corners.map((p) => p.map(I));
  const normal = crossQ(chart.axisU, chart.axisV),
    magnitude = sqrt(I(dotQ(normal, normal)));
  const unit = normal.map((n) => div(I(n), magnitude));
  return (patch, axis, orientation) => {
    const delta = v.map((p) => p.map((x, j) => sub(x, patch[j])));
    const height = delta.map((p) => mul(I(orientation), p[axis]));
    const lo = Math.min(...height.map((h) => h[0])),
      hi = Math.max(...height.map((h) => h[1]));
    if (hi <= 0) return { cosine: [0, 0], fraction: 0 };
    const far = Math.max(...delta.map((p) => norm(p)[1]));
    const nearest = norm(
      dims.map((j) => [Math.min(...delta.map((p) => p[j][0])), Math.max(...delta.map((p) => p[j][1]))]),
    )[0];
    const cosine = [
      lo > 0 && far > 0 ? Math.max(0, div(I(lo), I(far))[0]) : 0,
      nearest > 0 ? Math.min(1, div(I(hi), I(nearest))[1]) : 1,
    ];
    const side = dot(unit, delta[0]),
      facing = mul(I(orientation), unit[axis]);
    const positive = side[1] >= 0 ? projectedStripUpper(lo, hi, facing) : 0;
    const negative = side[0] <= 0 ? projectedStripUpper(lo, hi, [-facing[1], -facing[0]]) : 0;
    const strip = Math.min(0.25, mul(I(0.25), I(Math.max(positive, negative)))[1]);
    if (lo < 0) return { cosine, fraction: strip };
    let area = I(0);
    for (let i = 0; i < 4; i++) {
      const a = delta[i],
        b = delta[(i + 1) % 4],
        e = edges[i];
      const cross = dims.map((j) => {
        const m = (j + 1) % 3,
          n = (j + 2) % 3;
        return sub(mul(a[m], e[n]), mul(a[n], e[m]));
      });
      const y = norm(cross);
      if (y[0] <= 0) return { cosine, fraction: strip };
      const arc = sub(mul(I(0.5), pi), angle(div(dot(a, b), y)));
      area = add(area, mul(div(cross[axis], y), arc));
    }
    const fraction = Math.min(strip, div(I(Math.max(-area[0], area[1])), mul(I(8), pi))[1]);
    return { cosine, fraction };
  };
}
