// After the first mirror visit, every absorption at either matte spends
// the same initial reflected power. Bound the next clear, scattered and
// mirror-mediated donation from those actual emitted area integrals.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { volumeCollisionResponse } from './volume-collision-response.js';
const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const near = (r) => Math.max(0, r[0], -r[1]);
const threeRoot3 = div(mul(I(3), sqrt(I(3))), mul(I(16), pi))[1];

export function matteArrivalDensity(d, other, cell) {
  const height = mul(I(other.sign), sub(cell[other.axis], I(other.qbox[other.axis][0])));
  const receives = mul(I(d.sign), sub(other.box[d.axis], I(d.qbox[d.axis][0])));
  // For perpendicular surfaces the local kernel is hy/[pi(h²+y²+z²)²].
  // Its maximum over y occurs at sqrt((h²+z²)/3).
  const parallel = d.axis === other.axis;
  const h = Math.max(0, height[0]);
  const r2 = cell.reduce((s, v, j) => {
    const distance = I(near(sub(v, other.box[j])));
    return add(s, mul(distance, distance));
  }, I(0));
  const inverseSquare = r2[0] > 0 ? div(I(1), mul(pi, I(r2[0])))[1] : Infinity;
  const density =
    height[1] <= 0 || receives[1] <= 0
      ? 0
      : Math.min(inverseSquare, !parallel && h > 0 ? div(I(threeRoot3), mul(I(h), I(h)))[1] : Infinity);
  return density;
}
export function mirrorArrivalFraction(d, cell, box, n, origin, area) {
  const facing = Math.max(0, mul(I(d.sign), sub(box[d.axis], I(d.qbox[d.axis][0])))[1]);
  const mirrorHeight = cell.reduce((s, v, j) => add(s, mul(n[j], sub(v, origin[j]))), I(0));
  const minHeight = I(near(mirrorHeight));
  const separation = cell.reduce((s, v, j) => {
    const gap = I(near(sub(v, box[j])));
    return add(s, mul(gap, gap));
  }, I(0));
  const square = Math.max(mul(minHeight, minHeight)[0], separation[0]);
  const mirror = !facing
    ? 0
    : square > 0
      ? Math.min(
          1,
          div(I(area), mul(pi, I(square)))[1],
          div(
            mul(I(area), mul(I(facing), I(Math.max(-mirrorHeight[0], mirrorHeight[1])))),
            mul(pi, mul(I(square), I(square))),
          )[1],
        )
      : 1;
  return mirror;
}

export function reflectedMatteFeedback(domains, settled, area, firstPower, air, med, diameter, rho) {
  const peak = axes.map((c) => Math.max(...settled.map((v) => v[1][c])));
  const height = axes.map((c) => {
    if (!peak[c]) return 0;
    const lo = Math.min(...settled.map((v) => v[1][c]));
    const union = air.dot === 1 ? 0.5 : air.dot === -1 ? 1 : 0.75;
    return plus(times(union, lo), times(0.5, Math.max(0, sub(I(peak[c]), I(lo))[1])));
  });
  const volume = axes.map((c) => {
    if (!firstPower[c] || !height[c] || !air.albedo[c]) return 0;
    const separate = plus(times(area[0][c], air.loss[0][c]), times(area[1][c], air.loss[1][c]));
    const price = Math.max(
      ...domains.map((d, s) => {
        const loss = sub(I(1), I(d.color[c]))[0];
        return loss > 0 ? div(I(times(d.color[c], air.loss[s][c])), I(loss))[1] : Infinity;
      }),
    );
    const joint = times(div(I(firstPower[c]), pi)[1], price);
    return Math.min(
      air.body,
      div(I(Math.min(separate, joint)), mul(I(4), mul(I(height[c]), air.sigma[c])))[1],
    );
  });
  const kernel = volumeCollisionResponse(med.scattering, med.absorption, air.body, volume);
  if (!kernel) return;
  return function collect(d, gains, access) {
    const boundary = add(I(med.center[d.axis]), mul(I(d.sign), I(med.half[d.axis])));
    const h = Math.max(0, mul(I(d.sign), sub(boundary, I(d.qbox[d.axis][0])))[1]);
    const scatter = kernel
      .matteGain(0, h, h, diameter, false)
      .map((v, c) => times(d.color[c], times(air.albedo[c], times(height[c], v))));
    const mirror = axes.map((c) => times(d.color[c], times(rho[c], peak[c])));
    const areaDensity = area.map((row) => axes.map((c) => times(d.color[c], row[c])));
    const clear = gains.map((row, i) => axes.map((c) => times(row[c], settled[i][1][c])));
    const passive = peak.map((v, c) => times(d.color[c], v));
    return ({ densities, mirror: projected }, clearCaps) =>
      axes.map((c) => {
        const throughMirror = access
          ? times(mirror[c], Math.min(access.access[c], plus(projected, access.volume[c])))
          : 0;
        const flight = areaDensity.reduce(
          (v, row, i) =>
            plus(v, Math.min(clear[i][c], times(row[c], densities[i]), clearCaps?.[i]?.[c] ?? Infinity)),
          0,
        );
        return Math.min(passive[c], plus(flight, plus(scatter[c], throughMirror)));
      });
  };
}
