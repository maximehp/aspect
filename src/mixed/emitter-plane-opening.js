// Receiver, pane and source projections share a convex transverse domain.
// The source itself is the nonsingular integration plane at the pane rim.
// Source intervals separated by actual screen planes have fixed corners.
// Each read evaluates the rectangle's four-corner irradiance expression.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { projectedApertureCorner } from './projected-aperture-primitive.js';

const sub = (a, b) => add(a, [-b[1], -b[0]]);
const square = (r) => {
  const a = [Math.max(0, r[0], -r[1]), Math.max(-r[0], r[1])];
  return mul(a, a);
};
export function emitterPlaneOpening(
  jset,
  k,
  sign,
  normal,
  emitter,
  obstacles,
  coating,
  sigma,
  plate,
  matched,
) {
  const axis = normal.findIndex((x) => x !== 0),
    facing = normal[axis];
  const material = axis === 2 ? undefined : jset[axis];
  const anchor = jset.map((j) => emitter.qbox[j].map(I));
  const gaps = [];
  for (const j of jset) {
    if (!obstacles.length || obstacles.some((o) => o.sh?.normal !== j)) continue;
    const cuts = obstacles.map((o) => I(o.sh.qbox[j][0])).sort((a, b) => a[0] - b[0]);
    let last = -Infinity;
    for (const cut of [...cuts, [Infinity, Infinity]]) {
      if (cut[0] > last) {
        const window = anchor.map((r, i) =>
          jset[i] === j
            ? [
                [Math.max(r[0][0], last), Math.max(r[0][1], last)],
                [Math.min(r[1][0], cut[0]), Math.min(r[1][1], cut[0])],
              ]
            : r,
        );
        if (window.every(([l, h]) => h[0] > l[1])) gaps.push({ j, lo: last, hi: cut[0], window });
      }
      last = Math.max(last, cut[1]);
    }
  }
  const first = Math.min(...obstacles.map((o) => mul(I(sign), o.box[k])[0]));
  function field(window, p, depth, airLength, e) {
    // Select an inscribed or enclosing slope rectangle uniformly over
    // interval-valued positions. The cosine horizon clips one endpoint.
    const uv = window.map(([lo, hi], i) => {
      const j = jset[i];
      const l = div(sub(lo, p[j]), depth)[1 - e],
        h = div(sub(hi, p[j]), depth)[e];
      return j !== material ? [l, h] : facing > 0 ? [Math.max(0, l), h] : [l, Math.min(0, h)];
    });
    if (uv.some(([l, h]) => h <= l)) return [0, 0, 0];
    let mass = I(0);
    for (const a of [0, 1])
      for (const b of [0, 1]) {
        const value = projectedApertureCorner(I(uv[0][a]), I(uv[1][b]), axis, facing);
        mass = a === b ? add(mass, value) : sub(mass, value);
      }
    const projected = Math.max(0, mul(I(0.5), mass)[e]);
    const ray = sqrt(add(I(1), add(square(uv[0]), square(uv[1]))));
    const transmission = matched ? I(1) : plate(ray);
    const travel = mul(I(airLength[e]), I(ray[1 - e]));
    return coating.map((rho, i) => {
      const tau = mul(sigma[i], travel);
      const beer = beerEnclosure(Math.max(0, tau[1 - e]))[e];
      return Math.max(0, mul(rho, mul(I(projected), mul(I(beer), I(transmission[e]))))[e]);
    });
  }
  return {
    gaps: gaps.length,
    read(p, depth, airLength, inside) {
      const high = field(anchor, p, depth, airLength, 1);
      if (!inside) return [[0, 0, 0], high];
      const safe =
        mul(I(sign), p[k])[1] < first
          ? anchor
          : gaps.find((g) => p[g.j][0] > g.lo && p[g.j][1] < g.hi)?.window;
      return [safe ? field(safe, p, depth, airLength, 0) : [0, 0, 0], high];
    },
  };
}
