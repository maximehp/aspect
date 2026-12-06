// Harmonic projection onto the inward diameter of a clear tangent ball.
// No source samples. See mixed-excursions.md for the positive measure.
import { interval as I, add, mul, div, sqrt, beerEnclosure, pi } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (k, x) => mul(I(k), x);
const square = (x) => {
  const a = Math.max(-x[0], x[1]);
  return mul(I(a), I(a));
};
const mean = div(I(3), I(5)),
  variance = sub(div(I(16), I(35)), mul(mean, mean));
export function tangentAir(r, dest, cell, color, sigma, scatter, work) {
  const { p, stop } = dest,
    a = p.a,
    s = p.sign,
    axis = r.axis,
    box = r.volume;
  if (!p.uv.every((j) => stop[j][0] <= cell[j][0] && cell[j][1] <= stop[j][1])) return;
  // A real gap can separate gas and receiver. Remove the missing
  // spherical cap even when it is only one coordinate ulp thick.
  const gap = Math.max(0, scale(s, sub(I(box[a][s > 0 ? 0 : 1]), I(p.plane)))[1]);
  let R = scale(0.5, scale(s, sub(I(box[a][s > 0 ? 1 : 0]), I(p.plane))))[0];
  for (const j of p.uv)
    R = Math.min(R, sub(I(cell[j][0]), I(box[j][0]))[0], sub(I(box[j][1]), I(cell[j][1]))[0]);
  if (!(R > 0)) return;
  const x = cell.slice();
  x[a] = I(p.plane);
  let height = scale(r.p.sign, sub(x[axis], I(r.p.plane)));
  let loss = I(0);
  if (gap) {
    const reach = sqrt(scale(2, mul(I(R), I(gap))));
    const h = sub(height, reach)[0];
    if (!(h > 0)) return;
    // |z-x|²<=2R gap. Along each collecting direction the
    // projected length of the missing interval is at most gap.
    loss = div(I(gap), scale(2, square(I(h))));
    if (work) work.caps = (work.caps ?? 0) + 1;
  }
  if (a === axis) height = sub(height, I(R));
  if (!(height[0] > 0)) return;
  if (work) work.balls = (work.balls ?? 0) + 1;
  return r.local.map((f, c) => {
    if (!f || !scatter[c] || !color[c]) return 0;
    // Keep the source location correlated on both legs. Jensen in
    // squared axial distance and squared centre distance is joint
    // because both positive factors are log-convex and decreasing.
    let q = add(f.variance, mul(variance, square(I(R)))),
      d = f.variance;
    for (const j of [0, 1, 2]) {
      const y = j === axis ? I(r.p.plane) : f.mean[r.uv.indexOf(j)];
      const u = sub(x[j], y),
        v = j === a ? I(s * R) : I(0);
      q = add(q, square(add(u, mul(mean, v))));
      d = add(d, square(add(u, v)));
    }
    if (!(q[1] > 0 && d[1] >= 0)) return 0;
    if (work) work.roots = (work.roots ?? 0) + 2;
    const L = add(scale(3, I(R)), sqrt(I(d[1]))),
      T = beerEnclosure(mul(sigma[c], L)[1]);
    const numerator = scale(color[c], scale(scatter[c], scale(f.mass, mul(I(R), mul(height, T)))));
    const full = div(numerator, scale(3, mul(pi, mul(I(q[1]), sqrt(I(q[1]))))));
    const v = sub(full, div(scale(color[c], scale(scatter[c], scale(f.mass, loss))), pi))[0];
    return Number.isFinite(v) ? Math.max(0, v) : 0;
  });
}
