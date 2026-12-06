// Uniform solid-angle and projected-solid-angle bounds of a finite planar
// pupil on a whole receiving domain. A restricted pupil can have any shape.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => axes.reduce((v, j) => add(v, mul(a[j], b[j])), I(0));
const distance = (v) => Math.max(0, v[0], -v[1]);
// Common direction of the two positive cosines. Also bounds the
// projected hemisphere fraction by integrating over the facing lune.
export function facingFraction(alignment) {
  return Math.min(1, Math.max(0, mul(I(0.5), add(I(1), I(alignment)))[1]));
}
// With normal separation H and donor cosine y, r=H/y. The projected
// density times pi*H² is bounded by c*y^4 + y³*sqrt(1-y²), c the
// signed alignment. The second term peaks at y²=3/4. This bound is
// sharp for perpendicular sheets regardless of the observation depth.
export function normalDensity(alignment, height) {
  if (!(height > 0)) return Infinity;
  const transverse = 0.324759526419165; // upward bound for 3 sqrt(3)/16
  const value = Math.min(1, add(I(Math.max(0, alignment)), I(transverse))[1]);
  const denominator = mul(pi, mul(I(height), I(height)));
  return denominator[0] > 0 ? div(I(value), denominator)[1] : Infinity;
}
export function finitePupilMeasure(pupil, cell, normal, fraction = 1) {
  if (!(fraction > 0)) return 0;
  const delta = pupil.box.map((b, j) => sub(b, cell[j]));
  const h = dot(
    pupil.unit,
    pupil.origin.map((x, j) => sub(x, cell[j])),
  );
  const height = distance(h);
  const area = mul(I(pupil.area), I(fraction));
  const d2 = delta.reduce((s, v) => add(s, mul(I(distance(v)), I(distance(v)))), I(0))[0];
  let cap = 1,
    joint = 1;
  if (normal) {
    // The same direction supplies both projected cosines. For unit
    // normals u,v their product is at most (1+u.v)/2, the largest
    // eigenvalue of their symmetric outer product.
    const a = dot(normal, pupil.unit);
    const alignment = h[0] > 0 ? a[1] : h[1] < 0 ? -a[0] : Math.max(a[1], -a[0]);
    joint = facingFraction(alignment);
  }
  if (height > 0) {
    // At fixed normal distance and area, a centred disc subtends the
    // most solid angle. Among directions of that measure a centred cap
    // collects the most positive cosine for any receiving orientation.
    const f = Math.min(1, div(area, add(area, mul(pi, mul(I(height), I(height)))))[1]);
    if (normal) {
      cap = Math.min(f, joint);
    } else {
      const x = sqrt([Math.max(0, sub(I(1), I(f))[0]), 1]);
      cap = Math.min(0.5, div(I(f), mul(I(2), add(I(1), x)))[1]);
    }
  }
  if (!(d2 > 0)) return cap;
  const source = Math.max(-h[0], h[1]),
    receiver = normal ? dot(normal, delta)[1] : Infinity;
  if (receiver <= 0) return 0;
  const short = Math.min(source, receiver),
    long = Math.max(source, receiver);
  if (normal) joint = Math.min(joint, div(mul(I(source), I(receiver)), I(d2))[1]);
  if (short * short < d2 && long * long > d2) joint = Math.min(joint, div(I(short), sqrt(I(d2)))[1]);
  const measure = normal ? pi : mul(I(4), pi);
  return Math.min(cap, div(mul(area, I(joint)), mul(I(d2), measure))[1]);
}
