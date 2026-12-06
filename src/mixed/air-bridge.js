// A clear segment between two facing elements admits a double cone of
// collisions. Use the angles at its two endpoints as the integration
// variables. This compares the entire positive transfer with the direct
// kernel, so the same factor applies to any nonnegative spatial drive.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (x) => mul(x, x);
const positive = (x) => Math.max(0, x);
const gap = (a, b) => (a === b ? 0 : sub(I(a), I(b))[0]);

// Each axis gives a signed gap at the endpoint and the midpoint.
// A convex combination with nonnegative endpoint gap separates the
// entire half hull, even when the separating direction changes between
// its two halves. Normalize only by the sum of the positive weights.
function halfClearance(rows, end) {
  let best = 0;
  for (const r of rows) {
    const x = r[end];
    if (x < 0) continue;
    best = Math.max(best, r[2]);
    if (!x) continue;
    for (const s of rows) {
      if (s[end] >= 0 || s[2] <= best) continue;
      const a = I(-s[end]),
        b = I(x);
      const sum = add(mul(a, I(r[2])), mul(b, I(s[2])));
      best = Math.max(best, div(sum, add(a, b))[0]);
    }
  }
  return best;
}
function obstacleRadius(A, B, o) {
  const rows = [];
  for (const j of axes) {
    for (const [x, y] of [
      [gap(o[j][0], A[j][1]), gap(o[j][0], B[j][1])],
      [gap(A[j][0], o[j][1]), gap(B[j][0], o[j][1])],
    ]) {
      rows.push([x, y, mul(I(0.5), add(I(x), I(y)))[0]]);
    }
  }
  return Math.min(halfClearance(rows, 0), halfClearance(rows, 1));
}
const dot = (x, y) => x.reduce((s, v, j) => add(s, mul(v, y[j])), I(0));
const norm = (x) =>
  sqrt(x.reduce((s, [l, h]) => add(s, [sq(I(Math.max(0, l, -h)))[0], sq(I(Math.max(-l, h)))[1]]), I(0)));

// A and B enclose the two physical supports. Unit normals point into
// air. The caller removes only the endpoint sheets themselves. Every
// other obstacle must be separated, including transparent interfaces.
export function airBridge(A, N, B, M, gas, obstacles, medium) {
  const d = B.map((x, j) => sub(x, A[j])),
    R = norm(d);
  if (!(R[0] > 0 && Number.isFinite(R[1]))) return;
  const a = dot(N, d),
    b = sub(I(0), dot(M, d));
  if (!(a[0] > 0 && b[0] > 0)) return;
  let diameter = Math.min(a[0], b[0]);
  for (const j of axes) {
    for (const [x, y] of [
      [gap(A[j][0], gas[j][0]), gap(B[j][0], gas[j][0])],
      [gap(gas[j][1], A[j][1]), gap(gas[j][1], B[j][1])],
    ]) {
      if (x < 0 || y < 0) return;
      diameter = Math.min(diameter, add(I(x), I(y))[0]);
    }
  }
  if (!(diameter > 0)) return;
  for (const o of obstacles) {
    diameter = Math.min(diameter, 2 * obstacleRadius(A, B, o));
    if (!(diameter > 0)) return;
  }
  const slope = I(positive(div(I(diameter), R)[0]));
  if (!slope[0]) return;
  const sec = sqrt(add(one, sq(slope))),
    cos = div(one, sec);
  const sin2 = div(sq(slope), add(one, sq(slope)));
  // Integral of each projected cosine over its endpoint angle is
  // axial*sin(theta)+transverse*(1-cos(theta)). The azimuthal mean
  // of the transverse product is half the transverse dot product.
  const axial = div(mul(a, b), sq(R));
  if (!(axial[0] > 0)) return;
  const transverse = add(one, div(dot(N, M), axial));
  const versine = div(sin2, add(one, cos));
  const angular = add(sin2, mul(I(0.5), mul(transverse, sq(versine))));
  const extra = mul(R, sub(sec, one));
  const radius = mul(R, mul(I(0.5), sqrt(sin2)));
  const reach = add(mul(I(0.5), R), radius);
  const radius3 = mul(sq(radius), radius),
    reach3 = mul(sq(reach), reach);
  const single = [],
    later = [];
  const ratio = axes.map((c) => {
    if (!medium.scattering[c]) {
      single.push(0);
      later.push(0);
      return 0;
    }
    const s = I(medium.scattering[c]),
      sigma = add(s, I(medium.absorption[c]));
    const survival = beerEnclosure(Math.max(0, mul(sigma, extra)[1]));
    const first = positive(mul(I(0.5), mul(s, mul(R, mul(angular, survival))))[0]);
    // All higher orders can stay in the inscribed ball. Average the
    // first and last projected heights separately over independent
    // ball positions. Every intermediate step has length <= 2r.
    const T = beerEnclosure(mul(I(2), mul(sigma, radius))[1]);
    const g = div(mul(s, mul(radius, T)), I(12));
    const seed = div(mul(mul(s, T), mul(radius3, sq(sq(R)))), mul(I(12), sq(reach3)));
    const tail = g[0] > 0 && g[1] < 1 ? positive(mul(seed, div(g, sub(one, g)))[0]) : 0;
    single.push(first);
    later.push(tail);
    return positive(add(I(first), I(tail))[0]);
  });
  return { ratio, single, later, diameter, slope: slope[0], distance: R, angular, extra };
}
