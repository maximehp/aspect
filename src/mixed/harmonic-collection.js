// Positive harmonic projection of all emitting faces onto one inward
// diameter. The collecting pole can be outside the gas. See mixed-excursions.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const O = I(0),
  E = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (s, a) => mul(I(s), a);
const norm = (x) => dot(x, x),
  dot = (x, y) => x.reduce((s, v, j) => add(s, mul(v, y[j])), O);
const positive = (x) => (Number.isFinite(x[0]) ? Math.max(0, x[0]) : 0);
const mass = div(scale(4, pi), I(3));
// u=t² under density 3(1+t²)/4.
const moment = [E, ...[1, 2, 3].map((k) => div(I(3 * (k + 1)), I((2 * k + 1) * (2 * k + 3))))];
export function collectingBall(p, box, cell) {
  const { a, sign: s, plane } = p;
  const gap = Math.max(0, scale(s, sub(I(box[a][s > 0 ? 0 : 1]), I(plane)))[1]);
  const end = scale(s, sub(I(box[a][s > 0 ? 1 : 0]), I(plane)));
  let R = scale(0.5, sub(end, I(gap)))[0];
  for (const j of p.uv)
    R = Math.min(R, sub(I(cell[j][0]), I(box[j][0]))[0], sub(I(box[j][1]), I(cell[j][1]))[0]);
  if (!(R > 0)) return;
  const r = I(R),
    L = add(I(gap), r),
    ratio = div(r, L),
    reach = mul(r, ratio);
  const x = cell.slice();
  x[a] = add(I(plane), scale(s, L));
  return { a, x, y: scale(-s, reach), weight: mul(mass, mul(reach, ratio)), travel: add(L, r), r };
}
// Along X+uY, M is affine and D=M|x|²+X'QX is cubic.
// Contract the true receiving measure before the inverse power.
export function collectHarmonic(law, b, sigma) {
  const { x, y, a } = b,
    j = a + 1,
    X = [E, ...x],
    m = dot(law.m, X),
    n = mul(law.m[j], y);
  const M = add(m, mul(moment[1], n));
  if (!(M[0] > 0)) return 0;
  const q = law.d,
    v = q.map((row) => dot(row, X)),
    u = norm(x),
    w = scale(2, mul(x[a], y)),
    z = mul(y, y);
  const d0 = add(mul(m, u), dot(X, v));
  const d1 = add(
    add(mul(n, u), mul(m, w)),
    mul(
      y,
      add(
        v[j],
        dot(
          X,
          q.map((row) => row[j]),
        ),
      ),
    ),
  );
  const d2 = add(mul(n, w), mul(z, add(m, q[j][j])));
  const d3 = mul(n, z);
  const D = div(dot([d0, d1, d2, d3], moment), M);
  if (!(D[1] > 0 && Number.isFinite(D[1]))) return 0;
  // Any point in the ball is within 2R of any point of the
  // diameter. Either this triangle bound or the prism diameter
  // applies to the complete incoming segment.
  const d = sqrt(I(D[1])),
    initial = add(d, scale(2, b.r));
  // E[H |C-Y|²] uses the same tilted source density as D.
  const centre = div(add(mul(M, u), add(dot(X, v), mul(moment[1], mul(y, v[j])))), M);
  const via = centre[1] >= 0 ? add(b.r, sqrt(I(centre[1])))[1] : Infinity;
  const path = add(b.travel, I(Math.min(law.diameter[1], initial[1], via)));
  const first = div(mul(M, beerEnclosure(mul(sigma, path)[1])), mul(I(D[1]), d));
  // Includes the affine comparison used by the independent control.
  const next = add(dot(law.following, X), mul(moment[1], mul(y, law.following[j])));
  const more = mul(I(positive(next)), beerEnclosure(mul(sigma, b.travel)[1]));
  return positive(mul(b.weight, add(first, more)));
}
