import { interval as I, add, mul, div, sqrt, pi, beerEnclosure, logRatio } from '../elementary-interval.js';
const zero = I(0),
  one = I(1),
  two = I(2);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (a) => mul(a, a),
  ratio = (a, b) => div(I(a), I(b));
const heightLoss = sub(one, logRatio(one, two, one));
const norm2 = (v) => v.reduce((s, x) => add(s, sq(x)), zero);
const survive = (t) => beerEnclosure(Math.max(0, t[1]))[0];

// The invariant marginal is symmetric and decreases away from each
// coordinate midplane. Hence E log H is at least its uniform counterpart.
// With H=h(1+u z), pair +/-z and use concavity in u² between 0 and 1.
// The uniform endpoint loss is 1-log(2), even at flush contact.
function heightFloor(h, center, widths) {
  const k = h.axis,
    m = mul(I(h.sign), sub(center[k], h.plane));
  if (!(m[0] > 0)) return 0;
  const u = div(widths[k], mul(two, m));
  const loss = mul(heightLoss, I(Math.min(1, sq(u)[1])));
  return mul(m, I(survive(loss)))[0];
}

// Move the resulting lower onto the existing last distance law over the
// whole stop. S=|x-old|²+variance. At its box projection z, S>=S0+|x-z|².
// The difference of squared distances is affine, <= A+2d|x-z|.
// The maximum of this ratio follows from a quadratic discriminant.
function compareDistance(box, old, next) {
  const z = box.map(([l, h], j) => I(Math.min(h, Math.max(l, old.mean[j][0]))));
  // For an interval centre, enclose its actual projection.
  for (const [j, [l, h]] of box.entries()) z[j][1] = Math.min(h, Math.max(l, old.mean[j][1]));
  const at = (f) => add(f.variance, norm2(z.map((v, j) => sub(v, f.mean[j]))));
  const base = at(old),
    A = sub(at(next), base);
  if (!(base[0] > 0 && old.variance[0] > 0 && next.variance[0] > 0)) return;
  const d2 = norm2(old.mean.map((v, j) => sub(v, next.mean[j])));
  const discriminant = add(sq(I(A[1])), mul(I(4), mul(I(d2[1]), I(base[0]))));
  const excess = div(add(I(A[1]), sqrt(discriminant)), mul(two, I(base[0])));
  const factor = I(Math.max(1, add(one, excess)[1]));
  const distance = sqrt(add(d2, sq(sub(sqrt(old.variance), sqrt(next.variance)))));
  return { distance, cube: mul(factor, sqrt(factor)) };
}

// Under uniform normalized volume let R=max_j |X_j-Y_j|/width_j.
// Use the symmetric comparison density w=1/R². Its integral Z=17/2.
// Normalize each row by m(X) and start at m/Z. Every adjacent pair
// then has density w/Z at every order. Undoing the normalization costs
// one factor m per interior visit, with geometric mean >= Z by Jensen.
// Joint log Jensen thus sums the entire geometric return using only the
// moments below. The comparison density is never sampled or stored.
export function stationaryAirExchange(air, a, b, volume, last, box, sigma, scatter) {
  const widths = air.map(([l, h]) => sub(I(h), I(l))),
    size = norm2(widths);
  const first = { mean: volume.mean, variance: mul(size, ratio(229, 3060)) };
  const align = compareDistance(box, last, first);
  if (!align) return;
  const heights = mul(I(heightFloor(a, first.mean, widths)), I(heightFloor(b, first.mean, widths)));
  const stepLength = sqrt(mul(size, ratio(46, 765)));
  const squareOverR2 = mul(size, ratio(82, 153));
  const channels = scatter.map((s, c) => {
    if (!s) return 0;
    const start = mul(volume.mass, div(I(s), mul(I(4), pi)));
    const step = div(mul(mul(start, I(8.5)), I(survive(mul(sigma[c], stepLength)))), squareOverR2)[0];
    if (!(step > 0 && step < 1)) return 0;
    const returns = div(I(step), sub(one, I(step)));
    const transfer = div(I(survive(mul(sigma[c], align.distance))), align.cube);
    const gain = mul(mul(start, heights), mul(returns, transfer))[0];
    return Number.isFinite(gain) ? Math.max(0, gain) : 0;
  });
  return { first, channels };
}
