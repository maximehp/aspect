// Project the collision measure onto an extrusion axis. For |u|>1/n
// every lateral encounter is totally reflecting and leaves axial speed
// unchanged. Discard cap encounters. Jensen with density du/(u log n)
// gives the lower kernel A exp(-b |x-y|) for another isotropic reset.
import { interval as I, add, mul, div, sqrt, pi, logRatio } from '../elementary-interval.js';
import { robinRenewal, decay as exp } from './robin-renewal.js';
const zero = I(0),
  one = I(1),
  two = I(2);
const neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y));
const sq = (x) => mul(x, x),
  dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const diff = (a, b) => a.map((x, j) => sub(x, b[j]));

const positive = (x) => (Number.isFinite(x) && x > 0 ? x : 0);
// Applying b²-d²/dx² gives a Robin Green function with rate k.
// Both factors below use decaying exponentials even at high optical depth.
export function axialResolvent(H, sigma, scattering, index) {
  if (!(H[0] > 0 && index > 1 && scattering > 0 && sigma[0] > 0)) return;
  const n = I(index),
    width = sub(n, one),
    log = logRatio(one, n, width);
  const A = mul(mul(I(scattering), I(0.5)), log),
    b = mul(sigma, div(width, log));
  const response = robinRenewal(H, A, b);
  if (!response) return;
  const { k, E, v, density, mass } = response;
  if (!(mass[0] > 0 && Number.isFinite(mass[1]))) return;
  // At x=0 the density is proportional to exp(-ky)+v exp(-k(H-y)).
  const edge = div(mul(H, E), sub(one, E));
  const mean = sub(div(one, k), edge);
  const second = sub(div(two, sq(k)), mul(edge, add(H, div(two, k))));
  const shift = sub(H, mul(two, mean)),
    mix = div(v, add(one, v));
  const first = add(mean, mul(mix, shift)),
    square = add(second, mul(H, mul(mix, shift)));
  // The normalized Green rows are ordered by likelihood ratio. Folding
  // about H/2 gives the same ordering for distance to the middle (a
  // Neumann endpoint there). Thus the extreme first and centered second
  // moments occur at caps. The farther cap maximizes both terms in the
  // expected squared distance to z.
  function distance2(z) {
    const cost = (t) => add(square, mul(t, sub(t, mul(two, first))));
    return Math.min(sq(H)[1], Math.max(cost(z)[1], cost(sub(H, z))[1]));
  }
  // Mark one step by its squared transverse travel. Its conditional
  // tangent squared is largest at zero separation (density du/u).
  // The squared axial jump is bounded in mean by an uncut exponential.
  // Summing every position of the mark gives (I+R) J (I+R)1.
  // Bound the last factor by b/(b-2A), then use (I+R)K=R.
  const slope = sub(div(mul(width, add(n, one)), mul(two, log)), one);
  const drift = mul(slope, div(two, sq(k)))[1];
  return { H, A, b, k, mass, first, square, drift, density, distance2 };
}
export function axialCollisions(body, axes, sigma, scattering, index) {
  if (!(index > 1 && scattering > 0)) return [];
  const vertices = [...new Set(body.faces.flatMap((f) => f.points))].map((p) => p.map(I));
  const diameter2 = sq(I(body.diameter))[1];
  const reduced = div(div(I(scattering), sigma), sq(mul(mul(I(4), pi), I(index))));
  const laws = [];
  for (const { origin, normal: n, half } of axes) {
    const depth = (p) => dot(diff(origin, p), n);
    const H = mul(two, half);
    const law = axialResolvent(H, sigma, scattering, index);
    if (!law) continue;
    const weight = mul(reduced, law.mass);
    // End with a straight flight to any position. The transverse
    // distribution is unknown but supported on the same convex section.
    function price(upper) {
      const D = I(Number.isFinite(upper) && upper > 0 ? Math.min(diameter2, upper) : diameter2);
      return positive(mul(weight, div(exp(mul(sigma, sqrt(D))), D))[0]);
    }
    function transverse2(p, q) {
      const d = diff(p, q),
        h = dot(d, n),
        t = d.map((x, i) => sub(x, mul(h, n[i])));
      return dot(t, t);
    }
    function bound(p, variance = zero) {
      const transverse = Math.max(...vertices.map((v) => transverse2(p, v)[1]));
      return price(add(variance, add(I(transverse), I(law.distance2(depth(p)))))[1]);
    }
    // At a side reflection the derivative of squared distance to any
    // interior transverse target can only decrease. Uniform azimuth
    // cancels the initial linear term even conditional on the full axial
    // history. Reverse the entire sequence for the other comparison.
    function from(source, reverse = false) {
      const a = I(law.distance2(depth(source.center)));
      return (p, variance = zero) => {
        const b = I(law.distance2(depth(p)));
        const base = add(add(transverse2(source.center, p), I(law.drift)), add(variance, I(source.variance)));
        return price(add(base, reverse ? a : b)[1]);
      };
    }
    // The squared-distance majorant is convex before the diameter cap.
    // Its global maximum occurs at an authored vertex.
    const floor = Math.min(...vertices.map((p) => bound(p)));
    laws.push({ law, depth, bound, from, floor });
  }
  return laws;
}
