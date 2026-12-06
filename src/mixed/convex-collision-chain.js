// Positive contribution from every number of straight internal scattering
// flights in a convex homogeneous volume. Homothetic shells about the
// current collision cancel the inverse square. Their conditional moments
// close under composition, even though successive positions are correlated.
import { interval as I, add, mul, div, sqrt, beerEnclosure, pi } from '../elementary-interval.js';
import { flight } from './volume-collision-moments.js';
import { isotropicFlightSum, interiorDepth } from './isotropic-flight-sum.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0),
  fourPi = mul(I(4), pi);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const diff = (a, b) => a.map((v, j) => sub(v, b[j]));
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), zero);
const cross = (a, b) =>
  axes.map((j) => {
    const k = (j + 1) % 3,
      l = (j + 2) % 3;
    return sub(mul(a[k], b[l]), mul(a[l], b[k]));
  });
const sum = (v) => v.reduce(add, zero);
const positive = (x) => (Number.isFinite(x) && x > 0 ? x : 0);

// Divergence moments from oriented native edges. The origin shift keeps
// variance independent of a large world translation.
export function convexMoments(body) {
  const origin = body.faces[0].origin.map(I);
  const vertices = [...new Set(body.faces.flatMap((f) => f.points))].map((p) => diff(p.map(I), origin));
  let first = axes.map(() => zero),
    second = zero;
  for (const f of body.faces) {
    const a = diff(f.center.map(I), origin),
      points = f.points.map((p) => diff(p.map(I), origin));
    for (const [j, b] of points.entries()) {
      const c = points[(j + 1) % points.length],
        V = div(dot(a, cross(b, c)), I(6));
      const s = axes.map((k) => sum([a[k], b[k], c[k]]));
      first = first.map((x, k) => add(x, mul(V, div(s[k], I(4)))));
      const trace = sum([a, b, c, s].map((p) => dot(p, p)));
      second = add(second, mul(V, div(trace, I(20))));
    }
  }
  const mean = first.map((x) => div(x, body.volume));
  const variance = sub(div(second, body.volume), dot(mean, mean));
  const offsets = vertices.map((p) => diff(p, mean));
  const radius2 = Math.max(...offsets.map((p) => dot(p, p)[1]));
  if (!(variance[0] > 0 && Number.isFinite(radius2))) return;
  return { center: mean.map((v, j) => add(v, origin[j])), variance, offsets, radius2 };
}

// Given E|X-C|²<=B, draw U on the boundary with density
// (U-X).n/(3V), then Y=X+t(U-X). The joint reference density of t
// is proportional to exp(-sigma*R*t). Jensen acts on the log of the
// ENTIRE chain weight, so no independence of consecutive gaps is needed.
function transition(volume, variance, B, sigma, scattering) {
  const R2 = div(mul(I(5), add(variance, I(B))), I(3));
  const rate = mul(sigma, sqrt(I(R2[1])))[1];
  if (!(rate > 0 && Number.isFinite(rate))) return;
  const t = flight(I(rate), 1);
  if (!t.p) return;
  const Z = div(I(t.p), I(rate));
  const gain = div(mul(mul(mul(I(3), volume), scattering), Z), mul(fourPi, I(R2[1])))[0];
  const drift = sub(one, div(mul(I(4), t.mean), I(3)));
  const spread = div(mul(I(5), t.second), I(3));
  const a = add(sub(one, div(mul(I(8), t.mean), I(3))), spread);
  const b = mul(spread, variance);
  if (!(gain > 0 && gain < 1 && drift[0] >= 0 && drift[1] <= 1 && a[0] >= 0 && a[1] < 1)) return;
  return { gain, drift, a, b, next: add(mul(a, I(B)), b)[1] };
}
export function collisionChain(body, moments, sigma, scattering, index, source, kernel) {
  if (!moments || !(scattering > 0)) return;
  const { center, variance, offsets, radius2 } = moments;
  const step = (B) => transition(body.volume, variance, B, sigma, I(scattering));
  const location = source && diff(source.center, center);
  const initial = location ? Math.min(radius2, add(dot(location, location), I(source.variance))[1]) : radius2;
  const first = step(initial);
  if (!first) return;
  const repeat = step(Math.max(first.next, variance[1]));
  if (!repeat || repeat.next > Math.max(first.next, variance[1])) return;
  // Sum the geometric family starting after one intermediate collision.
  // Average its endpoint moments with the same geometric weights before
  // applying the convex final kernel.
  const q = I(repeat.gain),
    stop = sub(one, q);
  const drift = div(mul(stop, first.drift), sub(one, mul(q, repeat.drift)));
  const spread = div(add(mul(stop, I(first.next)), mul(q, repeat.b)), sub(one, mul(q, repeat.a)));
  const reduced = div(div(I(scattering), sigma), mul(fourPi, mul(fourPi, mul(I(index), I(index)))));
  const factor = mul(reduced, div(I(first.gain), stop));
  const diameter2 = mul(I(body.diameter), I(body.diameter))[1];
  function density(relative, extraVariance = zero, single = false) {
    const support = location
      ? -dot(location, relative)[0]
      : Math.max(...offsets.map((x) => -dot(x, relative)[0]));
    const distance2 = sum([
      single ? I(first.next) : spread,
      dot(relative, relative),
      extraVariance,
      mul(I(2), mul(single ? first.drift : drift, I(support))),
    ]);
    const r2 = I(Math.min(diameter2, distance2[1]));
    if (!(r2[0] > 0)) return 0;
    const beer = beerEnclosure(mul(sigma, sqrt(r2))[1]);
    return positive(mul(single ? mul(reduced, I(first.gain)) : factor, div(beer, r2))[0]);
  }
  const floor = Math.min(...offsets.map((p) => density(p)));
  const radial = source && (kernel ?? isotropicFlightSum(sigma, scattering));
  // Take one physical flight from the supplied collision distribution.
  // The remaining two or more flights dominate the screened Dirichlet
  // response inside a ball centered at the observation. The radial
  // second moment there is at most 3R²/10 (the unscreened value).
  function interior(p, variance, r2, weight) {
    if (!radial?.amplitude[0] || !(r2[0] > 0)) return 0;
    const delta = diff(p, source.center);
    const distance = add(add(dot(delta, delta), I(source.variance)), variance);
    const D = I(Math.min(diameter2, add(distance, mul(div(I(3), I(10)), r2))[1]));
    if (!(D[0] > 0)) return 0;
    const rate2 = mul(radial.rate, radial.rate);
    const mass = div(mul(I(radial.amplitude[0]), weight), add(I(6), mul(rate2, r2)));
    const beer = beerEnclosure(mul(sigma, sqrt(D))[1]);
    return positive(mul(mass, mul(reduced, div(beer, D)))[0]);
  }
  function meanAlong(p, d, t, length, depth) {
    const mean = diff(p, center).map((v, j) => add(v, mul(t.mean, d[j])));
    const variance = sub(t.second, mul(t.mean, t.mean));
    const old = density(mean, variance);
    if (!source || !(length > 0 && depth > 0 && t.p > 0)) return old;
    // Concavity of clearance gives a tent along the chord. Its square
    // has mean h²/3, weighted mean square 3h²/5 and axial variance L²/40.
    const L = I(length),
      h2 = mul(I(depth), I(depth)),
      half = mul(I(0.5), L);
    const mid = p.map((v, j) => add(v, mul(half, d[j])));
    const tau = mul(sigma, L);
    const beer = beerEnclosure(mul(I(0.5), tau)[1]);
    const probability = sub(one, beerEnclosure(Math.max(0, tau[1])))[1];
    const weight = div(mul(mul(tau, beer), h2), mul(I(3), I(probability)));
    const more = interior(mid, div(mul(L, L), I(40)), mul(div(I(3), I(5)), h2), weight);
    return Math.max(old, positive(add(I(density(mean, variance, true)), I(more))[0]));
  }
  function point(p) {
    const relative = diff(p, center),
      old = density(relative);
    if (!source) return old;
    const h = I(interiorDepth(body.faces, p)),
      r2 = mul(h, h);
    return Math.max(old, positive(add(I(density(relative, zero, true)), I(interior(p, zero, r2, r2)))[0]));
  }
  return { floor, meanAlong, point, first, repeat, drift, spread };
}
