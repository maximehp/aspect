// Density of all straight isotropic returns starting with TWO flights.
// Coordinates are metres. A unit launch counts each surviving scattering
// event from the second onward. A boundary encounter ends this family.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure, logRatio } from '../elementary-interval.js';
const one = I(1),
  zero = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (x) => mul(x, x);
const pos = (x) => (Number.isFinite(x) && x > 0 ? x : 0);
const exp = (x) => [beerEnclosure(Math.max(0, x[1]))[0], beerEnclosure(Math.max(0, x[0]))[1]];
const norm = (v) =>
  sqrt(
    v.reduce((s, q) => {
      const h = [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
      return add(s, sq(h));
    }, zero),
  );
const distance = (a, b) => norm(a.map((x, j) => sub(x, b[j])));
const depth = (f, p) => f.normal.reduce((s, n, j) => add(s, mul(n, sub(I(f.origin[j]), p[j]))), zero);
export const interiorDepth = (faces, p) => Math.max(0, Math.min(...faces.map((f) => depth(f, p)[0])));
// Bracket atanh(k)/k=1/c. Native arithmetic only proposes the bracket.
// Verify both ends with the monotone log identity before using the pole.
function pole(c) {
  if (c[0] === 1) return { k: zero, A: I(3) };
  const bisect = (v) => {
    let l = 0,
      h = 1;
    for (let i = 0; i < 54; i++) {
      const m = (l + h) / 2;
      if (v * Math.atanh(m) < m) l = m;
      else h = m;
    }
    return h;
  };
  const l = Math.max(0, bisect(c[1]) - 1e-7),
    h = Math.min(1, bisect(c[0]) + 1e-7);
  const test = (t) => {
    const x = I(t),
      v = mul(I(2), x);
    return sub(mul(c, logRatio(sub(one, x), add(one, x), v)), v);
  };
  if (h >= 1 || (l > 0 && test(l)[1] > 0) || !(test(h)[0] > 0)) return;
  const k = [l, h],
    u = sq(k),
    gap = sub(one, u);
  // The derivative magnitude has coefficients (j+1)/(2j+3).
  const third = div(one, I(3)),
    derivative = add(third, mul([third[0], 0.5], div(u, gap)));
  let A = div(one, mul(sq(c), derivative));
  const exact = div(mul(I(2), u), sub(div(sq(c), gap), c));
  if (exact[0] > 0) A = [Math.max(A[0], exact[0]), Math.min(A[1], exact[1])];
  return { k, A };
}
// The free collision resolvent minus its first flight has a heat-time
// density between two multiples of exp(-k² time).
// No spectral terms are selected by tolerance.
export function isotropicFlightSum(sigma, scattering) {
  if (!(scattering > 0 && sigma[0] > 0 && Number.isFinite(sigma[1]))) return;
  const c = div(I(scattering), sigma);
  c[1] = Math.min(1, c[1]);
  if (c[0] > 1) return;
  const p = pole(c),
    C = mul(c, div(sq(pi), I(4)));
  let low = 0,
    high = 3,
    k = [0, 1];
  if (p) {
    k = p.k;
    const negative = c[0] >= div(I(8), sq(pi))[1] ? sub(p.A, C) : sub(I(3), div(sq(pi), I(4)));
    low = pos(sub(p.A, negative)[0]);
    high = add(C, negative)[1];
  }
  const rate = mul(k, sigma),
    scale = mul(c, sq(sigma));
  const amplitude = mul(scale, [low, high]);
  const radial = div(amplitude, mul(I(4), pi));
  const atten = (lambda, r) => exp(mul(I(lambda), r));
  function distances(faces, x, y) {
    const r = distance(x, y);
    return {
      r,
      images: faces.map((f) => {
        const a = depth(f, x),
          b = depth(f, y);
        return sqrt(add(sq(r), mul(I(4), mul(a, b))));
      }),
    };
  }
  function point(faces, x, y) {
    const { r, images } = distances(faces, x, y);
    const upper = r[0] > 0 ? div(mul(I(radial[1]), atten(rate[0], r)), r)[1] : Infinity;
    if (!(r[0] > 0 && low)) return [0, upper];
    const kernel = (d) => div(atten(rate[1], d), d);
    const free = kernel(r);
    let lower = images.reduce((s, d) => sub(s, kernel(d)), free)[0];
    // The centered Dirichlet ball has Green factor sinh(k(R-r))/sinh(kR).
    const R = Math.max(interiorDepth(faces, x), interiorDepth(faces, y));
    if (Number.isFinite(R) && R > r[1]) {
      const gap = sub(I(R), r);
      const ratio = div(sub(one, atten(2 * rate[1], gap)), sub(one, atten(2 * rate[1], I(R))));
      const simple = mul(div(gap, I(R)), atten(rate[1], I(R)));
      lower = Math.max(Number.isFinite(lower) ? lower : 0, div(simple, r)[0], pos(mul(free, ratio)[0]));
    }
    return [pos(mul(I(radial[0]), I(lower))[0]), upper];
  }
  // Integrate 1/(4 pi r) over an actual spherical observation.
  function potential(d, a) {
    const outside = (t) => div(mul(sq(a), a), mul(I(3), I(t)));
    const inside = (t) => sub(mul(I(0.5), sq(a)), div(sq(I(t)), I(6)));
    const at = (t) => (t > a[0] ? outside(t) : inside(t));
    return [at(d[1])[0], at(Math.max(0, d[0]))[1]];
  }
  // Scaled spherical mean of exp(k n.x), with the leading exponential
  // removed. The elementary integral also bounds cancellation at zero.
  function mean(t) {
    const twice = mul(I(2), t),
      e = exp(twice),
      q = div(sub(one, e), twice);
    return [Math.max(e[0], pos(q[0])), q[1] > 0 ? Math.min(1, q[1]) : 1];
  }
  function screened(lambda, a) {
    const k = I(lambda),
      v = mul(k, a),
      e = exp(mul(I(2), v));
    const volume = div(mul(sq(a), a), I(3));
    const b = div(add(sub(v, one), mul(add(v, one), e)), mul(I(2), mul(sq(k), k)));
    const mass = [Math.max(0, pos(b[0])), b[1] > 0 ? Math.min(volume[1], b[1]) : volume[1]];
    function at(t) {
      const u = mul(k, I(t));
      if (t > a[0]) return div(mul(exp(sub(u, v)), mass), I(t));
      return div(sub(one, mul(add(one, v), mul(exp(sub(v, u)), mean(u)))), sq(k));
    }
    function integral(d) {
      const rough = mul(potential(d, a), exp(mul(k, [Math.max(0, sub(d, a)[0]), add(d, a)[1]])));
      const lo = at(d[1])[0],
        hi = at(Math.max(0, d[0]))[1];
      return [Math.max(rough[0], pos(lo)), hi > 0 ? Math.min(rough[1], hi) : rough[1]];
    }
    function correction(d, R) {
      const t = mul(k, I(R)),
        u = mul(k, d);
      return div(mul(mass, mul(mean(u), exp(sub(mul(I(2), t), add(u, v))))), mul(I(R), mean(t)));
    }
    return { integral, correction };
  }
  function ball(faces, x, y, radius) {
    if (!(radius > 0 && radius <= interiorDepth(faces, y))) return;
    const a = I(radius),
      { r, images } = distances(faces, x, y);
    const far = add(r, a),
      law = screened(rate[1], a),
      free = law.integral(r);
    const upper = screened(rate[0], a).integral(r)[1];
    let lower = free;
    for (const d of images) lower = sub(lower, law.integral(d));
    const R = interiorDepth(faces, x);
    let best = pos(lower[0]);
    if (Number.isFinite(R) && far[1] <= R) {
      best = Math.max(best, pos(sub(free, law.correction(r, R))[0]));
    }
    return mul(amplitude, [best, upper]).map((v) => Math.max(0, v));
  }
  return { rate, amplitude, point, ball };
}
