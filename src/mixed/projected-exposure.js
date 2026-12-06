// A continuous positive exposure w(t) on the donor. After integration
// along its longitudinal coordinate, the projected kernel is (b-a)/Q,
// Q=(H²+a+(t-X)²)(H²+b+(t-X)²). For every affine p,
// integral w/Q >= (integral w p)^2 / integral w Q p².
// Only the proposed tilt uses ordinary arithmetic. Certify both integrals.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
const zero = I(0),
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  scale = (a, x) => mul(a, I(x));
const mid = (q) => (q[0] + q[1]) / 2;
function square(q) {
  const r = [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
  return mul(r, r);
}
const cache = new WeakMap();
function prepare(edges) {
  const origin = mid([edges[0].p[0], edges.at(-1).p[1]]);
  const m = Array(7).fill(zero);
  for (const { p, c } of edges) {
    const x = sub(p, I(origin));
    const a = add(c[0], scale(add(c[1], scale(c[2], origin)), origin));
    const b = add(c[1], scale(c[2], 2 * origin));
    let v = x;
    for (let j = 0; j < m.length; j++) {
      const polynomial = add(div(a, I(j + 1)), mul(x, add(div(b, I(j + 2)), mul(x, div(c[2], I(j + 3))))));
      m[j] = add(m[j], mul(v, polynomial));
      v = mul(v, x);
    }
  }
  return { origin, m };
}
function cost(m, x, d, e) {
  const t = square(x),
    l = add(t, d),
    r = add(t, e),
    sum = add(l, r);
  const q = [mul(l, r), scale(mul(x, sum), 2), add(sum, scale(t, 4)), scale(x, 4), one];
  return [0, 1, 2].map((j) => q.reduce((s, v, i) => add(s, mul(v, m[i + j])), zero));
}
export function prepareProjection(edges) {
  if (!cache.has(edges)) cache.set(edges, prepare(edges));
  return cache.get(edges);
}
export function projectedExposure(edges, X, H, a, b) {
  if (!(H[0] > 0)) return;
  const { origin, m } = prepareProjection(edges);
  const height = square(I(H[1])),
    d = add(height, a),
    e = add(height, b);
  // For fixed p the denominator increases with H and is convex in X.
  // Its maximum over the whole receiving domain occurs at an endpoint.
  const left = cost(m, sub(I(origin), I(X[0])), d, e);
  const right = X[0] === X[1] ? left : cost(m, sub(I(origin), I(X[1])), d, e);
  return bound(m, left, right, sub(b, a), edges, X, e);
}
function bound(m, left, right, width, edges, X, e) {
  if (!(m[0][0] > 0 && width[0] > 0)) return;
  const [A, B, C] = left.map((v, i) => (mid(v) + mid(right[i])) / 2);
  const u = mid(m[0]),
    v = mid(m[1]);
  const slope = (A * v - B * u) / (C * u - B * v);
  function lower(k) {
    const numerator = square(add(m[0], scale(m[1], k)));
    const price = ([a, b, c]) => add(a, scale(add(scale(b, 2), scale(c, k)), k))[1];
    const den = Math.max(price(left), price(right));
    if (!(den > 0 && Number.isFinite(den))) return 0;
    const q = div(numerator, I(den))[0];
    return Number.isFinite(q) ? Math.max(0, q) : 0;
  }
  const value = Math.max(lower(0), Number.isFinite(slope) ? lower(slope) : 0);
  if (!value) return;
  // Under projected longitudinal weight the mean flight length is
  // the harmonic mean of sqrt(L),sqrt(R). For fixed R-L both endpoints
  // are increasing concave functions of Q=LR. Apply Jensen under w/Q,
  // where mean Q is at most integral(w)/value. Larger width reduces
  // the harmonic mean at fixed Q.
  const q = I(div(m[0], I(value))[1]),
    root = sqrt(q);
  const sum = sqrt(add(scale(q, 4), square(I(width[0]))));
  const mean = div(scale(root, 2), sqrt(add(sum, scale(root, 2))))[1];
  const far = sqrt(add(e, square(sub([edges[0].p[0], edges.at(-1).p[1]], X))))[1];
  const mass = mul(width, I(value))[0],
    length = Math.min(mean, far);
  if (mass > 0 && Number.isFinite(mass + length)) return { mass, length };
}

// Integrate the quartic price under the actual next projected height.
// Only one coordinate can carry a nonconstant tilt, so the two marginal
// laws are independent. Endpoint powers integrate the affine density.
function moments(l, h, intercept, slope, height) {
  const span = sub(h, l),
    first = add(intercept, scale(l, slope)),
    last = add(intercept, scale(h, slope));
  if (first[0] < 0 || last[0] < 0 || !(span[0] > 0)) return;
  // In local coordinates u in [0,1], density = (first*(1-u)+last*u)
  // times (l+span*u) on the height axis.
  const raw = Array.from({ length: 6 }, (_, k) => div(add(div(first, I(k + 1)), last), I(k + 2)));
  const weight = raw.slice(0, 5).map((v, k) => (height ? add(mul(l, v), mul(span, raw[k + 1])) : v));
  if (!(weight[0][0] > 0)) return;
  function normalized(offset, sign) {
    const start = add(offset, scale(l, sign)),
      step = scale(span, sign);
    const result = [one];
    let values = weight;
    for (let k = 1; k <= 4; k++) {
      values = values.slice(1).map((v, j) => add(mul(start, values[j]), mul(step, v)));
      result.push(div(values[0], weight[0]));
    }
    return result;
  }
  return { mass: mul(span, weight[0]), normalized };
}
export function projectedDomain(X, l, h, intercept, slope, slopeH) {
  if (slope && slopeH) return;
  const vertical = moments(l, h, slope ? one : intercept, slopeH, true);
  const horizontal = moments(I(X[0]), I(X[1]), slope ? intercept : one, slope, false);
  if (!vertical || !horizontal) return;
  const area = mul(vertical.mass, horizontal.mass),
    [, , h2, , h4] = vertical.normalized(zero, 1);
  return (edges, a, b) => {
    const { origin, m } = prepareProjection(edges);
    const [, x, x2, x3, x4] = horizontal.normalized(I(origin), -1);
    const sum = add(scale(h2, 2), add(a, b)),
      product = add(h4, add(mul(h2, add(a, b)), mul(a, b)));
    const q = [
      add(product, add(mul(sum, x2), x4)),
      add(scale(mul(x, sum), 2), scale(x3, 4)),
      add(sum, scale(x2, 6)),
      scale(x, 4),
      one,
    ];
    const g = [0, 1, 2].map((j) => q.reduce((s, v, i) => add(s, mul(v, m[i + j])), zero));
    const result = bound(m, g, g, sub(b, a), edges, X, add(square(h), b));
    if (result) return { mass: mul(area, I(result.mass))[0], length: result.length };
  };
}
