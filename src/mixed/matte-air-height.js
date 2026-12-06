// The corner sees the least solid angle over a rectangular donor's
// footprint. Its normal potential and height moments integrate that same
// angular measure over any interval above the sheet.
import { interval as I, add, mul, div, sqrt, angle, pi, logRatio } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (v) => mul(v, v),
  zero = I(0);
const nonnegative = (q) => [Math.max(0, q[0]), Math.max(0, q[1])];
function asinhRatio(x, base, D) {
  if (x[1] === 0) return zero;
  return logRatio(base, add(D, x), add(x, div(sq(x), add(D, base))));
}
export function matteAirHeight(a, b) {
  const A = sq(a),
    B = sq(b),
    C = add(A, B),
    c = sqrt(C),
    ab = mul(a, b);
  if (!(a[0] > 0 && b[0] > 0)) return;
  function omega(h, D = sqrt(add(C, sq(h)))) {
    if (h[1] <= 0) return mul(I(0.5), pi);
    // atan(ab/(h D)) = pi/2-atan(h D/(ab)), including the plane.
    return nonnegative(sub(mul(I(0.5), pi), angle(div(mul(h, D), ab))));
  }
  function evaluate(h, higher) {
    const H = sq(h),
      D = sqrt(add(C, H)),
      o = omega(h, D);
    const alongB = asinhRatio(b, sqrt(add(A, H)), D),
      alongA = asinhRatio(a, sqrt(add(B, H)), D);
    const u = sub(add(mul(a, alongB), mul(b, alongA)), mul(h, o));
    if (!higher) return u;
    const s = div(h, D),
      v = add(
        mul(I(0.5), mul(H, o)),
        sub(
          mul(ab, asinhRatio(h, c, D)),
          mul(I(0.5), add(mul(A, angle(div(mul(b, s), a))), mul(B, angle(div(mul(a, s), b))))),
        ),
      );
    // log((D+x)/(D-x)) is twice the same inverse hyperbolic sine.
    const correction = add(mul(div(A, b), alongB), mul(div(B, a), alongA));
    const z = div(add(mul(mul(H, h), o), mul(ab, add(mul(I(2), D), correction))), I(3));
    return { u, v, z, o };
  }
  function mass(l, r) {
    if (r <= l) return zero;
    const L = I(l),
      H = I(r),
      width = sub(H, L),
      raw = sub(evaluate(L, false), evaluate(H, false));
    return [Math.max(0, raw[0], mul(width, omega(H))[0]), Math.min(raw[1], mul(width, omega(L))[1])];
  }
  // Consecutive clear height intervals share a primitive at their common
  // physical edge. Retain just that endpoint, independent of query count.
  let lastHeight, last;
  function heightRange(l, r) {
    if (r <= l) return;
    const L = l === lastHeight ? last : evaluate(I(l), true),
      H = evaluate(I(r), true),
      width = sub(I(r), I(l)),
      raw = sub(L.u, H.u),
      m = [Math.max(0, raw[0], mul(width, H.o)[0]), Math.min(raw[1], mul(width, L.o)[1])];
    lastHeight = r;
    last = H;
    if (m[0] <= 0) return;
    const first = div(sub(H.v, L.v), m),
      second = div(sub(H.z, L.z), m);
    return {
      mass: m,
      mean: [Math.max(l, first[0]), Math.min(r, first[1])],
      second: [Math.max(0, sq(I(l))[0], second[0]), Math.min(sq(I(r))[1], second[1])],
    };
  }
  return { mass, omega, heightRange };
}
