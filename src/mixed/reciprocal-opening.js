// A continuous return from a perpendicular wall to the donor plane.
// The free pole (x,z) depends only on the physical receiving aperture.
// D0=x²+y²+(T-z)². Under m=y³/D0^(5/2), y²/D² >= m/(D/D0)².
// Jensen on the joint log kernel keeps the receiver variable because
// E[D/D0] is another squared distance. No corner work at a point read.
import { interval as I, add, mul, div, sqrt, pi, logRatio, beerEnclosure } from '../elementary-interval.js';
const O = I(0),
  neg = ([a, b]) => [-b, -a],
  sub = (a, b) => add(a, neg(b)),
  scale = (a, b) => mul(a, I(b)),
  sq = (a) => mul(a, a);
const mid = ([a, b]) => a / 2 + b / 2;
function asinh(u, A, R) {
  const s = u[1] <= 0 ? -1 : 1;
  if (s > 0 && u[0] < 0) return [NaN, NaN];
  const a = sqrt(A),
    v = scale(u, s),
    b = add(v, R);
  return scale(logRatio(a, b, [Math.max(0, sub(b, a)[0]), sub(b, a)[1]]), s);
}
export function reverseTilt(Y, T, x, z) {
  let m = O,
    a = O,
    b = O,
    h = O,
    d = O,
    e = O,
    f = O;
  for (const i of [0, 1])
    for (const j of [0, 1]) {
      const y = sq(Y[i]),
        u = T[j] === z ? O : sub(I(T[j]), I(z)),
        A = add(sq(I(x)), y),
        R = sqrt(add(A, sq(u))),
        L = asinh(u, A, R);
      const B = scale(sub(mul(u, R), mul(A, L)), 0.5),
        C = div(u, mul(A, R)),
        E = sub(L, mul(A, C)),
        inv = div(I(1), R),
        cube = mul(sq(inv), inv),
        F = div(add(scale(C, 2), mul(u, cube)), scale(A, 3));
      const signed = (q, n) => div(scale(q, i === j ? 1 : -1), I(n));
      m = sub(m, signed(add(scale(L, 2), mul(y, C)), 3));
      a = sub(a, signed(sub(scale(R, 2), mul(y, inv)), 3));
      b = sub(b, signed(add(scale(B, 2), mul(y, E)), 3));
      h = add(h, signed(sub(sub(scale(add(B, mul(A, L)), 8), scale(mul(y, L), 4)), mul(sq(y), C)), 3));
      // d and e integrate m/D0 and (T-z)m/D0. The primitive in y
      // is -2/(15 R³)-y²/(5 R⁵).
      d = sub(d, signed(add(scale(C, 2), scale(mul(y, F), 3)), 15));
      e = add(e, signed(add(scale(inv, 2), mul(y, cube)), 15));
      f = sub(f, signed(add(scale(E, 2), scale(mul(y, sub(C, mul(A, F))), 3)), 15));
    }
  if (!(m[0] > 0 && d[0] > 0)) return;
  // The exact density has another factor (y²/D0)^(-1/2).
  // Include it inside the same log Jensen argument, retaining the
  // correlation with both distances. f integrates u²*m/D0.
  const cosine2 = div(sub(m, add(mul(d, sq(I(x))), f)), m);
  return {
    lateral2: div(b, m),
    fraction: div(f, m),
    cosine2,
    m,
    u: div(a, m),
    r: div(add(b, h), m),
    B: div(d, m),
    C: div(e, d),
  };
}
// Three integrated donor quantities per channel, independent of
// aperture and pole. The common opening has already clipped each row.
export function reciprocalDrive(parts) {
  return [0, 1, 2].map((c) => {
    let m = O,
      t = O,
      r = O;
    for (const p of parts) {
      const [l, h] = p.z,
        a = I(l),
        b = I(h),
        w = mul(sub(b, a), p.power[c]);
      if (!(w[0] > 0)) continue;
      m = add(m, w);
      t = add(t, mul(w, scale(add(a, b), 0.5)));
      r = add(r, mul(w, add(p.depth, div(add(add(sq(a), sq(b)), mul(a, b)), I(3)))));
    }
    return { m, t, r };
  });
}
export function reciprocalOpening(drive, Y, T, next, target, color, sigma, counts, cache) {
  const k = 3 - next.a - next.b,
    plane = next.plane,
    x = Math.abs(mid(target[next.a]) - mid(plane)),
    z = mid(target[k]);
  if (!(x > 0)) return;
  const key = ['tilt', ...Y.flat(), ...T, x, z].join(',');
  if (!cache.has(key)) {
    cache.set(key, reverseTilt(Y, T, x, z));
    counts.reverseCorners = (counts.reverseCorners ?? 0) + 4;
  }
  const q = cache.get(key);
  if (!q) return;
  const u = sub(target[k], I(z)),
    X = sub(target[next.a], plane);
  const V = add(add(sq(X), q.r), sub(sq(u), scale(mul(u, q.u), 2)));
  // Complete the square, absorbing all centre rounding on the box.
  const center = target.map((r) => I(mid(r)));
  center[next.a] = I(mid(plane));
  center[k] = I(z + mid(q.C));
  const trueZ = add(I(z), q.C);
  let v = sub(sub(div(I(1), q.B), sq(I(x))), sq(q.C));
  for (const [j, t] of [
    [next.a, plane],
    [k, trueZ],
    [next.b, next.targetBox[next.b]],
  ])
    v = add(v, mul(sub(t, center[j]), sub(add(t, center[j]), scale(target[j], 2))));
  if (!(v[1] > 0 && Number.isFinite(v[1]) && V[1] > 0)) return;
  const power = color.map((rho, c) => {
    const { m, t, r } = drive[c];
    if (!(m[0] > 0 && rho > 0)) return 0;
    const D = sub(
      add(div(r, m), add(q.r, add(sq(I(z)), scale(q.u, 2 * z)))),
      scale(mul(add(I(z), q.u), div(t, m)), 2),
    );
    if (!(D[0] > 0)) return 0;
    const beer = beerEnclosure(mul(sigma[c], add(sqrt(D), sqrt(I(V[1]))))[1]);
    const angle = q.cosine2[1] > 0 && q.cosine2[1] < 1 ? sqrt(I(q.cosine2[1])) : I(1);
    const value = div(mul(scale(mul(m, q.m), rho), beer), mul(angle, mul(pi, sq(mul(D, q.B)))))[0];
    return value > 0 && Number.isFinite(value) ? value : 0;
  });
  if (!power.some(Boolean)) return;
  counts.reverseLaws = (counts.reverseLaws ?? 0) + 1;
  return {
    box: target,
    height: { axis: next.a, sign: next.donorSign, plane },
    center,
    v: I(v[1]),
    gain: 1,
    power,
  };
}
