// The admitted first-collision power supplies every point of a convex
// dielectric through the same three-dimensional free-flight kernel.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const sq = (x) => {
  const a = Math.max(0, x[0], -x[1]),
    b = Math.max(-x[0], x[1]);
  return [Math.max(0, mul(I(a), I(a))[0]), mul(I(b), I(b))[1]];
};
const power = (x, n) => {
  let r = one;
  for (let k = 0; k < n; k++) r = mul(r, x);
  return r;
};
const positive = (x) => Math.max(0, x);
// Integrals of u^a v^b w^p over the complete visible entrance region,
// w=1-max(|u|,|v|). The layer integral only changes polynomial at the
// two actual corner coordinates of the oriented boundary primitive.
export const volumeMonomials = [
  [0, 0, 1],
  [1, 0, 1],
  [0, 1, 1],
  [2, 0, 1],
  [1, 1, 1],
  [0, 2, 1],
  [0, 0, 2],
  [1, 0, 2],
  [0, 1, 2],
  [0, 0, 3],
];
export function collisionFootprintMoments(corners, monomials = volumeMonomials) {
  return monomials.map(([a, b, p]) => {
    let total = zero;
    for (const [u, row] of corners)
      for (const [v, sign] of row) {
        if (!sign || !u || !v) continue;
        if (p === 0) {
          total = add(
            total,
            div(mul(I(sign), mul(power(I(u), a + 1), power(I(v), b + 1))), I((a + 1) * (b + 1))),
          );
          continue;
        }
        const U = Math.abs(u),
          V = Math.abs(v),
          knots = [0, Math.min(U, V), Math.max(U, V), 1];
        const factor = div(
          I(sign * p * Math.sign(u) ** (a + 1) * Math.sign(v) ** (b + 1)),
          I((a + 1) * (b + 1)),
        );
        for (let j = 1; j < knots.length; j++) {
          const l = knots[j - 1],
            h = knots[j];
          if (h <= l) continue;
          let n = 0,
            C = factor;
          if (h <= U) n += a + 1;
          else C = mul(C, power(I(U), a + 1));
          if (h <= V) n += b + 1;
          else C = mul(C, power(I(V), b + 1));
          const coeff = p === 1 ? [1] : p === 2 ? [1, -1] : [1, -2, 1];
          for (const [i, k] of coeff.entries()) {
            const e = n + i + 1;
            const primitive = div(sub(power(I(h), e), power(I(l), e)), I(e));
            total = add(total, mul(mul(C, I(k)), primitive));
          }
        }
      }
    return total;
  });
}
export function flight(s, L) {
  const B = beerEnclosure(mul(s, I(L))[1]),
    A = beerEnclosure(Math.max(0, mul(s, I(L))[0]));
  const probability = sub(one, [B[0], A[1]]);
  if (probability[0] <= 0) return { p: 0, mean: [0, L], second: [0, sq(I(L))[1]] };
  const edge = div(mul(I(L), [B[0], A[1]]), probability);
  const mean = sub(div(one, s), edge),
    second = sub(div(I(2), sq(s)), mul(edge, add(I(L), div(I(2), s))));
  // Tiny optical depth can cancel the closed exponential moments.
  const clip = (q, top) =>
    Number.isFinite(q[0]) && Number.isFinite(q[1]) ? [Math.max(0, q[0]), Math.min(top, q[1])] : [0, top];
  return { p: positive(probability[0]), mean: clip(mean, L), second: clip(second, sq(I(L))[1]) };
}
export function collisionPotential(face, term, ior, albedo, sigma, diameter) {
  if (!term.moments || !term.inward || !term.scattered?.some(Boolean) || !(term.height > 0)) return;
  const [mass, ...rest] = term.moments;
  if (!(mass[0] > 0)) return;
  const [u, v, uu, uv, vv, w, uw, vw, ww] = rest.map((q) => div(q, mass));
  const [a, b] = face.chart.basis,
    d = term.inward;
  const E = a.map((x, j) => add(mul(x, u), mul(b[j], v)));
  const Ew = a.map((x, j) => add(mul(x, uw), mul(b[j], vw)));
  const E2 = a.map((x, j) => add(add(mul(sq(x), uu), mul(sq(b[j]), vv)), mul(I(2), mul(mul(x, b[j]), uv))));
  const mid = d.map((q) => I(q[0] / 2 + q[1] / 2));
  // Source direction can vary over both the face and the finite emitter.
  // Cauchy bounds only the deviation from its retained mean-direction term.
  const residual = d.reduce((s, q, j) => {
    const e = sub(q, mid[j]);
    return add(s, mul(I(Math.max(-e[0], e[1])), sqrt(mul(E2[j], ww))));
  }, zero)[1];
  const cross = add(dot(mid, Ew), [-residual, residual]);
  const fourPi = mul(I(4), pi),
    den = mul(sq(fourPi), sq(I(ior)));
  const D = I(diameter),
    D2 = sq(D);
  const modes = axes.map((c) => {
    if (!term.scattered[c]) return;
    const F = flight(term.rate?.[c] ?? sigma[c], term.height);
    const center = E.map((q, j) => add(q, mul(d[j], mul(w, F.mean))));
    const norm = add(
      add(E2.reduce(add, zero), mul(I(2), mul(cross, F.mean))),
      mul(term.speed2 ?? one, mul(ww, F.second)),
    );
    const variance = positive(
      sub(
        norm,
        center.reduce((s, q) => add(s, sq(q)), zero),
      )[1],
    );
    const A = div(mul(I(term.scattered[c]), albedo[c]), den);
    const baseline = div(beerEnclosure(mul(sigma[c], D)[0]), D2)[1];
    return { center: center.map((q, j) => add(q, face.chart.center[j])), variance, A, baseline };
  });
  function evaluate(cell, direction, length, excess = false) {
    return modes.map((mode, c) => {
      if (!mode) return 0;
      const { center, variance, A, baseline } = mode;
      const F = direction ? flight(sigma[c], length) : undefined;
      if (F && !F.p) return 0;
      let expected = I(variance);
      if (F) expected = add(expected, I(positive(sub(F.second, sq(F.mean))[1])));
      for (const j of axes) {
        const value = sub(cell[j], center[j]);
        expected = add(expected, sq(F ? add(value, mul(F.mean, direction[j])) : value));
      }
      const r2 = Math.min(D2[1], expected[1]);
      if (!(r2 > 0)) return 0;
      const K = div(beerEnclosure(mul(sigma[c], sqrt(I(r2)))[1]), I(r2));
      const improved = excess ? sub(K, I(baseline)) : K;
      return positive(mul(mul(A, I(positive(improved[0]))), I(F?.p ?? 1))[0]);
    });
  }
  return {
    source: term.source,
    modes,
    point: (cell) => evaluate(cell),
    chord: (p, d, L) => evaluate(p, d, L, true),
  };
}
