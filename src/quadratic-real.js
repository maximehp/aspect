import { integerRoot, exact, roundedNumber, roundedRoot } from './authored-scalar.js';
import { primitive } from './projective-geometry.js';
// A root is (a + sign sqrt(d)) / c, c>0. Distinct irreducible primitive
// quadratics cannot share an irrational root. Their canonical keys settle ties.
export const rational = (n, d = 1n) => {
  const q = exact({ n, d });
  return { a: q.n, s: 0n, d: 0n, c: q.d, key: q.n + '/' + q.d };
};
export function limits(r, bits) {
  const t = 1n << bits;
  if (!r.s) return [r.a * t, r.a * t, r.c * t];
  const v = integerRoot(r.d * t * t),
    lo = r.s > 0n ? v : -v - 1n;
  return [r.a * t + lo, r.a * t + lo + 1n, r.c * t];
}
export function apart(a, b) {
  for (let k = 32n; ; k *= 2n) {
    const x = limits(a, k),
      y = limits(b, k);
    if (x[1] * y[2] < y[0] * x[2]) return [x, y, -1];
    if (x[0] * y[2] > y[1] * x[2]) return [x, y, 1];
  }
}
export const compare = (a, b) => (a.key === b.key ? 0 : apart(a, b)[2]);

// Solve A*x²+2B*x+C=0. The normalized minimal polynomial identifies
// equal irrational roots even when two different surfaces supplied them.
export function quadratic(A, B, C, branch) {
  const [c, b, a] = primitive([C, 2n * B, A], A > 0n ? 1n : -1n);
  const d = b * b - 4n * a * c;
  if (d < 0n) return null;
  const root = integerRoot(d);
  return root * root === d
    ? rational(-b + branch * root, 2n * a)
    : { a: -b, s: branch, d, c: 2n * a, key: [c, b, a, branch].join(',') };
}
export function affineValue(root, a, b, w) {
  if (!b || !root.s) return roundedNumber({ n: a * root.c + b * root.a, d: w * root.c });
  for (let bits = 64n; ; bits *= 2n) {
    const [lo, hi, c] = limits(root, bits);
    const x = roundedNumber({ n: a * c + b * lo, d: w * c }),
      y = roundedNumber({ n: a * c + b * hi, d: w * c });
    if (x === y) return x;
  }
}

// Correct output rounding of a unit vector whose components are affine in
// one algebraic root. Its squared components divided by the squared norm
// belong to the same quadratic field.
export function unitAt(root, a, b, flip = false) {
  const G = a.map((v, k) => [v * root.c + b[k] * root.a, b[k] * root.s]);
  const sq = G.map(([v, w]) => [v * v + w * w * root.d, 2n * v * w]);
  const [S, T] = sq.reduce(([p, q], [v, w]) => [p + v, q + w], [0n, 0n]);
  const den = S * S - T * T * root.d;
  if (den <= 0n) throw Error('Undefined native surface normal');
  return G.map(([v, w], k) => {
    let sign = v < 0n ? -1 : v > 0n ? 1 : 0;
    if (w && w > 0n !== v > 0n && w * w * root.d > v * v) sign = w < 0n ? -1 : 1;
    if (!v) sign = w < 0n ? -1 : w > 0n ? 1 : 0;
    if (!sign) return 0;
    const [x, y] = sq[k],
      p = x * S - y * T * root.d,
      q = y * S - x * T;
    const orient = flip ? -sign : sign;
    if (!q) return orient * roundedRoot({ n: p, d: den });
    for (let bits = 64n; ; bits *= 2n) {
      const scale = 1n << bits,
        l = integerRoot(root.d * scale * scale);
      const lo = scale * p + q * (q > 0n ? l : l + 1n),
        hi = scale * p + q * (q > 0n ? l + 1n : l),
        d = scale * den;
      if (hi < 0n) continue;
      const f = roundedRoot({ n: lo > 0n ? lo : 0n, d }),
        g = roundedRoot({ n: hi, d });
      if (f === g) return orient * f;
    }
  });
}
