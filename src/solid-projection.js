// Project the actual offset core onto an output row. For each nearest core
// feature the squared distance along the half-line is A t²+2 B t+C. Its
// interior minimum satisfies B<0, B²>=A C and the free core coordinates lie
// in their slabs. Every decision is at most quadratic in the column.
import { dot, abs } from './projective-geometry.js';
import { integerRoot } from './authored-scalar.js';
import { rational, quadratic, compare, unitAt } from './quadratic-real.js';
const floor = (a, b) => (a >= 0n ? a / b : -((-a + b - 1n) / b));
const ceil = (a, b) => -floor(-a, b);
const min = (a, b) => (a < b ? a : b),
  max = (a, b) => (a > b ? a : b);
const zero = rational(0n);
function restrict(parts, lo, hi) {
  return parts.flatMap(([a, b]) => {
    const l = lo === null ? a : max(a, lo),
      h = hi === null ? b : min(b, hi);
    return l <= h ? [[l, h]] : [];
  });
}
function linear(parts, a, b) {
  return b > 0n
    ? restrict(parts, ceil(-a, b), null)
    : b < 0n
      ? restrict(parts, null, floor(a, -b))
      : a >= 0n
        ? parts
        : [];
}
function positive(parts, [c, b, a]) {
  if (!parts.length || !a) return linear(parts, c, b);
  const s = a > 0n ? 1n : -1n,
    A = s * a,
    B = s * b,
    D = b * b - 4n * a * c;
  if (D < 0n) return s > 0n ? parts : [];
  if (!D && s > 0n) return parts;
  const f = integerRoot(D),
    n = 2n * A;
  if (s < 0n) return restrict(parts, ceil(-f - B, n), floor(f - B, n));
  const r = f * f === D ? f : f + 1n;
  return [...restrict(parts, null, floor(-r - B, n)), ...restrict(parts, ceil(r - B, n), null)];
}
const mul = (a, b) => [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[1] * b[1]];
const add = (a, b) => a.map((x, i) => x + b[i]);
const scale = (a, v) => a.map((x) => x * v);
export function projectSolid(s, E, D, width) {
  const w = E[3] * D[9],
    o = s.rows.map((l) => dot(l, E) * D[9]);
  const dirs = s.rows.map((l) => [0, 3, 6].map((k) => dot(l.slice(0, 3), D.slice(k, k + 3)) * E[3]));
  const h = s.core.map((x) => x * w),
    r = s.radius * w;
  const inside = o.reduce((v, x, k) => v + max(0n, abs(x) - h[k]) ** 2n, -r * r) < 0n;
  const full = [[0n, BigInt(width - 1)]];
  const features = s.features
    .map((f) => {
      const fixed = [],
        free = [];
      let C = -r * r;
      f.forEach((sign, k) => {
        if (sign === null) {
          free.push(k);
          return;
        }
        const e = o[k] - sign * h[k];
        fixed.push([k, e]);
        C += e * e;
      });
      return { fixed, free, C };
    })
    .filter((f) => f.fixed.length);
  // The six outer supporting planes reject directions for which no positive
  // ray parameter satisfies even these necessary linear inequalities.
  const slabs = h.flatMap((c, k) => [-1n, 1n].map((v) => [c + r + v * o[k], scale(dirs[k], v)]));
  const necessary = [];
  for (const [a, v] of slabs) {
    if (!a) necessary.push(v);
    if (a < 0n) {
      necessary.push([v[0] - 1n, ...v.slice(1)]);
      for (const [b, z] of slabs) if (b >= 0n) necessary.push(add(scale(v, b), scale(z, -a)));
    }
  }
  function span(y) {
    if (inside) return [0, width - 1];
    const Y = BigInt(y);
    let window = full;
    for (const [a, b, c] of necessary) {
      window = linear(window, a + c * Y, b);
      if (!window.length) return [0, -1];
    }
    const dirsX = dirs.map(([a, b, c]) => [a + c * Y, b]),
      squares = dirsX.map((v) => mul(v, v));
    const covered = [];
    for (const { fixed, free, C } of features) {
      let A = [0n, 0n, 0n],
        B = [0n, 0n];
      for (const [k, e] of fixed) {
        A = add(A, squares[k]);
        B = add(B, scale(dirsX[k], e));
      }
      let parts = linear(window, -1n - B[0], -B[1]);
      if (!parts.length) continue;
      parts = positive(parts, add(mul(B, B), scale(A, -C)));
      for (const k of free) {
        if (!parts.length) break;
        const V = mul(B, dirsX[k]),
          offset = add(scale(A, o[k]), scale(V, -1n));
        for (const sign of [-1n, 1n]) parts = positive(parts, add(scale(A, h[k]), scale(offset, sign)));
      }
      covered.push(...parts);
    }
    if (!covered.length) return [0, -1];
    // The perspective cone of a convex solid is convex. Its restriction
    // to this row therefore has just one connected column interval.
    return [
      Number(covered.reduce((a, p) => min(a, p[0]), covered[0][0])),
      Number(covered.reduce((a, p) => max(a, p[1]), covered[0][1])),
    ];
  }
  function hit(x, y) {
    const d = dirs.map(([a, b, c]) => a + BigInt(x) * b + BigInt(y) * c);
    const cuts = [zero];
    for (let k = 0; k < 3; k++)
      if (d[k])
        for (const edge of [-h[k], h[k]]) {
          const t = rational(edge - o[k], d[k]);
          if (t.a > 0n) cuts.push(t);
        }
    cuts.sort(compare);
    for (const [i, lo] of cuts.entries()) {
      const hi = cuts[i + 1];
      if (hi && hi.key === lo.key) continue;
      const [u, v] = hi ? [lo.a + hi.a, lo.c + hi.c] : [lo.a + lo.c, lo.c];
      let A = 0n,
        B = 0n,
        C = -r * r;
      const g0 = [0n, 0n, 0n],
        g1 = [0n, 0n, 0n];
      for (let k = 0; k < 3; k++) {
        const q = o[k] * v + d[k] * u;
        if (abs(q) <= h[k] * v) continue;
        const e = o[k] - (q > 0n ? h[k] : -h[k]);
        A += d[k] * d[k];
        B += e * d[k];
        C += e * e;
        for (let j = 0; j < 3; j++) {
          g0[j] += e * s.rows[k][j];
          g1[j] += d[k] * s.rows[k][j];
        }
      }
      if (!A) {
        if (!C && lo.a > 0n) return { t: lo, g0, g1, flip: false };
        if (!C) throw Error('Camera lies on a tangent material interval');
        continue;
      }
      if (B * B < A * C) continue;
      for (const branch of [-1n, 1n]) {
        const t = quadratic(A, B, C, branch);
        if (compare(t, zero) > 0 && compare(t, lo) >= 0 && (!hi || compare(t, hi) <= 0))
          return { t, g0, g1, flip: branch > 0n };
      }
    }
    throw Error('Projected native contour and depth disagree');
  }
  function normal(hit) {
    return unitAt(hit.t, hit.g0, hit.g1, hit.flip);
  }
  return { span, hit, normal };
}
