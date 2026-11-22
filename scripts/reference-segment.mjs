// Independent segment test on the native equations. Clip a segment parameter
// against sheet half-spaces, or minimize distance to a solid's core on each
// interval between its six core planes. Endpoints alone cannot block.
import { point, dot, abs } from '../src/projective-geometry.js';
const ratio = (a, b) => (b < 0n ? [-a, -b] : [a, b]);
const zero = [0n, 1n],
  one = [1n, 1n];
const cmp = ([a, b], [c, d]) => a * d - b * c;
function hitsSheet(s, a, b) {
  const ha = dot(s.support, a) * b[3],
    hb = dot(s.support, b) * a[3];
  if (ha || hb) {
    if (ha * hb >= 0n) return false;
    const t = ratio(ha, ha - hb);
    return s.sides.every((l) => dot(l, a) * b[3] * (t[1] - t[0]) + dot(l, b) * a[3] * t[0] >= 0n);
  }
  let lo = zero,
    hi = one;
  for (const l of s.sides) {
    const x = dot(l, a) * b[3],
      d = dot(l, b) * a[3] - x;
    if (!d) {
      if (x < 0n) return false;
      continue;
    }
    const t = ratio(-x, d);
    if (d > 0n && cmp(t, lo) > 0n) lo = t;
    if (d < 0n && cmp(t, hi) < 0n) hi = t;
  }
  return cmp(lo, hi) <= 0n && cmp(lo, one) < 0n && cmp(hi, zero) > 0n;
}
function hitsSolid(s, a, b) {
  const W = a[3] * b[3],
    h = s.core.map((x) => x * W),
    r = s.radius * W;
  const o = s.rows.map((l) => dot(l, a) * b[3]),
    p = s.rows.map((l) => dot(l, b) * a[3]);
  const d = p.map((x, k) => x - o[k]),
    cuts = [zero, one];
  for (let k = 0; k < 3; k++) {
    const max = h[k] + r;
    if ((o[k] > max && p[k] > max) || (o[k] < -max && p[k] < -max)) return false;
    if (d[k])
      for (const wall of [-h[k], h[k]]) {
        const t = ratio(wall - o[k], d[k]);
        if (cmp(zero, t) < 0n && cmp(t, one) < 0n) cuts.push(t);
      }
  }
  cuts.sort((a, b) => Number(cmp(a, b) > 0n) - Number(cmp(a, b) < 0n));
  for (let i = 1; i < cuts.length; i++) {
    const lo = cuts[i - 1],
      hi = cuts[i];
    if (!cmp(lo, hi)) continue;
    const [m, w] = [lo[0] + hi[0], lo[1] + hi[1]];
    let A = 0n,
      B = 0n,
      C = -r * r;
    for (let k = 0; k < 3; k++) {
      const x = o[k] * w + d[k] * m;
      if (abs(x) <= h[k] * w) continue;
      const e = o[k] - (x < 0n ? -h[k] : h[k]);
      A += d[k] * d[k];
      B += d[k] * e;
      C += e * e;
    }
    if (!A) {
      if (C <= 0n) return true;
      continue;
    }
    const t = ratio(-B, A),
      min = cmp(t, lo) < 0n ? lo : cmp(t, hi) > 0n ? hi : t;
    const [u, v] = min,
      value = (A * u + 2n * B * v) * u + C * v * v;
    if (value < 0n || (!value && u > 0n && u < v)) return true;
  }
  return false;
}
export function firstBlocker(geometry, start, end, skipA, skipB) {
  const a = point(start),
    b = point(end);
  return (
    geometry.find(
      (g) =>
        g.owner !== skipA &&
        g.owner !== skipB &&
        (g.sheet ? hitsSheet(g.sheet, a, b) : hitsSolid(g.solid, a, b)),
    )?.owner ?? -1
  );
}
