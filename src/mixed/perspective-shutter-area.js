// For a translated extrusion, perspective shadow half-width is bounded by
// a sum of absolute affine functions of its physical transverse centre.
// Prefix sums integrate those functions over all placements at once.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const zero = I(0),
  neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const maxabs = (q) => Math.max(-q[0], q[1]);
const ratio = (a, b) => (b[0] > 0 ? div(a, b) : b[1] < 0 ? div(neg(a), neg(b)) : undefined);
const width = (r) => (r[1] > r[0] ? sub(I(r[1]), I(r[0])) : zero);
function first(lo, hi, fn) {
  while (lo < hi) {
    const m = lo + Math.floor((hi - lo) / 2);
    if (fn(m)) hi = m;
    else lo = m + 1;
  }
  return lo;
}
export function perspectiveFamily(group) {
  const { centres, axis, short, long, origin, longCentre, depth, lateral, half, extent, longHalf } = group;
  const count = centres.length,
    prefix = [zero];
  for (const r of centres) prefix.push(add(prefix.at(-1), r));
  if (!count || centres.some((v, i) => i && (v[0] < centres[i - 1][0] || v[1] < centres[i - 1][1]))) return;
  function absolute(lo, hi, p) {
    const left = first(lo, hi, (i) => centres[i][0] >= p[1]),
      right = first(lo, hi, (i) => centres[i][1] > p[0]);
    const low = sub(mul(I(left - lo), I(p[1])), sub(prefix[left], prefix[lo]));
    const high = sub(sub(prefix[hi], prefix[right]), mul(I(hi - right), I(p[0])));
    return add(I(Math.max(0, low[1])), I(Math.max(0, high[1])));
  }
  return function possible(p, gate, box, uv) {
    const y = uv.indexOf(short),
      z = 1 - y,
      sep = sub(origin, p[axis]),
      toGate = sub(gate, p[axis]);
    const T = ratio(toGate, sep),
      dist = I(Math.max(0, sep[0], -sep[1]));
    const minimum = sub(dist, I(extent));
    if (!T || T[0] <= 0 || minimum[0] <= 0) return;
    const stretch = div(I(maxabs(toGate)), I(minimum[0]));
    const zCentre = add(p[long], mul(T, sub(longCentre, p[long])));
    const zh = mul(
      stretch,
      add(I(longHalf), mul(I(extent), div(I(maxabs(sub(longCentre, p[long]))), dist))),
    )[1];
    const dz = width([
      Math.max(box[z][0], sub(zCentre, I(zh))[0]),
      Math.min(box[z][1], add(zCentre, I(zh))[1]),
    ]);
    if (!dz[1]) return 0;
    const B = depth.map((v) => ratio(v, sep));
    if (!B.every(Boolean)) return;
    const radius = maxabs(sub([centres[0][0], centres[count - 1][1]], p[short]));
    const worst = mul(
      stretch,
      lateral.reduce(
        (r, v, i) => add(r, mul(half[i], add(I(maxabs(v)), mul(I(radius), I(maxabs(B[i])))))),
        zero,
      ),
    )[1];
    const possible = add(
      p[short],
      div(sub([sub(I(box[y][0]), I(worst))[0], add(I(box[y][1]), I(worst))[1]], p[short]), T),
    );
    const lo = first(0, count, (i) => centres[i][1] >= possible[0]),
      hi = first(lo, count, (i) => centres[i][0] > possible[1]);
    if (lo === hi) return 0;
    let total = zero;
    for (let i = 0; i < 2; i++) {
      const vertex = ratio(lateral[i], B[i]);
      const flex = vertex
        ? mul(I(maxabs(B[i])), absolute(lo, hi, add(p[short], vertex)))
        : add(mul(I(hi - lo), I(maxabs(lateral[i]))), mul(I(maxabs(B[i])), absolute(lo, hi, p[short])));
      total = add(total, mul(half[i], flex));
    }
    const blocked = Math.min(width(box[y])[1], mul(I(2), mul(stretch, total))[1]);
    return mul(I(blocked), dz)[1];
  };
}
