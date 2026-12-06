// Continuous dark intervals of an already admitted axial source pencil.
// For a fixed floor point the shadow cone of a convex extrusion is convex.
// Membership for every vertex of the swept emitter proves membership for
// every source point and translation in its declared travel.
import { interval, add, mul, div, sqrt } from '../elementary-interval.js';
const neg = ([l, h]) => [-h, -l],
  diff = (a, b) => add(a, neg(b));

export function axialDarkSupport({ box, A, B, slats, lamp, axis, travel, shapes }, shift = 0) {
  const coordinate = (n) => n.findIndex((a, i) => Math.abs(a) === 1 && n.every((b, j) => i === j || b === 0));
  const x = coordinate(A),
    y = coordinate(B),
    stats = { sourceCorners: 0, tangentRoots: 0, darkIntervals: 0 };
  if (x < 0 || y < 0 || x === y || box[y][0] !== box[y][1]) return { parts: [box], stats };
  const z = 3 - x - y;
  const source = lamp.vertices.flatMap((p) =>
    travel.map((t) => [x, y].map((k) => add(interval(p[k]), mul(interval(axis[k]), interval(t))))),
  );
  let lit = [box[x].slice()];
  for (const s of slats) {
    const body = shapes[s.id];
    if (!body.axes.some((n) => coordinate(n) === z)) continue;
    const scale = 1 + Math.max(...body.center.map(Math.abs), ...body.halfSize.map(Math.abs), Math.abs(shift));
    // The core vertices have undergone two multiply-adds and two
    // differences. The smaller disk is inside their rounded offset even
    // with those coordinate errors and a rebound shutter displacement.
    const rr = s.r - 256 * Number.EPSILON * scale;
    if (!(rr > 0)) continue;
    let lo = -Infinity,
      hi = Infinity;
    for (const [sx, sy] of source) {
      stats.sourceCorners++;
      let left = Infinity,
        right = -Infinity;
      for (const v of s.core) {
        const cy = add(interval(v[y]), interval(s.moving ? B[y] * shift : 0));
        const a = diff(sx, interval(v[x])),
          b = diff(sy, cy),
          r = interval(rr);
        // Orient the vertical coordinate toward the emitter. Tangent
        // intercepts below use world x and the two signed slopes.
        if ((B[y] === 1 ? b[0] : -b[1]) <= rr) continue;
        if ((B[y] === 1 ? cy[0] - box[y][0] : box[y][0] - cy[1]) <= rr) continue;
        const rr2 = mul(r, r),
          den = diff(mul(b, b), rr2),
          h = diff(interval(box[y][0]), sy);
        if (den[0] <= 0) continue;
        const off = mul(r, sqrt(add(den, mul(a, a)))),
          ab = mul(a, b);
        const m = add(sx, mul(h, div(diff(ab, off), den)));
        const n = add(sx, mul(h, div(add(ab, off), den)));
        stats.tangentRoots++;
        left = Math.min(left, m[1], n[1]);
        right = Math.max(right, m[0], n[0]);
      }
      lo = Math.max(lo, left);
      hi = Math.min(hi, right);
    }
    if (!(lo < hi)) continue;
    stats.darkIntervals++;
    lit = lit.flatMap(([a, b]) =>
      [
        [a, Math.min(b, lo)],
        [Math.max(a, hi), b],
      ].filter(([l, h]) => l <= h),
    );
  }
  return { parts: lit.map((pair) => box.map((v, k) => (k === x ? pair : v))), stats };
}
