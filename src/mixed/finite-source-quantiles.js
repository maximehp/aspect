// Fubini in the finite emitter: the two exposed fractions on either side
// of one rounded shadow are monotone in signed floor depth. Their level
// sets are half-lines. Each emitter-mass interval has a pair of enclosing
// physical tangent cuts, including the fully dark and fully exposed ends.
import { at, dot } from './geometry.js';
import { clippedMoments } from './source-moment-field.js';
export function finiteSourceQuantiles(
  { A, B, depth, y, limb, lamp, U, V, axis, travel, smooth, areaRound },
  t,
  count,
) {
  if (!(t >= travel[0] && t <= travel[1]) || !Number.isInteger(count) || count < 1 || count > 64) return;
  const q = at(lamp.vertices[0], axis, t),
    qx = dot(q, A),
    qy = dot(q, B) - y;
  const ax = dot(A, U),
    ay = dot(A, V),
    bx = dot(B, U),
    by = dot(B, V);
  let evaluations = 0;
  function above(x, side, s) {
    evaluations++;
    const m = limb(x)[side ? 0 : 1],
      a = qy - m * (qx - x),
      b = bx - m * ax,
      c = by - m * ay;
    const lo = a + Math.min(0, b) + Math.min(0, c),
      hi = a + Math.max(0, b) + Math.max(0, c);
    // The left exposed fraction lies above the upper tangent; the
    // right fraction lies below the lower tangent.
    if (s === 0) return side ? lo < 0 : hi > 0;
    if (s === 1) return side ? hi <= 0 : lo >= 0;
    return clippedMoments(side ? -a : a, side ? -b : b, side ? -c : c, 0)[0][0] >= s;
  }
  const levels = [0, 1].map((side) =>
    Array.from({ length: count + 1 }, (_, j) => {
      const s = j / count;
      let [l, h] = depth;
      if (above(l, side, s) === !!side) return [l, l];
      if (above(h, side, s) !== !!side) return [h, h];
      while (h - l > 1e-9) {
        const m = (l + h) / 2;
        if (m === l || m === h) break;
        if (above(m, side, s) === !!side) h = m;
        else l = m;
      }
      return [l, h];
    }),
  );
  return { axis: A, depth, levels, count, smooth, areaRound, evaluations };
}

// The monotone height sweep bounds each exposed half-line at every
// emitter-mass level. Integrate its intersection with [lo,hi] and also
// its complement, so a common translation of the opening is retained.
export function exposedDepthFraction(ends, side, width, work) {
  const { depth, count } = ends[0],
    edge = depth[side];
  const spans = [0, 1].map((j) =>
    Array.from({ length: count }, (_, i) => {
      const x = ends.map((q) => q.levels[side][i + 1 - j][j ^ side]);
      const tip = (j === side ? Math.min : Math.max)(...x);
      return side ? [tip, edge] : [edge, tip];
    }),
  );
  return (lo, hi, upper) => {
    work.sourceFractions++;
    if (!(width[1] > 0)) return upper ? 1 : 0;
    const j = Number(upper);
    let inside = 0,
      outside = 0;
    for (const [l, h] of spans[j]) inside += Math.max(0, Math.min(hi, h) - Math.max(lo, l));
    for (const [l, h] of spans[1 - j])
      outside += Math.max(0, h - l - Math.max(0, Math.min(hi, h) - Math.max(lo, l)));
    const eps = 2e-9 + 2 * Math.max(...ends.map((q) => q.areaRound)) * (depth[1] - depth[0]);
    const ins = inside / count + (j ? eps : -eps),
      out = outside / count + (j ? -eps : eps);
    if (j) return Math.min(1, width[0] > 0 ? ins / width[0] : 1, 1 - Math.max(0, out) / width[1] + 1e-10);
    return Math.max(0, ins / width[1], width[0] > 0 ? 1 - out / width[0] - 1e-10 : 0);
  };
}
