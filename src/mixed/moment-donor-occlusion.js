// Receiver-independent all-winding exclusion. In the meridian M·(P-C)=0,
// the donor rectangle cuts out one line segment. Both endpoints of its
// projection onto each seat-edge normal are obtained by a linear division.
// No rotation, Fresnel evaluation or sampling is required.
import { interval as I, add, div, mul } from '../elementary-interval.js';

const neg = ([l, h]) => [-h, -l];
const sub = (a, b) => add(a, neg(b));
const sq = ([l, h]) => {
  const a = Math.max(-h, l, 0),
    b = Math.max(-l, h);
  return [Math.max(0, mul(I(a), I(a))[0]), mul(I(b), I(b))[1]];
};
const quotient = (a, b) => (b[0] > 0 ? div(a, b) : b[1] < 0 ? div(neg(a), neg(b)) : undefined);
const lowerThan = (a, b) => a[1] < b[0];

export function momentDonorOcclusion(center, radius, up, axes, domain, gates, parts) {
  if (!gates.length || !parts.length) return;
  const boxes = parts.map((p) => p.map(([l, h], k) => sub([l, h], I(center[k]))));
  const level = boxes[0][up],
    r2 = sq(I(radius));
  const screens = gates.map(({ h, ranges }) => {
    const sign = center[up] >= domain[up][0] ? 1 : -1;
    const H = sub(I(sign * h), I(sign * domain[up][0])),
      D = sub(I(sign * center[up]), I(sign * h));
    const edges = ranges.flatMap(([l, u], i) => [
      { k: axes[i], side: 1, b: sub(I(center[axes[i]]), I(l)) },
      { k: axes[i], side: -1, b: sub(I(u), I(center[axes[i]])) },
    ]);
    return { d2: sq(D), h2: sq(H), D, edges: edges.map((e) => ({ ...e, hb: mul(H, e.b) })) };
  });
  return (point, d, w) => {
    w.momentGateReads = (w.momentGateReads ?? 0) + 1;
    const v = point.map((x, k) => sub(I(x), I(center[k])));
    const direction = d.map(I);
    const m = v.map((_, k) =>
      sub(mul(v[(k + 1) % 3], direction[(k + 2) % 3]), mul(v[(k + 2) % 3], direction[(k + 1) % 3])),
    );
    const transverse = add(sq(m[axes[0]]), sq(m[axes[1]])),
      norm2 = add(transverse, sq(m[up]));
    const d2 = direction.reduce((s, x) => add(s, sq(x)), I(0));
    if (!(d2[0] > 0)) return false;
    const impact2 = div(norm2, d2);
    const valid = screens.filter((screen) => {
      w.momentGateHeightTests = (w.momentGateHeightTests ?? 0) + 1;
      // Lowest point in this orbit plane is C_up-r*|M_transverse|/|M|.
      return lowerThan(r2, screen.d2) || lowerThan(mul(r2, transverse), mul(screen.d2, norm2));
    });
    if (!valid.length) return false;
    const fixed = neg(mul(m[up], level));
    for (const box of boxes) {
      const line = box.slice();
      let empty = false;
      for (const [i, k] of axes.entries()) {
        const other = axes[1 - i],
          span = quotient(sub(fixed, mul(m[other], box[other])), m[k]);
        if (!span) continue;
        w.momentLineDivisions = (w.momentLineDivisions ?? 0) + 1;
        line[k] = [Math.max(box[k][0], span[0]), Math.min(box[k][1], span[1])];
        if (line[k][0] > line[k][1]) {
          empty = true;
          break;
        }
      }
      if (empty) continue;
      const covered = valid.some(({ h2, D, edges }) =>
        edges.every(({ k, side, b, hb }) => {
          const range = add(b, side > 0 ? line[k] : neg(line[k]));
          // At a donor point s metres inward of this edge, every exterior
          // line of impact |M| clears the inner side if Hb+Ds exceeds
          // |M| hypot(H,s). This margin is concave on the entire segment.
          return range.every((x) => {
            w.momentEdgeEndpoints = (w.momentEdgeEndpoints ?? 0) + 1;
            const s = I(x),
              lhs = add(hb, mul(D, s));
            return lhs[0] > 0 && lowerThan(mul(impact2, add(h2, sq(s))), sq(lhs));
          });
        }),
      );
      if (!covered) return false;
    }
    return true;
  };
}
