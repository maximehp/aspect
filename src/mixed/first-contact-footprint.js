// Before its first encounter a dielectric terminates the history. A clear
// rectangular facing footprint restricts both matte illumination and the
// fraction collected through the opposing face of the same physical gap.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { subQ, dotQ } from '../authored-scalar.js';
import { backingFootprint } from './convex-matte-backing.js';
const one = I(1),
  zero = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const dot = (a, b) => a.reduce((x, q, j) => add(x, mul(q, b[j])), zero);
const delta = (a, b) => a.map((v, j) => sub(v, b[j])),
  diff = (a, b) => a.map((v, j) => subQ(v, b[j]));
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
export function footprintEscape(gap, widths, margins) {
  const D = I(gap),
    d2 = mul(D, D);
  if (!margins) {
    // Integral of the two opposite half-plane margins over one whole width.
    return Math.min(
      1,
      widths.reduce((s, w) => {
        const W = I(w),
          r = sqrt(add(mul(W, W), d2));
        return plus(s, mul(div(D, W), sub(one, div(D, add(W, r))))[1]);
      }, 0),
    );
  }
  if (margins.some((q) => q < 0)) return 1;
  return Math.min(
    1,
    margins.reduce((s, m) => {
      const M = I(m),
        r = sqrt(add(mul(M, M), d2));
      return plus(s, div(d2, mul(I(2), mul(r, add(r, M))))[1]);
    }, 0),
  );
}
export function absorbingFootprints(room, solidBody, sides, blocks, mirror) {
  const groups = new Map();
  if (!solidBody) return groups;
  for (const [id, solid] of room.solids.entries()) {
    if (solid.material?.kind !== 'dielectric') continue;
    const body = solidBody(id);
    if (!body) continue;
    const owner = room.rectangles.length + id;
    for (const [face, f] of body.faces.entries()) {
      const P = f.points;
      if (P.length !== 4) continue;
      const E = [diff(P[1], P[0]), diff(P[3], P[0])];
      if (dotQ(...E).n || diff(P[2], P[1]).some((q, j) => subQ(q, E[1][j]).n)) continue;
      const widths = E.map((e) => sqrt(I(dotQ(e, e)))[0]);
      const dual = E.map((e) => e.map((v) => div(I(v), I(dotQ(e, e)))));
      for (const s of sides) {
        if (s.law) continue;
        const link = backingFootprint(f, s.chart, blocks, s.id, owner);
        if (!link || link.side !== s.side) continue;
        const origin = link.origin.map(I),
          gap = link.gap[1],
          mean = footprintEscape(gap, widths);
        const uv = (cell) => dual.map((e) => dot(e, delta(cell, origin)));
        function mirrorShare(cell, F) {
          if (!mirror) return 0;
          const h = dot(s.unit, delta(mirror.box, cell));
          if (h[1] <= 0) return 0;
          if (h[0] <= gap) return 1;
          const multiplier = div(link.gap, h),
            shift = dual.map((e) => mul(multiplier, dot(e, delta(mirror.box, cell))));
          if (F)
            return F.every((q, j) => {
              const u = add(q, shift[j]);
              return u[0] >= 0 && u[1] <= 1;
            })
              ? 0
              : 1;
          return Math.min(
            1,
            shift.reduce((v, q) => plus(v, plus(Math.max(0, -q[0]), Math.max(0, q[1]))), 0),
          );
        }
        const whole = { escape: mean, mirror: mirrorShare(link.box), gap };
        const record = {
          owner,
          face,
          whole,
          at(cell) {
            const F = uv(cell);
            if (F.some((q) => q[0] < 0 || q[1] > 1)) return;
            const margins = F.flatMap((q, j) => [
              mul(I(widths[j]), I(q[0]))[0],
              mul(I(widths[j]), sub(one, I(q[1])))[0],
            ]);
            return { escape: footprintEscape(gap, widths, margins), mirror: mirrorShare(cell, F), gap };
          },
        };
        if (!groups.has(s)) groups.set(s, []);
        groups.get(s).push(record);
      }
    }
  }
  return groups;
}
export function hiddenMatteUpper(s, stop, weights, ingress, sigma) {
  const upper = [0, 0, 0];
  for (const [i, { t, peak }] of s.lamps.entries())
    for (const c of [0, 1, 2]) {
      if (!weights[i][c]) continue;
      const lamp = ingress.perLamp[i],
        M = lamp.firstScatter?.coupledCommon[c] ?? Math.max(lamp.common[c], peak[c].previousCommon);
      const scattered = Math.min(1, plus(stop.escape, times(2 * stop.gap, sigma[c][1])));
      const mirror = times(stop.mirror, t.mirrorPupil);
      upper[c] = plus(
        upper[c],
        times(times(weights[i][c], s.color[c]), Math.min(1, plus(times(scattered, M), mirror))),
      );
    }
  return upper;
}
