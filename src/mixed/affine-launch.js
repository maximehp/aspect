// Any nonnegative affine receiving cosine numerator on a rectangular
// launch is its four corner values times the bilinear partition of unity.
// Settle the incident and outgoing distance inequality on each positive
// measure separately. The next receiver never revisits the illumination.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { finish, dominance, mergeLandings } from './spatial-landing.js';
import { apertureClearance } from './aperture-shadow.js';
const O = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a);
export function affineLaunch(target, H, x, z, left, right, sigma, source, work = {}) {
  const box = target.slice();
  for (const j of [x, z]) {
    box[j] = [Math.max(target[j][0], source[j][0]), Math.min(target[j][1], source[j][1])];
    if (!(box[j][0] < box[j][1])) return;
  }
  const [a, b] = box[x].map(I),
    [l, h] = box[z].map(I),
    [L, U] = target[x].map(I),
    dx = sub(b, a);
  const ends = [left, right].map((F) => box[z].map(F));
  const rows = [];
  for (const i of [0, 1])
    for (const k of [0, 1]) {
      const X = add(a, div(mul(I(i + 1), dx), I(3))),
        V = div(sq(dx), I(18)),
        t = div(sub(X, L), sub(U, L));
      const correction = sub(mul(sub(X, L), sub(U, X)), V);
      const corner = target.slice();
      corner[x] = i ? b : a;
      corner[z] = k ? h : l;
      const channels = sigma.map((s, c) => {
        function moment(j, r) {
          const [p, q] = ends[j],
            delta = (n) => sub(q[c][n], p[c][n]);
          return div(
            k ? sub(delta(r + 1), mul(l, delta(r))) : sub(mul(h, delta(r)), delta(r + 1)),
            sub(h, l),
          );
        }
        const m = moment(0, 0);
        if (!(m[0] > 0)) return;
        const R = add(mul(sub(I(1), t), moment(0, 4)), mul(t, moment(1, 4)));
        const D = add(sq(H), sub(div(R, m), correction));
        if (!(D[0] > 0)) return;
        const mean = target.slice();
        mean[x] = X;
        mean[z] = div(moment(0, 1), m);
        const variance = add(V, sub(div(moment(0, 2), m), sq(mean[z])));
        const power = div(
          mul(mul(mul(dx, m), H), beerEnclosure(mul(s, sqrt(D))[1])),
          mul(I(2), mul(pi, sq(D))),
        );
        if (power[0] > 0) return { mean, variance, power };
      });
      rows.push({ corner, channels });
    }
  work.affineLaunches = (work.affineLaunches ?? 0) + 1;
  return {
    box,
    rows,
    bind(g, color, counts = {}) {
      const depth = (p) => mul(I(g.sign), sub(p[g.b], g.targetBox[g.b]));
      if (depth(box)[0] < 0 || !g.blocks) return;
      const height = { axis: g.a, sign: g.donorSign, plane: g.plane };
      const parts = [];
      for (const { corner, channels } of rows) {
        const h = depth(corner);
        const laws = channels.map(
          (q, c) =>
            q && finish(g.targetBox, height, q.mean, q.variance, mul(h, mul(I(color[c]), q.power)), sigma[c]),
        );
        const first = laws.find(Boolean);
        if (!first) continue;
        const common = { ...first, gain: 1 };
        parts.push({
          ...common,
          power: laws.map((q) => (!q ? 0 : q === first ? q.gain : (dominance(common, q) ?? 0))),
        });
      }
      if (!parts.length) return;
      const clear = apertureClearance(box, g.targetBox, g.blocks, counts);
      if (!clear) return;
      counts.affineParts = (counts.affineParts ?? 0) + parts.length;
      const common = mergeLandings(parts, g.targetBox, height);
      if (!common) return;
      // Competing proofs take a maximum. These four terms instead
      // partition one positive measure, so merging their sum is safe.
      return {
        box: g.targetBox,
        parts,
        clear,
        restrict: (cell, stats) => (clear(cell, stats) ? common : undefined),
      };
    },
  };
}
