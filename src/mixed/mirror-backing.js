// Cosine flux escaping the edges of a finite opaque sheet behind a mirror.
// Average the exact half-plane slope tail over the physical mirror area.
import { exact, absQ, addQ, subQ, mulQ, divQ, dotQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
const axes = [0, 1, 2],
  one = exact(1),
  two = exact(2);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const span = (g, m) => addQ(absQ(dotQ(g, m.axisU)), absQ(dotQ(g, m.axisV)));
export function mirrorBacking(room, index) {
  const m = sheetChart(room.rectangles[index]),
    M = crossQ(m.axisU, m.axisV),
    mm = dotQ(M, M);
  let chosen;
  for (const [receiver, r] of room.rectangles.entries()) {
    if (
      receiver === index ||
      r.emission ||
      !['diffuse', 'mirror', 'glossy'].includes(r.material?.kind ?? 'diffuse')
    )
      continue;
    const b = sheetChart(r),
      B = crossQ(b.axisU, b.axisV),
      bb = dotQ(B, B);
    if (!bb.n || !mm.n) continue;
    const cross = crossQ(B, M),
      tilt = sqrt(I(divQ(dotQ(cross, cross), mulQ(bb, mm))))[1];
    if (4 * tilt >= 1) continue;
    const delta = m.center.map((v, j) => subQ(v, b.center[j])),
      offset = dotQ(B, delta),
      extent = span(B, m);
    if (subQ(absQ(offset), extent).n <= 0n) continue;
    const length = sqrt(I(bb)),
      height = div(I(addQ(absQ(offset), extent)), length)[1];
    const n = B.map((v) => div(I(offset.n > 0n ? v : subQ(exact(0), v)), length));
    const dual = [crossQ(b.axisV, B), crossQ(B, b.axisU)].map((v) => v.map((w) => divQ(w, bb)));
    let rim = 0;
    for (const g of dual) {
      const centre = dotQ(g, delta),
        u = absQ(dotQ(g, m.axisU)),
        v = absQ(dotQ(g, m.axisV));
      const w = addQ(u, v),
        dominant = subQ(u, v).n > 0n ? u : v,
        norm = sqrt(I(dotQ(g, g)));
      for (const s of [-1, 1]) {
        const near = subQ(subQ(one, mulQ(exact(s), centre)), w);
        if (near.n < 0n) {
          rim = 1;
          break;
        }
        const l = div(I(near), norm),
          h = div(I(addQ(near, mulQ(two, dominant))), norm);
        const h2 = mul(I(height), I(height));
        const L = sqrt(add(mul(l, l), h2)),
          H = sqrt(add(mul(h, h), h2));
        const numerator = add(div(h2, add(L, l)), div(h2, add(H, h)));
        const tail = div(numerator, mul(I(2), add(L, H)))[1];
        rim = add(I(rim), I(tail))[1];
      }
    }
    const score = add(I(rim), mul(I(4), I(tilt)))[1];
    if (!(score < (chosen?.score ?? 1))) continue;
    chosen = {
      receiver,
      height,
      rim,
      tilt,
      score,
      normal: n,
      // gap is a lower Euclidean separation from the entire emitting domain.
      // A source inside the narrow gap can precede the backing. Such rays
      // satisfy |cos(theta)| <= height/gap.
      projectedDonor(d, gap) {
        const front = mul(I(0.5), sub(I(1), mul(n[d.axis], I(d.sign))))[1];
        const t = gap > 0 ? Math.min(1, div(I(height), I(gap))[1]) : 1;
        return Math.min(1, add(add(I(front), I(score)), mul(I(t), I(t)))[1]);
      },
      frontHeight(bounds) {
        const delta = bounds.map((r, j) => sub(r, I(m.center[j])));
        const centre = axes.reduce((s, j) => add(s, mul(n[j], delta[j])), I(0));
        return Math.max(0, add(centre, div(I(extent), length))[1]);
      },
      rearFraction(gap) {
        const t = gap > 0 ? Math.min(1, div(I(height), I(gap))[1]) : 1;
        return Math.min(1, add(I(rim), mul(I(t), I(t)))[1]);
      },
    };
  }
  return chosen;
}
