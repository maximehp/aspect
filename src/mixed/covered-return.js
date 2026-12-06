// A smaller parallel surface can see the larger support over an entire
// cosine cone. Bound escape around its edges and gas interception in
// the gap. This closes mutual exchange on the two physical sides for
// every position, including hidden positions, before any observations.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const plus = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
const ratio = (a, b) => (b > 0 ? div(I(a), I(b))[1] : Infinity);

// Upper on the GGX/Smith azimuth mean relative to Lambert for all
// incoming cosines <= u and every outgoing cosine. Write the normal
// distribution as alpha²*(1+K/(a+b cos(phi)))². Its two reciprocal
// means are 1/sqrt(LU) and (L+U)/(2(LU)^(3/2)), L=a-b,U=a+b.
// L >= alpha²*(ci+co)², U >= 1-ci², K <= (ci+co)².
// Each Smith denominator is >= alpha and >= twice its cosine.
export function grazingMean(alpha, u) {
  if (!alpha) return 1;
  const tangent = sqrt(sub(one, mul(I(u), I(u))))[0];
  const slope = plus(0.5, ratio(u, alpha));
  const inverse = ratio(1, mul(I(alpha), I(alpha))[0]);
  return Math.min(times(inverse, inverse), plus(1, times(ratio(slope, tangent), plus(2, inverse))));
}
function margin(outer, inner, k) {
  return Math.min(
    ...axes
      .filter((j) => j !== k)
      .flatMap((j) => [sub(I(inner[j][0]), I(outer[j][0]))[0], sub(I(outer[j][1]), I(inner[j][1]))[0]]),
  );
}
function distance(a, b, sign) {
  return sign === 1 ? sub(a, b) : sub(b, a);
}
export function coveredReturns(room, boxes, donors, peak, outside) {
  const proofs = [];
  for (const a of donors) {
    const k = a.box.planeAxis;
    if (k === undefined || a.glossy || !a.box.inner) continue;
    for (const b of donors) {
      if (b.box.planeAxis !== k || !b.box.inner) continue;
      const gap = margin(a.box.inner, b.box, k);
      if (!(gap > 0)) continue;
      const sign = b.box[k][0] > a.box[k][1] ? 1 : -1;
      const depth = distance(b.box[k], a.box[k], sign);
      if (!(depth[0] > 0 && depth[1] < gap)) continue;
      if (
        !clearBoxFlight(
          a.box,
          b.box,
          boxes.filter((o) => o !== a.box && o !== b.box),
        )
      )
        continue;
      const n = axes.map((j) => I(j === k ? sign : 0));
      const alpha = b.glossy ? room.rectangles[b.i].material.roughness : undefined;
      const u = ratio(depth[1], gap),
        grazing = times(times(u, u), grazingMean(alpha, u));
      const scatter = room.media[0].scattering;
      const escape = scatter.map((s) => Math.min(1, plus(grazing, times(s, ratio(depth[1], u)))));
      // A straight ray to a donor beyond the cover must have walked
      // transversely from that donor past the cover's nearest edge.
      const minimum = new Map();
      for (const d of donors) {
        const far = distance(d.box[k], b.box[k], sign);
        const edge = margin(b.box.inner, d.box, k);
        if (!(far[0] > 0 && edge > 0)) continue;
        const height = distance(d.box[k], a.box[k], sign)[0];
        minimum.set(d.i, div(mul(I(height), I(edge)), I(far[1]))[0]);
      }
      const external = outside(a, n, { omit: b.i, minimum });
      const front = [],
        back = [];
      for (const c of axes) {
        const gain = times(a.rho[c], b.rho[c]);
        const drive = times(a.rho[c], plus(external[c], times(b.rho[c], times(peak[c], escape[c]))));
        const cap = times(a.rho[c], peak[c]);
        const value = Math.min(cap, ratio(drive, sub(one, I(gain))[0]));
        front.push(value);
        back.push(times(b.rho[c], Math.min(peak[c], plus(value, times(peak[c], escape[c])))));
      }
      proofs.push({ a: a.i, b: b.i, k, sign, depth, gap, grazing, escape, external, front, back });
    }
  }
  return proofs;
}
