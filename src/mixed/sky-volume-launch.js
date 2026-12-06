// Integrate the same finite slit law as the straight sky donor, before
// choosing an air collision or another material. The lost external solid
// angle can bias position. Carry the actual support for the next distance.
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
import { sharedSkyDepth } from './shared-sky-depth.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (x) => mul(x, x),
  scale = (x, s) => mul(x, I(s));
export function skyVolumeLaunch(d, work, cache) {
  const s = d.skyDonor,
    { x, z, G, E, sign } = s;
  for (const k of [
    'depthEndpoints',
    'depthFallbacks',
    'newDepthIntegrals',
    'retainedDepthIntegrals',
    'repeatedDepthIntegrals',
    'poleEvaluations',
    'translatedMoments',
  ])
    work[k] = 0;
  const integral = sharedSkyDepth(s, cache, work);
  return (face) => {
    const rows = [];
    const depth = sign > 0 ? face[x] : [-face[x][1], -face[x][0]];
    if (!Number.isFinite(s.exteriorCap)) return rows;
    for (const slab of s.slabs)
      for (const clear of slab.clear) {
        const l = Math.max(clear[0], face[z][0], s.gateZ[0][1]),
          h = Math.min(clear[1], face[z][1], s.gateZ[1][0]);
        if (l >= h) continue;
        const w = sub(I(h), I(l)),
          margin = Math.min(sub(I(l), s.emitterZ[0])[0], sub(s.emitterZ[1], I(h))[0]);
        if (!(margin > 0)) continue;
        const lo = Math.max(slab.l, depth[0], add(G, div(mul(sub(G, E), w), I(margin)))[1]),
          hi = Math.min(slab.h, depth[1]);
        if (lo >= hi) continue;
        const J = integral(lo, hi, G)?.total;
        if (!J || !(J[0][0] > 0)) continue;
        const H = div(J[1], J[0]),
          a = sub(I(lo), G)[0],
          b = sub(I(hi), G)[1];
        if (!(H[0] > 0 && b > a && a > 0)) continue;
        const t = Math.max(0, Math.min(1, div(sub(I(b), H), sub(I(b), I(a)))[1]));
        const inv = add(div(I(t), sq(I(a))), div(sub(I(1), I(t)), sq(I(b))));
        const du = div(sq(w), I(6));
        const T = I(Math.max(1, add(add(I(1), div(J[4], J[0])), mul(du, inv))[1]));
        const path = add(sqrt(add(div(add(J[2], J[6]), J[0]), du)), scale(sqrt(T), s.spill));
        const optical = div(mul(mul(J[0], sq(w)), s.plate(sqrt(T))), mul(H, sq(T)));
        const loss = scale(mul(w, sub(I(hi), I(lo))), s.exteriorCap);
        const unit = s.coating.map((v, c) =>
          Math.max(0, mul(v, sub(mul(optical, beerEnclosure(mul(path, s.sigma[c])[1])), loss))[0]),
        );
        if (!unit.some((v) => v > 0)) continue;
        const mean = face.slice();
        mean[x] = sign > 0 ? [lo, hi] : [-hi, -lo];
        mean[z] = [l, h];
        rows.push({ p: { mass: I(1), mean, variance: I(0) }, unit });
      }
    return rows;
  };
}
