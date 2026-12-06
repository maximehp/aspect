// All visits to the same homogeneous body share the absorbed power.
// The reduced isotropic source f is bounded by alpha P and has integral
// at most alpha Q/(4 pi n^2 sigma_a). Straight backward travel to the
// previous extinction therefore cannot find peak brightness everywhere.
import { interval as I, add, mul, div, pi, beerEnclosure, logRatio } from '../elementary-interval.js';
import { cubeRootUpper } from './volume-collision-response.js';
const one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const positive = (x) => Math.max(0, x);
const low = (a, b) => positive(mul(I(a), I(b))[0]);
const high = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
function logarithmicMean(a, b) {
  const l = I(Math.min(a, b)),
    h = I(Math.max(a, b));
  if (!l[0] || l[0] === h[0]) return h[0];
  const width = sub(h, l),
    log = logRatio(l, h, width);
  return log[0] > 0 ? Math.min(h[0], div(width, log)[1]) : h[0];
}
// A missing halfspace at optical clearance x costs at most
// E2(x)/2 <= exp(-x)/(2(1+x)). Indeed 1/mu-1 for uniform mu
// stochastically dominates a unit exponential. The bound is log convex.
function outside(x) {
  const a = I(positive(x));
  return div(beerEnclosure(a[0]), mul(I(2), add(one, a)))[1];
}
function height(face, p) {
  const d = p.map((v, j) => sub(I(face.origin[j]), v));
  return positive(d.reduce((s, x, j) => add(s, mul(x, face.normal[j])), I(0))[0]);
}
export function volumeDeficit(body, material, peak, power, source) {
  if (!power || (material.phase ?? 'isotropic') !== 'isotropic' || material.anisotropy) return;
  const scale = mul(mul(I(4), pi), mul(I(material.ior), I(material.ior)));
  const channels = peak.map((P, c) => {
    const absorption = I(material.absorption[c]),
      s = I(material.scattering[c]),
      sigma = add(absorption, s);
    if (!(P > 0 && absorption[0] > 0 && s[0] > 0 && Number.isFinite(power[c]))) return;
    const alpha = div(s, sigma);
    const volume = div(I(power[c]), mul(mul(scale, absorption), I(P)))[1];
    const radius = cubeRootUpper(div(mul(I(3), I(volume)), mul(I(4), pi))[1]);
    if (!Number.isFinite(radius)) return;
    // Rearranging f to a saturated ball bounds its convolution with the
    // whole straight-flight kernel by alpha P (1-exp(-sigma radius)).
    const tail = beerEnclosure(high(sigma[1], radius))[0];
    let missing = positive(sub(one, mul(alpha, sub(one, I(tail))))[0]);
    let excessRadius;
    // Above the clean ceiling C, only power tagged before its first
    // reset can fill the remaining P-C. Rearrange just this excess.
    if (source && source.clean[c] < P) {
      const gap = sub(I(P), I(source.clean[c]));
      const denominator = mul(mul(scale, absorption), gap);
      if (denominator[0] > 0) {
        const excess = div(I(source.exceptional[c]), denominator);
        excessRadius = cubeRootUpper(div(mul(I(3), excess), mul(I(4), pi))[1]);
        if (Number.isFinite(excessRadius)) {
          const unfilled = mul(div(gap, I(P)), beerEnclosure(high(sigma[1], excessRadius)));
          missing = Math.max(missing, sub(one, mul(alpha, sub(one, unfilled)))[0]);
        }
      }
    }
    return { sigma, volume, radius, excessRadius, missing, peak: high(alpha[1], P) };
  });
  if (!channels.some(Boolean)) return;
  return {
    channels,
    // Mean source along a complete interior segment, weighted by survival
    // from its first endpoint. The caller certifies convex containment.
    along(p, q, length) {
      const heights = body.faces.map((f) => [height(f, p), height(f, q)]);
      return channels.map((channel) => {
        if (!channel) return Infinity;
        const { sigma, missing, peak } = channel;
        const depth = mul(sigma, length),
          a = positive(depth[0]),
          b = positive(depth[1]);
        const survival = beerEnclosure(a)[1];
        const mass = b > 0 ? Math.max(beerEnclosure(b)[0], div(sub(one, beerEnclosure(b)), I(b))[0]) : 1;
        if (!(mass > 0)) return peak;
        let loss = 0;
        for (const [h, k] of heights) {
          const x = outside(low(sigma[0], h)),
            y = outside(low(sigma[0], k));
          const mean = logarithmicMean(x, high(survival, y));
          loss = add(I(loss), div(I(mean), I(mass)))[1];
          if (loss >= missing) return peak;
        }
        return Math.min(peak, high(peak, add(sub(one, I(missing)), I(loss))[1]));
      });
    },
  };
}
