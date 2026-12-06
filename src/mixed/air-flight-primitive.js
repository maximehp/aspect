// Positive affine emission height divided by the 3/2 power of a
// quadratic squared distance. The same radial primitive integrates an
// oblique air chord and a continuous cone of air leading to a dielectric.
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  angle,
  logRatio,
  beerEnclosure,
} from '../elementary-interval.js';
const one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (a) => {
  const x = [Math.max(0, a[0], -a[1]), Math.max(-a[0], a[1])];
  return mul(x, x);
};
function signedLog(a, b) {
  const at = (x, y) =>
    y >= x
      ? logRatio(I(x), I(y), sub(I(y), I(x)))
      : logRatio(I(y), I(x), sub(I(x), I(y)))
          .map((v) => -v)
          .reverse();
  return [at(a[1], b[0])[0], at(a[0], b[1])[1]];
}
export function airFlightPrimitive(l, h, shift, k2, G, h0, slope, external, rate) {
  if (!(h > l && k2[0] > 0 && G[0] > 0)) return;
  const L = I(l),
    H = I(h),
    start = sub(L, shift),
    end = sub(H, shift),
    width = sub(H, L);
  const r = sqrt(add(k2, sq(start))),
    s = sqrt(add(k2, sq(end))),
    k = sqrt(k2),
    metric = sqrt(G);
  const a = add(h0, mul(slope, shift)),
    du = sub(div(end, s), div(start, r)),
    inv = sub(div(one, r), div(one, s));
  const mass = add(mul(div(a, k2), du), mul(slope, inv));
  const maxDist = add(external, mul(rate, [l, h]))[1];
  const maxRad = Math.max(r[1], s[1]);
  let length = add(I(maxDist), mul(metric, I(maxRad)))[1];
  const mid = mul(I(0.5), add(L, H)),
    z = sub(mid, shift),
    weight = add(h0, mul(slope, mid)),
    variance = div(sq(width), I(12));
  let low = 0,
    meanLength = Infinity;
  if (weight[0] > 0) {
    const offset = div(mul(slope, variance), weight);
    const d2 = add(k2, add(sq(z), add(variance, mul(I(2), mul(z, offset)))));
    if (d2[1] > 0) {
      const D = sqrt(I(d2[1]));
      low = div(mul(width, weight), mul(I(d2[1]), D))[0];
      meanLength = add(add(external, mul(rate, add(mid, offset))), mul(metric, D))[1];
    }
  }
  const scale = mul(G, metric);
  if (mass[0] > 0) {
    const den = sub(add(r, s), width);
    if (den[0] > 0) {
      const asinh = logRatio(den, add(add(r, s), width), mul(I(2), width));
      const first = add(shift, div(add(mul(a, inv), mul(slope, sub(asinh, du))), mass));
      const arctan = sub(angle(div(end, k)), angle(div(start, k)));
      const radial = div(add(mul(div(a, k), arctan), mul(slope, signedLog(r, s))), mass);
      length = Math.min(length, add(add(external, mul(rate, first)), mul(metric, radial))[1]);
    }
  }
  // Both estimates retain the same attenuation and angular law. The
  // positive Jensen estimate also covers close, nearly parallel endpoints.
  const f = div(I(Math.max(0, low)), scale)[0],
    g = div(I(Math.max(0, mass[0])), scale)[0];
  return (sigma) => {
    const e = (v) => beerEnclosure(Math.max(0, mul(sigma, I(v))[1]))[0];
    return Math.max(0, f > 0 ? mul(I(f), I(e(meanLength)))[0] : 0, g > 0 ? mul(I(g), I(e(length)))[0] : 0);
  };
}
