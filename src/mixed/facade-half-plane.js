// Cosine measure beyond a physical aperture edge, averaged over an entire
// affine emitting face. The remaining curved surface is centrally symmetric.
import { interval as I, add, mul, div, sqrt, angle, logRatio, pi } from '../elementary-interval.js';
const axes = [0, 1, 2],
  one = I(1),
  halfPi = mul(I(0.5), pi);
const neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const abs = (q) => [Math.max(0, q[0], -q[1]), Math.max(-q[0], q[1])];
export function edgeCosineMean(depth, margin, width, n) {
  // margin + width*t is a lower bound at every t in [-1,1].
  const D = I(depth),
    [forward, lateral, cross] = n.map(I);
  function values(h, integrated) {
    const H = I(h);
    if (h <= 0) return integrated ? mul(pi, H) : pi;
    const r = sqrt(add(mul(H, H), mul(D, D)));
    const phi = angle(div(D, H));
    if (!integrated)
      return add(
        mul(halfPi, add(mul(forward, sub(one, div(H, r))), mul(lateral, div(D, r)))),
        mul(I(0.5), mul(cross, phi)),
      );
    const rise = div(mul(H, H), add(D, r));
    const arcsinh = logRatio(D, add(H, r), add(H, rise));
    const radialLog = logRatio(D, r, rise);
    return add(
      mul(halfPi, add(mul(forward, sub(H, rise)), mul(lateral, mul(D, arcsinh)))),
      mul(I(0.5), mul(cross, add(mul(H, phi), mul(D, radialLog)))),
    );
  }
  const l = sub(I(margin), I(width)),
    h = add(I(margin), I(width));
  let out = Math.min(pi[1], values(l[0], false)[1]);
  if (width > 0)
    out = Math.min(out, div(sub(values(h[1], true), values(l[0], true)), mul(I(2), I(width)))[1]);
  return Math.max(0, out);
}
export function facadeComplement(body, gate, k, inward, faces) {
  const max = mul(halfPi, body.measure.area)[1];
  if ([gate.chart.axisU, gate.chart.axisV].some((v) => v.filter((q) => q.n).length !== 1)) return max;
  const t = axes.filter((j) => j !== k);
  let mass = I(0),
    flats = I(0);
  for (const axis of axes)
    for (const sign of [-1, 1]) {
      const f = body.measure.fullFlatFace(axis, sign);
      if (!f) continue;
      const depth = sub(gate.origin[k], f.cell[k]);
      let far = mul(I(inward), depth);
      for (const v of f.tangents) far = add(far, abs(v[k]));
      if (far[1] <= 0) {
        if (faces) faces.length = 0;
        return max;
      }
      const facing = mul(I(inward), f.normal[k]);
      const hemisphere = mul(halfPi, add(one, facing))[1];
      let total = I(0);
      for (const [i, j] of t.entries())
        for (const side of [-1, 1]) {
          const inset = mul(I(side), sub(I(gate.range[j][side > 0 ? 1 : 0]), f.cell[j]));
          const [large, small] = f.tangents.map((v) => abs(v[j])).sort((a, b) => b[0] - a[0]);
          const centre = sub(sub(inset, I(small[1])), sub(I(large[1]), I(large[0])))[0];
          const n = [
            Math.max(0, facing[1]),
            Math.max(0, mul(I(side), f.normal[j])[1]),
            abs(f.normal[t[1 - i]])[1],
          ];
          total = add(total, I(edgeCosineMean(far[1], centre, large[0], n)));
        }
      const cap = Math.min(hemisphere, total[1]);
      faces?.push({ area: f.area, hemisphere, cap });
      mass = add(mass, mul(f.area, I(cap)));
      flats = add(flats, f.area);
    }
  const rest = Math.max(0, sub(body.measure.area, flats)[1]);
  faces?.push({ area: I(rest), hemisphere: pi[1], cap: halfPi[1] });
  return Math.min(max, add(mass, mul(halfPi, I(Math.max(0, sub(body.measure.area, flats)[1]))))[1]);
}

// At the same physical point the cosine fractions F reaching the facade
// and G going straight to the entrance are disjoint, F+G <= H. Every
// other successful departure must pay at least one further outer albedo.
// Average F*(rho+(1-rho)*(H-F)) by concavity. For the centrally
// symmetric remainder only the mean F <= 1/2 and H <= 1 are needed.
export function returningFacade(faces, rho, prior) {
  if (!faces.length) return prior;
  const loss = sub(one, I(rho));
  let total = I(0);
  for (const { area, hemisphere, cap } of faces) {
    const a = add(I(rho), mul(loss, div(I(hemisphere), pi)));
    const limit = div(I(cap), pi);
    // A tangent at any nonnegative t is a global upper. Choose a point
    // near the constrained peak, then certify its affine maximum.
    const t = I(Math.min(limit[1], rho < 1 ? a[1] / (2 * (1 - rho)) : 0));
    const slope = sub(a, mul(I(2), mul(loss, t)));
    const bound = add(mul(loss, mul(t, t)), mul(slope, [0, limit[1]]));
    total = add(total, mul(area, mul(pi, bound)));
  }
  return Math.min(prior, total[1]);
}
