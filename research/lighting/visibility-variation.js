// Whole-equilibrium operator bound on receiver motion. No spatial light values
// are reconstructed from this certificate; it is not a renderer expression.
import {
  exact as q,
  addQ as add,
  subQ as sub,
  mulQ as mul,
  divQ as div,
  absQ as abs,
  crossQ,
} from '../../src/authored-scalar.js';
import { supportForm } from '../../src/shape-support.js';
const zero = q(0),
  one = q(1);
const cmp = (a, b) => sub(a, b).n;
const max = (a, b) => (cmp(a, b) >= 0n ? a : b);
const min = (a, b) => (cmp(a, b) <= 0n ? a : b);
const sum = (a) => a.reduce(add, zero);
const product = (a) => a.reduce(mul, one);
function extent(shape) {
  const f = supportForm(shape);
  const w = f.center.map((_, k) =>
    f.dual
      ? sum(f.dual.map((a, i) => mul(abs(a[k]), add(f.core[i], f.radius))))
      : add(abs(f.axisU[k]), abs(f.axisV[k])),
  );
  const bounds = w.map((v, k) => [sub(f.center[k], v), add(f.center[k], v)]);
  // Cauchy's projection formula is monotone under inclusion for convex bodies.
  // Sheet area is counted twice since its two oriented traces may differ.
  const area = f.dual
    ? mul(q(8), sum(w.map((v, k) => mul(v, w[(k + 1) % 3]))))
    : mul(q(8), sum(crossQ(f.axisU, f.axisV).map(abs)));
  const emission = (shape.emission ?? []).reduce(
    (out, t) => {
      const origin = w.map((v, k) => add(v, abs(sub(f.center[k], q(shape.center[k])))));
      const mass = product(origin.flatMap((z, k) => Array(t.powers[k]).fill(z)));
      return out.map((v, k) => add(v, mul(mass, abs(q(t.rgb[k])))));
    },
    [zero, zero, zero],
  );
  return { bounds, area, emission, rho: shape.color.map(q) };
}
const boxDistance = (a, b) => a.reduce((l, [x, y], k) => max(l, max(sub(x, b[k][1]), sub(b[k][0], y))), zero);
export function variationCertificate(pose) {
  const supports = pose.shapes.map(extent),
    lamp = pose.lightPosition.map((x) => [q(x), q(x)]);
  const sup = [0, 1, 2].map((k) => {
    let supply = zero,
      rho = zero;
    for (const s of supports) {
      const d = boxDistance(lamp, s.bounds),
        amp = mul(s.rho[k], q(pose.lampRGB[k]));
      if (amp.n && !d.n) return null;
      supply = max(supply, add(s.emission[k], amp.n ? div(amp, mul(d, d)) : zero));
      rho = max(rho, s.rho[k]);
    }
    return cmp(rho, one) < 0n ? div(supply, sub(one, rho)) : null;
  });
  return {
    sup,
    reflected(owner, from, to, normalChange = zero) {
      // The caller supplies points on this owner's oriented surface and a bound
      // on the Euclidean change of its unit normal.
      const delta = sum(from.map((x, k) => abs(sub(q(x), q(to[k])))));
      const span = from.map((x, k) => [min(q(x), q(to[k])), max(q(x), q(to[k]))]);
      const others = supports.filter((_, i) => i !== owner);
      if (!others.length) return [zero, zero, zero];
      const gaps = others.map((s) => boxDistance(span, s.bounds));
      const d = gaps.reduce(min);
      if (!d.n || cmp(delta, d) >= 0n) return null;
      // Common visible source points. Use pi > 3 to keep arithmetic rational.
      const smooth = sum(
        others.map((s, i) => {
          const h = gaps[i];
          return div(mul(s.area, add(div(mul(q(6), delta), h), normalChange)), mul(q(3), mul(h, h)));
        }),
      );
      // A change of first hit must pass a blocker tangent. At either endpoint
      // its directions lie in a 2 asin(delta/d) spherical silhouette tube.
      const ratio = div(delta, d);
      const tube = min(one, mul(q(others.length), add(mul(q(8), ratio), mul(q(4), mul(ratio, ratio)))));
      const mass = min(q(2), add(smooth, mul(q(2), tube)));
      return sup.map((S, k) => (S ? mul(mul(S, supports[owner].rho[k]), mass) : null));
    },
  };
}
