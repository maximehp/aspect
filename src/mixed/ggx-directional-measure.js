// Bounds for the authored single-scatter GGX conductor against the
// normalized cosine measure. Works for any nonnegative incident radiance.
import { interval as I, add, mul, div, sqrt } from '../elementary-interval.js';
const one = I(1),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const square = (v) => {
  const x = [Math.max(0, v[0], -v[1]), Math.max(-v[0], v[1])];
  return mul(x, x);
};
const dot = (a, b) => a.reduce((s, v, j) => add(s, mul(v, b[j])), I(0));
function normalise(delta) {
  const len = sqrt(delta.reduce((s, v) => add(s, square(v)), I(0)));
  return len[0] > 0
    ? delta.map((v) => {
        const r = div(v, len);
        return [Math.max(-1, r[0]), Math.min(1, r[1])];
      })
    : undefined;
}
export function directionsBetween(a, b) {
  return normalise(a.map((x, j) => sub(b[j], x)));
}
export function ggxDirectionalMeasure(alpha) {
  if (!(alpha > 0 && alpha <= 1)) return;
  const a = I(alpha),
    a2 = mul(a, a),
    base = div(a2, I(4))[0],
    top = div(one, mul(a2, a2))[1];
  // A narrower lobe than this arithmetic can resolve still requires a
  // different evaluation. Leave such a material outside this construction.
  if (!(base > 0 && Number.isFinite(top))) return;
  function smith(c) {
    const s = sqrt(add(a2, mul(sub(one, a2), square(c))));
    return add(c, s);
  }
  // The ideal reflection and wi differ by at most 2 sin(theta_h).
  // Thus at t=sin(theta_h), the other cosine is at least c-2t.
  // Minimize the resulting denominator over the full hemisphere.
  // Smith >= max(alpha+x,2x). On either affine piece the only
  // possible interior minimum is the smaller derivative root.
  function directionalPeak(c) {
    if (!(c > 0) || alpha === 1) return top;
    const beta = sub(one, a2);
    if (!(beta[0] > 0)) return top;
    const C = I(c);
    let minimum = Infinity;
    function admit(t) {
      const x = Math.max(0, sub(C, mul(I(2), t))[0]);
      const mask = Math.max(add(a, I(x))[0], 2 * x);
      const factor = add(a2, mul(beta, square(t)));
      minimum = Math.min(minimum, mul(I(mask), square(factor))[0]);
    }
    admit(I(0));
    admit(mul(I(0.5), C));
    if (c > alpha) admit(mul(I(0.5), sub(C, a)));
    // With mask proportional to h-2t the stationary equation is
    // 5 beta t² - 2 beta h t + alpha² = 0.
    for (const h of [C, add(C, a)]) {
      const b = mul(beta, h);
      const disc = sub(square(b), mul(I(5), mul(beta, a2)));
      if (disc[1] < 0) continue;
      const den = add(b, sqrt([Math.max(0, disc[0]), disc[1]]));
      if (!(den[0] > 0)) return top;
      admit(div(a2, den));
    }
    const den = mul(I(minimum), smith(C));
    return den[0] > 0 ? div(a2, den)[1] : top;
  }
  function ratio(n, outgoing, incoming) {
    const cos = (d) => {
      if (!d) return [0, 1];
      const v = dot(n, d);
      return [Math.max(0, Math.min(1, v[0])), Math.max(0, Math.min(1, v[1]))];
    };
    const H = outgoing && incoming && normalise(incoming.map((v, j) => add(v, outgoing[j])));
    const ch = cos(H),
      co = cos(outgoing),
      ci = cos(incoming);
    // 1-(1-alpha²)cos²(theta_h) stays positive, including at the
    // specular peak. Keep alpha² and the complementary sine separately.
    const ss = sub(one, square(ch));
    const den = add(a2, mul(sub(one, a2), [Math.max(0, ss[0]), Math.min(1, ss[1])]));
    const D = div(a2, square(den)),
      f = div(D, mul(smith(ci), smith(co)));
    const limit = outgoing && incoming ? top : directionalPeak(Math.max(co[0], ci[0]));
    return f.every(Number.isFinite) ? [Math.max(base, f[0]), Math.min(limit, top, f[1])] : [base, top];
  }
  return { base, top, ratio, direction: (v) => normalise(v.map(I)) };
}
