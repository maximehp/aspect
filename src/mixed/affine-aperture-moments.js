// Integrate the indicator of a single physical separation inequality
// on two source and two receiving coordinates. The m-th antiderivative
// of H is [x]+^m/m!. Integration by parts terminates at the actual degree
// of the projected height times the requested spatial moment (at most 3).
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { finish } from './spatial-landing.js';
const neg = (x) => [-x[1], -x[0]],
  sub = (x, y) => add(x, neg(y)),
  scale = (x, t) => mul(x, I(t));
const ratio = (x, y) => (y[1] < 0 ? div(neg(x), neg(y)) : div(x, y));
const mid = (x) => x[0] / 2 + x[1] / 2;
const sq = (x) => mul(x, x);
export function affineIntegral(offset, axes, work = {}) {
  return (degrees) => {
    function integrate(j, z, n) {
      if (j === axes.length) {
        work.primitives = (work.primitives ?? 0) + 1;
        if (!n) return I(Number(z[0] > 0));
        let t = I(1);
        const p = z.map((v) => Math.max(0, v));
        for (let i = 1; i <= n; i++) t = div(mul(t, p), I(i));
        return t;
      }
      const { ends, slope } = axes[j],
        m = degrees[j];
      function endpoint(x) {
        const powers = [I(1)];
        for (let i = 1; i <= m + 1; i++) powers.push(mul(powers[i - 1], x));
        if (!slope) return mul(div(powers[m + 1], I(m + 1)), integrate(j + 1, z, n));
        const y = add(z, scale(x, slope));
        let t = I(0);
        for (let k = m; k >= 0; k--)
          t = ratio(sub(mul(powers[m - k], integrate(j + 1, y, n + k + 1)), scale(t, m - k)), I(slope));
        return t;
      }
      return sub(endpoint(ends[1]), endpoint(ends[0]));
    }
    return integrate(0, offset, 0);
  };
}
export function shadowLanding(box, plane, power) {
  return {
    box,
    read: () => [0, 0, 0],
    send(source, g, target, color, sigma, work) {
      if (g.sign > 0 ? source[g.b][0] < g.targetBox[g.b][1] : source[g.b][1] > g.targetBox[g.b][0]) return;
      const { offset, grad, origin } = plane;
      const center = source.map((q) => I(mid(q)));
      let base = offset;
      for (let i = 0; i < 3; i++) base = add(base, mul(grad[i + 2], sub(center[i], origin[i])));
      const dims = [0, 1, ...g.uv.map((i) => i + 2)].map((i) => {
        const ends = i < 2 ? [I(-1), I(1)] : source[i - 2].map((x) => sub(I(x), center[i - 2]));
        const slope = mid(grad[i]),
          error = mul(sub(grad[i], I(slope)), [ends[0][0], ends[1][1]]);
        base = add(base, I(error[0]));
        return { ends, slope };
      });
      if (!base.every(Number.isFinite) || !dims.every((d) => Number.isFinite(d.slope))) return;
      const integral = affineIntegral(I(base[0]), dims, work);
      const price = scale(sub(center[g.b], g.targetBox[g.b]), g.sign);
      function moment(j = -1, m = 0) {
        const e = [0, 0, ...g.uv.map((i) => (i === j ? m : 0))];
        let v = mul(price, integral(e));
        if (g.b !== g.a) {
          e[2 + g.uv.indexOf(g.b)]++;
          v = add(v, scale(integral(e), g.sign));
        }
        return v;
      }
      const mass = moment();
      if (!(mass[0] > 0 && Number.isFinite(mass[1]))) return;
      const mean = source.slice();
      let variance = I(0);
      for (const j of g.uv) {
        const shift = div(moment(j, 1), mass);
        mean[j] = add(center[j], shift);
        variance = add(variance, sub(div(moment(j, 2), mass), sq(shift)));
      }
      // The two source variables have total measure four. The incident
      // power already contains the full physical source area.
      const law = finish(
        target,
        { axis: g.a, sign: g.donorSign, plane: g.plane },
        mean,
        variance,
        div(mass, scale(pi, 4)),
        I(0),
      );
      if (!law) return;
      const far = sqrt(target.reduce((v, q, i) => add(v, sq(sub(q, law.center[i]))), law.v));
      return {
        ...law,
        gain: 1,
        power: power.map((p, c) =>
          Math.max(0, [I(p), I(color[c]), I(law.gain), beerEnclosure(mul(sigma[c], far)[1])].reduce(mul)[0]),
        ),
      };
    },
  };
}
