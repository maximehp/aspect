// Projected cap close to a grazing horizon.
import { exact, subQ, divQ, dotQ } from './authored-scalar.js';
export function capExpression(law, p, front) {
  const d = law.exactCenter.map((v, k) => subQ(v, exact(p[k]))),
    d2 = dotQ(d, d);
  const s2 = divQ(law.radius2, d2),
    c2 = divQ(law.height2, d2);
  const positive = front === law.positiveSide;
  return ({ from, sqrt, times, ratio, acute, pi, add, sub }) => {
    const z = sqrt(from(subQ(exact(1), s2))),
      w = sqrt(from(subQ(s2, c2))),
      c = sqrt(from(c2));
    if (!z[0] || !w[0]) return null;
    const theta = acute(w, z),
      beta = acute(w, times(z, c));
    const term = times(times(from(s2), c), positive ? sub(pi, beta) : beta);
    const numerator = sub(positive ? add(theta, term) : sub(theta, term), times(z, w));
    return numerator[0] < 0n ? null : ratio(numerator, pi);
  };
}
