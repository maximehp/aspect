import { equilibriumSolve } from './light-work.js';
// Exact compatibility of authored emission with a constant diffuse solution.
import { exact, addQ, subQ, mulQ, divQ } from './authored-scalar.js';
export function matchedRadiance(members, shapes, escape, zeroWhenLossless = () => false) {
  equilibriumSolve();
  const values = [];
  for (let k = 0; k < 3; k++) {
    let numerator, denominator;
    const laws = [];
    for (const i of members) {
      const s = shapes[i],
        terms = s.emission ?? [];
      if (terms.some((t) => t.rgb[k] !== 0 && t.powers.some((v) => v !== 0))) return null;
      const emission = terms.reduce((a, t) => addQ(a, exact(t.rgb[k])), exact(0));
      const loss = subQ(exact(1), exact(s.color[k]));
      laws.push([emission, loss]);
      if (loss.n !== 0n) {
        numerator = emission;
        denominator = loss;
      }
    }
    if (!denominator && zeroWhenLossless(k) && laws.every(([e]) => e.n === 0n)) {
      values.push(exact(0));
      continue;
    }
    if (!denominator || (escape && numerator.n !== 0n)) return null;
    if (laws.some(([e, a]) => subQ(mulQ(e, denominator), mulQ(a, numerator)).n !== 0n)) return null;
    values.push(divQ(numerator, denominator));
  }
  return values;
}
