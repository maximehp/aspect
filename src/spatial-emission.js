import { rationalField } from './quadratic-scalar.js';
import { exact, addQ, subQ, mulQ, absQ, roundedNumber } from './authored-scalar.js';
import { supportForm } from './shape-support.js';
// Spatial RGB emission in pi-scaled radiance units, with polynomial arguments
// measured in metres from the author's object centre along the world axes.
export function validateEmission(terms) {
  if (
    !Array.isArray(terms) ||
    terms.some(
      ({ powers, rgb }) =>
        !Array.isArray(powers) ||
        powers.length !== 3 ||
        !powers.every((n) => Number.isInteger(n) && n >= 0) ||
        powers.reduce((a, b) => a + b, 0) > 3 ||
        !Array.isArray(rgb) ||
        rgb.length !== 3 ||
        !rgb.every(Number.isFinite),
    )
  )
    throw RangeError(
      'Emission requires finite RGB coefficients and three nonnegative powers of total degree at most three.',
    );
}

const black = [0, 0, 0];
export function emissionExpression(s) {
  const grouped = new Map();
  for (const { powers, rgb } of s.emission ?? []) {
    const key = powers.join(',');
    const term = grouped.get(key) ?? { powers, rgb: black.map(exact) };
    term.rgb = term.rgb.map((x, k) => addQ(x, exact(rgb[k])));
    grouped.set(key, term);
  }
  const terms = [...grouped.values()].filter((t) => t.rgb.some((x) => x.n));
  const constant = grouped.get('0,0,0')?.rgb ?? black.map(exact);
  if (!terms.some((t) => t.powers.some(Boolean))) {
    const rgb = constant.map(roundedNumber);
    return rgb.every((x) => Number.isFinite(x) && x >= 0) && constant.every((x) => x.n >= 0n)
      ? { constant: rgb, exactConstant: constant }
      : null;
  }
  // A certificate for the authored polynomial. The enclosure is discarded.
  // Outgoing radiance always evaluates the original terms.
  const shape = supportForm(s),
    origin = s.center.map(exact);
  const extent = origin.map((o, k) => {
    const width = shape.dual
      ? shape.dual.reduce((z, a, i) => addQ(z, mulQ(absQ(a[k]), addQ(shape.core[i], shape.radius))), exact(0))
      : addQ(absQ(shape.axisU[k]), absQ(shape.axisV[k]));
    return addQ(width, absQ(subQ(shape.center[k], o)));
  });
  const lower = constant.slice();
  for (const t of terms) {
    if (t.powers.every((v) => !v)) continue;
    const m = t.powers.reduce(
      (v, n, k) => mulQ(v, { n: extent[k].n ** BigInt(n), d: extent[k].d ** BigInt(n) }),
      exact(1),
    );
    const signed = t.powers.some((v) => v % 2);
    t.rgb.forEach((c, k) => {
      if (signed || c.n < 0n) lower[k] = subQ(lower[k], mulQ(absQ(c), m));
    });
  }
  return lower.every((x) => x.n >= 0n) ? { origin, terms } : null;
}
export function emissionAt(law, p, field = rationalField) {
  if (law.constant) return law.exactConstant.map(field.from);
  const { from, add, sub, mul } = field;
  const d = p.map((x, k) => sub(from(x), from(law.origin[k])));
  const rgb = [0, 0, 0].map(from);
  for (const t of law.terms) {
    let v = from(1);
    for (let k = 0; k < 3; k++) for (let j = 0; j < t.powers[k]; j++) v = mul(v, d[k]);
    t.rgb.forEach((c, k) => {
      rgb[k] = add(rgb[k], mul(from(c), v));
    });
  }
  return rgb;
}
