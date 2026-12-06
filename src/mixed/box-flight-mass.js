// Whole-domain isotropic free-flight mass. Integrating an even decreasing
// kernel one coordinate at a time puts the extrema at corner and centre.
import { interval as I, add, mul, div, pi, logRatio, beerEnclosure } from '../elementary-interval.js';
const sub = (x, y) => add(x, [-y[1], -y[0]]);
const positive = (x) => (Number.isFinite(x) && x > 0 ? x : 0);

// In the inward octant each absolute direction cosine is uniform.
// Beyond a face at width w the excluded fraction is (1-w/r)+.
// Subtract all exclusions. Between successive face distances the
// surviving lower fraction is c+d/r until its first zero.
export function minimumBoxScatter(widths, scatter, sigma) {
  const sides = widths.map((w) => w[0]).sort((a, b) => a - b);
  if (!(sides[0] > 0)) return scatter.map(() => 0);
  const bands = [];
  let d = I(0);
  for (let j = 0; j < 3; j++) {
    d = add(d, I(sides[j]));
    const l = I(sides[j]),
      c = I(-j);
    const end = Math.min(sides[j + 1] ?? Infinity, j ? div(d, I(j))[0] : Infinity);
    if (!(end > l[0])) continue;
    const h = I(end),
      width = sub(h, l);
    const mass = add(mul(c, width), mul(d, logRatio(l, h, width)));
    if (!(mass[0] > 0)) continue;
    const moment = mul(width, add(d, mul(c, mul(I(0.5), add(l, h)))));
    bands.push({ mass, mean: Math.min(end, div(moment, mass)[1]) });
  }
  return scatter.map((s, i) => {
    const extinction = sigma[i];
    if (!s || !(extinction[0] > 0)) return 0;
    const depth = positive(mul(extinction, I(sides[0]))[0]);
    let length = div(sub(I(1), beerEnclosure(depth)), extinction);
    for (const { mass, mean } of bands) {
      const tau = mul(extinction, I(mean))[1];
      if (Number.isFinite(tau)) length = add(length, mul(mass, beerEnclosure(tau)));
    }
    return Math.min(0.125, positive(mul(mul(I(s), I(0.125)), length)[0]));
  });
}

// div(x/|x|²)=1/|x|². On each face the flux is maximized
// by a disk of the same area about the perpendicular foot. A pair
// of opposite faces contributes h/2 log(1+A/(pi h²)) to mean length.
export function maximumBoxMean(widths) {
  let total = I(0);
  for (let j = 0; j < 3; j++) {
    const h = mul(I(0.5), widths[j]);
    const area = mul(widths[(j + 1) % 3], widths[(j + 2) % 3]);
    const base = mul(pi, mul(h, h));
    if (!(base[0] > 0)) return Infinity;
    total = add(total, mul(mul(I(0.5), h), logRatio(base, add(base, area), area)));
  }
  return Number.isFinite(total[1]) ? total[1] : Infinity;
}
