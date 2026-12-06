// Integrate the two external legs against the entire intervening
// collision chain in a clear box. Under simultaneous reflection of
// all interior points, its endpoint marginals are even and decreasing
// away from each midplane. This holds at every order by convolution.
// Their variance in each coordinate is at most uniform. Joint Jensen
// on BOTH squared leg lengths therefore needs no endpoint independence.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { minimumBoxScatter } from './box-flight-mass.js';
const sub = (x, y) => add(x, [-y[1], -y[0]]);
const positive = (x) => (Number.isFinite(x) && x > 0 ? x : 0);
const square = (x) => mul(x, x);
const sum = (xs) => xs.reduce(add, I(0));
const fourPi = mul(I(4), pi);

export function symmetricAirReturn(box, source, variance, scatter, sigma) {
  const widths = box.map(([l, h]) => sub(I(h), I(l)));
  if (widths.some((w) => !(w[0] > 0))) return;
  const centre = box.map(([l, h]) => mul(I(0.5), add(I(l), I(h))));
  const volume = widths.reduce(mul);
  const spread = div(sum(widths.map(square)), I(12));
  const distance = (point) => add(spread, sum(point.map((x, j) => square(sub(x, centre[j])))));
  const incoming = I(add(variance, distance(source))[1]);
  const radius = sqrt(incoming);
  const keep = minimumBoxScatter(widths, scatter, sigma);
  // Integrate over one free interior point (volume), then all possible
  // intervening flights. The minimum row mass bounds the entire sum.
  const weight = scatter.map((s, c) => {
    if (!s) return 0;
    const survival = beerEnclosure(mul(sigma[c], radius)[1]);
    return positive(
      div(mul(mul(I(s), volume), survival), mul(fourPi, mul(incoming, sub(I(1), I(keep[c])))))[0],
    );
  });
  // A nonnegative even decreasing weight on the final point preserves
  // both endpoint properties. The projection H+delta dominates the
  // tent (H-|delta|)+ after clipping to the receiving hemisphere.
  function projected(patch, axis, orientation) {
    const h = mul(I(orientation), sub(centre[axis], patch[axis]))[0];
    if (!(h > 0)) return 0;
    const width = widths[axis];
    if (h <= width[0] / 2) return positive(div(square(I(h)), width)[0]);
    return positive(sub(I(h), mul(I(0.25), width))[0]);
  }
  return { centre, spread, weight, distance, projected };
}
