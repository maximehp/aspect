// Transport a continuous, nonuniform exposure through an actual opening.
// Keep projected and unprojected moments of the same spatial distribution.
import { interval as I, add, mul, div } from '../elementary-interval.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = ([l, h]) => {
  const t = [Math.max(0, l, -h), Math.max(-l, h)];
  return mul(t, t);
};
const scale = (x, a) => mul(x, I(a));
const sum = (xs) => xs.reduce(add, zero);
const norm = (x) => sum(x.map(sq));

// At each transverse coordinate the same source subset survives over
// the entire longitudinal extent.
// Restrict that SAME exposure to any cut before taking expectations.
// A signed affine height must multiply the moments before normalization.
export function distributedMoments(row, box, g, cache, work) {
  const x = row.x,
    z = g.uv.find((j) => j !== x),
    range = box[x];
  let cuts = cache.get(row.restrict);
  if (!cuts) cache.set(row.restrict, (cuts = new Map()));
  const key = range.join(',');
  if (!cuts.has(key)) {
    const whole = range.every((v, j) => v === row.box[x][j]);
    if (!whole) work.cuts++;
    cuts.set(key, whole ? row.moments : row.restrict?.(range));
  }
  const raw = cuts.get(key);
  if (!raw) return;
  const moments = raw.slice(0, 3),
    mean = box.slice(),
    left = I(range[0]);
  const dz = sub(I(box[z][1]), I(box[z][0])),
    vz = div(sq(dz), I(12));
  mean[z] = scale(add(I(box[z][0]), I(box[z][1])), 0.5);
  // Unprojected launch feeds the first gas collision. Its moments
  // must refer to exactly the same restricted density as the coating.
  const airMean = mean.slice();
  const offset = div(raw[1], raw[0]);
  airMean[x] = add(left, offset);
  const airNorm = add(norm(airMean), add(vz, sub(div(raw[2], raw[0]), sq(offset))));
  const air = { area: mul(raw[0], dz), vector: [one, airNorm, ...airMean] };
  const height = (t) => scale(sub(t, g.targetBox[g.b]), g.sign);
  let h = one,
    spread = vz;
  if (g.b === x) {
    const a = height(left);
    for (let j = 0; j < 3; j++) moments[j] = add(mul(a, raw[j]), scale(raw[j + 1], g.sign));
  } else {
    h = height(mean[g.b]);
    if (!(h[0] > 0)) return;
    if (g.b === z) {
      const shift = div(scale(vz, g.sign), h);
      mean[z] = add(mean[z], shift);
      spread = sub(vz, sq(shift));
    }
  }
  const mass = mul(mul(moments[0], h), dz);
  if (!(mass[0] > 0)) return;
  const dx = div(moments[1], moments[0]);
  mean[x] = add(left, dx);
  const variance = add(spread, sub(div(moments[2], moments[0]), sq(dx)));
  work.positive++;
  return { mass, mean, norm: add(variance, norm(mean)), air };
}
