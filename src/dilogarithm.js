// Imaginary part of the principal dilogarithm for the unit-disk contour primitives.
const bernoulli = [
  1,
  -1 / 2,
  1 / 12,
  0,
  -1 / 720,
  0,
  1 / 30240,
  0,
  -1 / 1209600,
  0,
  1 / 47900160,
  0,
  -691 / 1307674368000,
  0,
  1 / 74724249600,
  0,
  -3617 / 10670622842880000,
  0,
  43867 / 5109094217170944000,
  0,
  -174611 / 802857662698291200000,
];
export function imagLi2(x, y) {
  if (y === 0) return 0;
  const reflected = x > 0.5;
  const X = reflected ? 1 - x : x,
    Y = reflected ? -y : y;
  const a = -Math.log(Math.hypot(1 - X, Y)),
    b = Math.atan2(Y, 1 - X);
  let re = 1,
    im = 0,
    sum = 0;
  for (let n = 0; n < bernoulli.length; n++) {
    const r = re * a - im * b;
    im = re * b + im * a;
    re = r;
    sum += (im * bernoulli[n]) / (n + 1);
  }
  return reflected
    ? -sum -
        Math.log(Math.hypot(x, y)) * Math.atan2(-y, 1 - x) -
        Math.atan2(y, x) * Math.log(Math.hypot(1 - x, y))
    : sum;
}
