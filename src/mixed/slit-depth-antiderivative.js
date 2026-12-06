// Integrals of the same signed rational slit terms used at a material
// point. Endpoint power differences are factored by their true span.
import { interval as I, add, mul, div, logRatio } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a),
  scale = (s, a) => mul(I(s), a);
const choose = [[1], [1, 1], [1, 2, 1], [1, 3, 3, 1]];
export function slitDepthAntiderivative(pole, coefficients, l, h, origin) {
  const a = sub(l, I(pole)),
    b = sub(h, I(pole)),
    width = sub(h, l);
  if (a[0] <= 0 || b[0] <= 0) return;
  const ab = mul(a, b),
    s = add(a, b);
  const primitive = [
    div(mul(width, add(sq(a), add(ab, sq(b)))), scale(3, mul(sq(ab), ab))),
    div(mul(width, s), scale(2, sq(ab))),
    div(width, ab),
    logRatio(a, b, width),
    width,
    scale(0.5, mul(width, s)),
  ];
  const d = sub(I(pole), origin),
    shift = [I(1), d, sq(d), mul(sq(d), d)];
  const term = (degree, order, c) => {
    let v = I(0);
    for (let i = 0; i <= degree; i++)
      v = add(v, scale(choose[degree][i], mul(shift[degree - i], primitive[4 - order + i])));
    return mul(c, v);
  };
  return [0, 1, 2, 3]
    .map((k) => term(k, 2, coefficients[0]))
    .concat([0, 1, 2, 3].map((k) => term(k, 4, coefficients[1])));
}
