// Relative cosine-weighted area of a rectangular emitter on the positive
// side of a physical straight edge. U and V range from -1 to 1.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { exact, subQ } from '../authored-scalar.js';
const neg = (a) => [-a[1], -a[0]],
  sub = (a, b) => add(a, neg(b));
const absMax = (a) => Math.max(-a[0], a[1]);
function compareSum(a, b, c) {
  const d = sub(sub(I(a), I(b)), I(c));
  if (d[0] > 0) return 1;
  if (d[1] < 0) return -1;
  return Math.sign(Number(subQ(subQ(exact(a), exact(b)), exact(c)).n));
}
function halfplane(intercept, coefficients, cosine, endpoint) {
  const col = coefficients
    .map((v, i) => {
      const mid = v[0] + (v[1] - v[0]) / 2;
      return {
        width: Math.abs(mid),
        error: absMax(sub(v, I(mid))),
        axis: i,
        negative: mid < 0,
        tilt: cosine && (mid < 0 ? neg(cosine[i]) : cosine[i]),
      };
    })
    .sort((a, b) => b.width - a.width);
  const [large, small] = col,
    B = large.width,
    C = small.width;
  const err = add(I(large.error), I(small.error))[1];
  function integral(a) {
    const s = Math.abs(a);
    if (compareSum(s, B, C) >= 0) {
      const mass = I(a < 0 ? 0 : 1);
      return cosine ? mass : { mass, first: [I(0), I(0)] };
    }
    let mass, u, v;
    if (compareSum(s, B, -C) <= 0) {
      const x = div(I(a), I(B)),
        y = div(I(C), I(B));
      mass = mul(I(0.5), add(I(1), x));
      u = mul(I(0.25), sub(I(1), add(mul(x, x), div(mul(y, y), I(3)))));
      v = div(y, I(6));
    } else {
      const h = sub(add(I(B), I(C)), I(s)),
        x = div(h, I(B)),
        y = div(h, I(C)),
        triangle = mul(I(0.125), mul(x, y));
      mass = a < 0 ? triangle : sub(I(1), triangle);
      u = mul(triangle, sub(I(1), div(x, I(3))));
      v = mul(triangle, sub(I(1), div(y, I(3))));
    }
    if (cosine) return add(mass, add(mul(large.tilt, u), mul(small.tilt, v)));
    const first = [];
    first[large.axis] = large.negative ? neg(u) : u;
    first[small.axis] = small.negative ? neg(v) : v;
    return { mass, first };
  }
  // The source cosine is nonnegative. Perturbing either transverse
  // coefficient moves the intercept by at most its error for the full source.
  if (!cosine) return integral(endpoint ? add(intercept, I(err))[1] : sub(intercept, I(err))[0]);
  return [
    Math.max(0, integral(sub(intercept, I(err))[0])[0]),
    Math.min(1, integral(add(intercept, I(err))[1])[1]),
  ];
}
export function halfplaneMass(intercept, coefficients, cosine) {
  return halfplane(intercept, coefficients, cosine);
}
// Moments of one actual included or enclosing half-plane. Signed moments
// do not order by set inclusion. Integrate a nonnegative kernel over this
// same cut before comparing it with the physical aperture.
export function halfplaneCut(intercept, coefficients, upper) {
  return halfplane(intercept, coefficients, undefined, upper);
}
