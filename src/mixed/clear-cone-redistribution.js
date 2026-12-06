// Unscattered illumination of one diffuse source rectangle, followed by
// any positive number of isotropic air events in its clear cone at y.
// The whole convex hull of the launch A and receiver y is clear because
// every chord in A x target is clear. Never replace it by its outer box.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { finish } from './spatial-landing.js';
const zero = I(0),
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sq = (x) => mul(x, x);
const scale = (x, s) => mul(x, I(s));
const dot = (x, y) => x.reduce((s, v, j) => add(s, mul(v, y[j])), zero);
const second = (m, y) => add(m.norm, sub(dot(y, y), scale(dot(m.mean, y), 2)));
const cube = (x) => mul(x, sq(x));
// z=(1-t)y+t u. dV=H t² dt du cancels both powers of t
// in the last angular kernel. The launch height is H(1-t).
// For one collision, normalize 1-t. Its first moments are 1/3 and
// 1/6. E|z-x|²=(2/3)E|y-x|²+(1/3)E|u-x|²-(1/6)E|u-y|².
// At two or more, the first and last sites are independent, the last
// contributes integral t²(1-t)=1/12 and each interior site integral
// t²=1/3. Charge the full diameter on those unconstrained links.
export function insideCone(g, window, air) {
  if (!air) return;
  const base = window.source.map((r) => r.slice());
  let start = 0;
  for (let j = 0; j < 3; j++)
    for (const e of [0, 1]) {
      const sign = e ? -1 : 1;
      const depth = (x) => scale(sub(I(x), I(air[j][e])), sign);
      if (sign * (base[j][e] - air[j][e]) < 0) {
        if (j === g.a) return;
        base[j][e] = air[j][e];
      }
      const edge = window.target[j][e];
      if (sign * (edge - air[j][e]) >= 0) continue;
      // A receiver can be strictly outside by a fraction of an ulp.
      // Balance loss of radial length and base width by geometric mean.
      const gap = I(-depth(edge)[0]),
        available = depth(base[j][1 - e]);
      if (!(available[0] > 0)) return;
      if (j !== g.a) {
        const cut = sqrt(mul(gap, available));
        const limit = add(I(air[j][e]), scale(cut, sign))[1 - e];
        if (sign * (limit - base[j][e]) > 0) base[j][e] = limit;
      }
      const d = depth(base[j][e])[0];
      if (!(d > 0)) return;
      start = Math.max(start, div(gap, add(gap, I(d)))[1]);
    }
  if (!(start < 1) || g.uv.some((j) => base[j][1] <= base[j][0])) return;
  return { base, start };
}
export function coneResponse(
  g,
  window,
  launch,
  projected,
  color,
  sigma,
  scattering,
  work,
  cone,
  rational = false,
) {
  if (!projected || !launch) return;
  const box = window.source.map(([l, h], j) => [
    Math.min(l, window.target[j][0]),
    Math.max(h, window.target[j][1]),
  ]);
  const D = sqrt(box.reduce((s, [l, h]) => add(s, sq(sub(I(h), I(l)))), zero))[1];
  if (!(D > 0)) return;
  const area = g.uv.reduce((s, j) => mul(s, sub(I(cone.base[j][1]), I(cone.base[j][0]))), one);
  const L = I(cone.start),
    W = sub(one, L);
  const m = add(L, div(W, I(3))),
    n = add(sq(L), add(div(scale(mul(L, W), 2), I(3)), div(sq(W), I(6))));
  const a = sub(one, m),
    b = sub(m, n),
    quadratic = sub(a, b);
  const W3 = cube(W),
    W5 = mul(W3, sq(W));
  const laws = launch.map((x, c) => {
    if (!x || !color[c] || !scattering[c]) return;
    const k = div(I(scattering[c]), scale(pi, 4)),
      T = beerEnclosure(mul(sigma[c], I(D))[1]);
    const common = div(scale(mul(mul(k, sq(T)), mul(projected.mass, x.mass)), color[c]), pi);
    const p = div(mul(area, mul(k, T)), sq(I(D)));
    // Move the constant and linear terms of E|z-x|² into setup.
    const cross = add(x.norm, sub(projected.norm, scale(dot(x.mean, projected.mean), 2)));
    const constant = sub(add(mul(a, x.norm), mul(m, cross)), mul(b, projected.norm));
    const linear = x.mean.map((v, j) => scale(sub(mul(b, projected.mean[j]), mul(a, v)), 2));
    return {
      constant,
      linear,
      common: common[0],
      p: mul(p, W3)[0],
      tail: div(mul(p, W5), scale(cube(I(D)), 12))[0],
    };
  });
  if (!laws.some(Boolean)) return;
  const inverse = D > 0 ? div(one, cube(I(D))) : zero;
  work.cones = (work.cones ?? 0) + 1;
  const read = (cell, counts, part) => {
    const H = g.height(cell)[0];
    if (!(H > 0)) return [0, 0, 0];
    const A = I(second(projected, cell)[1]);
    if (!(A[0] > 0)) return [0, 0, 0];
    const q = rational ? sq(I(H)) : div(sq(I(H)), mul(A, sqrt(A)));
    const norm = mul(dot(cell, cell), quadratic);
    if (!rational && counts) counts.coneRoots = (counts.coneRoots ?? 0) + 1;
    return laws.map((l) => {
      if (!l || !(l.common > 0)) return 0;
      const B = I(add(l.constant, add(norm, dot(l.linear, cell)))[1]);
      if (!(B[0] > 0)) return 0;
      if (!rational && counts) counts.coneRoots++;
      // sqrt(A B) <= (A+B)/2. Only the final angular mean
      // in the higher orders spends the full diameter instead.
      const first = rational
        ? div(sq(W), mul(mul(A, B), add(A, B)))
        : div(scale(sq(W), 0.5), mul(B, sqrt(B)));
      // p, H and tail are lower bounds, so this ratio is also lower.
      const r = div(scale(I(H), Math.max(0, l.p)), I(3));
      const gap = sub(one, I(Math.max(0, r[0])));
      const later = gap[0] > 0 ? div(scale(I(H), Math.max(0, l.tail)), gap) : zero;
      const tail = rational ? mul(inverse, later) : later;
      return Math.max(
        0,
        scale(mul(q, part === 0 ? first : part === 1 ? tail : add(first, tail)), l.common)[0],
      );
    });
  };
  if (rational)
    read.part = (part) => ({
      box: window.target,
      read: (cell) => read(cell, undefined, part),
      send(source, next, target, rho, extinction, stats) {
        stats.airMoments = (stats.airMoments ?? 0) + 1;
        const heights = Array(part ? 3 : 2).fill({ axis: g.a, sign: g.donorSign, plane: g.plane });
        heights.push({ axis: next.b, sign: next.sign, plane: next.targetBox[next.b] });
        const landing = polynomialLanding(source, next.a, heights);
        if (!landing) return;
        const { mass, mean, variance, norm } = landing;
        const A = add(variance, second(projected, mean));
        const H = g.height(mean);
        // The reciprocal of a product of positive affine arguments is
        // jointly log convex. So is its product with Beer / distance^4
        // in squared distance. Evaluate at joint means under the actual
        // height-weighted measure on this aperture. No point queries.
        const height = { axis: next.a, sign: next.donorSign, plane: next.plane };
        const shape = finish(target, height, mean, variance, one, zero);
        if (!shape) return;
        const far = sqrt(
          I(
            target.reduce((v, r, j) => {
              const d = sub(r, shape.center[j]);
              return add(v, sq(I(Math.max(-d[0], d[1]))));
            }, shape.v)[1],
          ),
        );
        const power = laws.map((l, c) => {
          if (!l || !(l.common > 0 && rho[c] > 0 && A[1] > 0)) return 0;
          const B = add(l.constant, add(mul(norm, quadratic), dot(l.linear, mean)));
          if (!(B[1] > 0)) return 0;
          const gap = sub(one, scale(H, Math.max(0, l.p)));
          const factor = part
            ? gap[0] > 0
              ? div(scale(inverse, Math.max(0, l.tail)), gap)
              : zero
            : div(sq(W), mul(mul(I(A[1]), I(B[1])), add(I(A[1]), I(B[1]))));
          const T = beerEnclosure(mul(extinction[c], far)[1]);
          return Math.max(0, div(scale(scale(mul(mul(mass, factor), T), l.common), rho[c]), pi)[0]);
        });
        return { ...shape, gain: 1, power };
      },
    });
  return read;
}

export function polynomialLanding(box, fixed, heights) {
  let mass = one,
    variance = zero;
  const mean = box.slice();
  for (const h of heights) if (h.axis === fixed) mass = mul(mass, scale(sub(box[fixed], h.plane), h.sign));
  for (let j = 0; j < 3; j++)
    if (j !== fixed) {
      const [l, r] = box[j],
        mid = scale(add(I(l), I(r)), 0.5),
        width = sub(I(r), I(l)),
        radius = scale(width, 0.5);
      let coefficients = [one];
      for (const h of heights)
        if (h.axis === j) {
          const a = scale(sub(mid, h.plane), h.sign),
            b = scale(radius, h.sign);
          const old = coefficients;
          coefficients = Array.from({ length: old.length + 1 }, (_, k) =>
            add(mul(a, old[k] ?? zero), mul(b, old[k - 1] ?? zero)),
          );
        }
      const moment = (n) =>
        coefficients.reduce((v, x, k) => ((k + n) % 2 ? v : add(v, div(x, I(k + n + 1)))), zero);
      const weight = moment(0);
      if (!(weight[0] > 0)) return;
      const shift = div(moment(1), weight);
      mean[j] = add(mid, mul(radius, shift));
      variance = add(variance, mul(sq(radius), sub(div(moment(2), weight), sq(shift))));
      mass = mul(mass, mul(width, weight));
    }
  if (mass[0] > 0) return { mass, mean, variance, norm: add(variance, dot(mean, mean)) };
}
