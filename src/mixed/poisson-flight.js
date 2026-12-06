// The planar angular kernel is 2*pi times the half-space Poisson
// density P_h. On monotone heights every intervening isotropic leg
// dominates P_d/2 per unit scattering. Lateral convolution adds heights.
import { interval as I, add, mul, div, sqrt, pi, angle, beerEnclosure } from '../elementary-interval.js';
import { parallelLength } from './reciprocal-aperture.js';
import { flatPotential } from './slab-scattering.js';
const one = I(1),
  two = I(2);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const width = ([l, h]) => sub(I(h), I(l));
const clip = (a, b) => [Math.max(a[0], b[0]), Math.min(a[1], b[1])];

// Couple every lateral step to Brownian motion run for an independent
// positive half-stable time. If the continuous Brownian path stays
// inside the prism, every collision is inside. Reflection at each of
// the four sides bounds the entire lost density, regardless of order.
export function poissonBridge(h, domain, source, target, point = false) {
  const A = source.map((r, j) => clip(r, domain[j])),
    B = target.map((r, j) => clip(r, domain[j]));
  if (!(h[0] > 0) || A.some(([l, u]) => !(l < u))) return;
  if (
    point
      ? B.some(([l, u], j) => l > u || l !== target[j][0] || u !== target[j][1])
      : B.some(([l, u]) => !(l < u))
  )
    return;
  const mass = (p) => (point ? solidAngle(h, p, B) : div(parallelLength(h, p, B), mul(two, h)));
  const free = mass(A);
  let kept = free[0];
  for (const [j, range] of domain.entries())
    for (const edge of range) {
      const image = A.slice();
      image[j] = A[j]
        .slice()
        .reverse()
        .map((x) => sub(mul(two, I(edge)), I(x)));
      const loss = mass(image)[1];
      if (!Number.isFinite(loss)) return;
      kept = sub(I(kept), I(Math.max(0, loss)))[0];
      if (!(kept > 0)) return;
    }
  // Conditional on the endpoints, E sum r_i² = D². This follows
  // from -Delta_k exp(-d|k|) plus the squared vertical displacement.
  // Integrate D² P_h using the zero-height potential as a majorant.
  const far = A.reduce(
    (s, r, j) => {
      const d = sub(r, B[j]),
        v = I(Math.max(-d[0], d[1]));
      return add(s, mul(v, v));
    },
    mul(h, h),
  );
  // At a point the equal-area disk maximizes the inverse-distance integral.
  const potential = point
    ? mul(h, sqrt(div(mul(...A.map(width)), pi)))
    : div(mul(h, flatPotential(A, B)), mul(two, pi));
  const second = mul(free, far)[1];
  const upper = potential[1] > 0 ? Math.min(second, potential[1]) : second;
  if (!(upper > 0 && Number.isFinite(upper))) return;
  return { kept, free, second: upper, square: div(I(upper), I(kept))[1] };
}

function solidAngle(h, rect, cell) {
  const offset = (x, j) => sub(Array.isArray(x) ? x : I(x), cell[j]);
  const sq = ([l, u]) => {
    const a = [Math.max(0, l, -u), Math.max(-l, u)];
    return mul(a, a);
  };
  let sum = I(0);
  for (const [i, u] of rect[0].entries())
    for (const [j, v] of rect[1].entries()) {
      const x = offset(u, 0),
        y = offset(v, 1),
        r = sqrt(add(sq(h), add(sq(x), sq(y))));
      const corner = angle(div(mul(x, y), mul(h, r)));
      sum = i === j ? add(sum, corner) : sub(sum, corner);
    }
  return div(sum, mul(two, pi));
}

// Ordered collision heights contribute b^n/n!, b=scatter*depth/2.
// Given n>=2, the number of legs has mean <=3+b by comparison
// with a shifted Poisson law. Jensen prices the complete travel.
export function bridgeOrders(bridge, depth, scatter, sigma) {
  if (!bridge || !(depth > 0 && scatter > 0)) return [0, 0];
  const b = mul(I(0.5), mul(I(depth), I(scatter)));
  const survival = beerEnclosure(b[0]);
  const series = survival[0] > 0 ? sub(sub(div(one, survival), one), b)[0] : 0;
  const tail = Math.max(series, mul(I(0.5), mul(b, b))[0]);
  return [b[0], tail].map((weight, j) => {
    const legs = j ? add(I(3), b) : two;
    const path = sqrt(mul(legs, I(bridge.square)));
    const tau = mul(sigma, path)[1];
    if (!(tau >= 0 && Number.isFinite(tau))) return 0;
    const value = mul(mul(two, I(bridge.kept)), mul(I(weight), beerEnclosure(tau)))[0];
    return Number.isFinite(value) ? Math.max(0, value) : 0;
  });
}
export function parallelGasTransfer(a, b, air, launch, rho, sigma, scatter) {
  if (a.axis !== b.axis || a.sign === b.sign) return;
  const h = mul(I(a.sign), sub(b.plane, a.plane));
  if (!(h[0] > 0)) return;
  const lateral = (box) => box.filter((_, j) => j !== a.axis);
  const domain = lateral(air);
  const axis = a.axis;
  const [low, high] = a.sign > 0 ? [a, b] : [b, a];
  // Only count collision heights strictly between both physical planes.
  const span = width(clip(air[axis], [low.plane[1], high.plane[0]]))[0];
  if (!(span > 0)) return;
  const rows = launch.filter((row) => row.support);
  if (!rows.length) return;
  return (part, point = false) => {
    const result = [
      [0, 0, 0],
      [0, 0, 0],
    ];
    for (const row of rows) {
      const bridge = poissonBridge(h, domain, lateral(row.support), lateral(part), point);
      if (!bridge) continue;
      for (let c = 0; c < 3; c++) {
        if (!(row.unit[c] > 0 && rho[c] > 0)) continue;
        const scale = mul(I(row.unit[c]), I(rho[c]));
        for (const [j, v] of bridgeOrders(bridge, span, scatter[c], sigma[c]).entries())
          if (v) result[j][c] = Math.max(result[j][c], add(I(result[j][c]), mul(scale, I(v)))[0]);
      }
    }
    return result;
  };
}

// For an arbitrary next receiving opening keep its existing spatial shape.
// |Z-X|² <= (v+|Z-center|²)(1+|X-center|²/v) by Cauchy.
// The new factor prices that denominator, the other cosine and Beer.
export function onwardBridge(power, part, g, dest, shape, color, sigma) {
  const height = mul(I(g.sign), sub(part[g.b], g.targetBox[g.b]));
  if (!(height[0] > 0 && shape.v[0] > 0)) return power.map(() => 0);
  const far = (box) =>
    part.reduce((sum, r, j) => {
      const d = sub(r, box[j]),
        v = I(Math.max(-d[0], d[1]));
      return add(sum, mul(v, v));
    }, I(0));
  const ratio = div(shape.v, add(shape.v, far(shape.center)));
  const factor = div(mul(height, mul(ratio, ratio)), pi),
    length = sqrt(far(dest));
  return power.map((p, c) => {
    if (!(p > 0 && color[c] > 0)) return 0;
    const tau = mul(sigma[c], length)[1];
    if (!Number.isFinite(tau)) return 0;
    const v = mul(mul(I(p), I(color[c])), mul(factor, beerEnclosure(tau)))[0];
    return Number.isFinite(v) ? Math.max(0, v) : 0;
  });
}
