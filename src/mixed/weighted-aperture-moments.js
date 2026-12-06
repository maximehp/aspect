// Integrate the mass and two exact polynomial moments of the physical
// angular opening. The weight in its axial chart is 1, ±u or ±v.
import { projectedApertureCorner } from './projected-aperture-primitive.js';
import { interval as I, add, mul, div, sqrt, beerEnclosure } from '../elementary-interval.js';
const sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (a) => mul(a, a);
const pos = (x) => [Math.max(0, x[0]), Math.max(0, x[1])];
function powers(l, h, linear) {
  const half = mul(I(0.5), sub(I(h), I(l))),
    mid = mul(I(0.5), add(I(l), I(h)));
  const a = sq(mid),
    b = sq(half);
  const mean = linear ? add(a, b) : add(a, div(b, I(3)));
  const mixed = mul(linear ? div(I(10), I(3)) : I(2), mul(a, b));
  const fourth = add(sq(a), add(mixed, linear ? sq(b) : div(sq(b), I(5))));
  const abs = [Math.max(0, mid[0], -mid[1]), Math.max(mid[1], -mid[0])];
  const mass = linear ? mul(sub(I(h), I(l)), abs) : sub(I(h), I(l));
  return [mass, mul(mass, mean), mul(mass, fourth)];
}
export function angularOpeningMoments(window, masks, normal, weightForCone) {
  if (!window || normal[2] < 0) return;
  const ranges = window.map(([l, h], j) =>
    normal[j] > 0 ? [Math.max(0, l), h] : normal[j] < 0 ? [l, Math.min(0, h)] : [l, h],
  );
  if (ranges.some(([l, h]) => !(h > l))) return;
  const [u, v] = ranges;
  const squareRange = ([l, h]) => sq([Math.max(0, l, -h), Math.max(h, -l)]);
  const metric = add(I(1), add(squareRange(u), squareRange(v)));
  // Across a wide cone the inverse-square projected metric dominates
  // variation. Bound its flux on the physical mask spans using shared corner primitives.
  const corners = metric[1] > 2 * metric[0] ? new Map() : undefined;
  const axis = normal.findIndex((x) => x !== 0);
  const edgeWeight = corners && weightForCone?.(metric);
  const light = [I(0), I(0), I(0)];
  function corner(x, y) {
    if (!corners.has(x)) corners.set(x, new Map());
    const row = corners.get(x);
    if (!row.has(y)) row.set(y, projectedApertureCorner(I(x), I(y), axis, normal[axis]));
    return row.get(y);
  }
  const cover = masks
    .filter(Boolean)
    .map(([a, b]) => [
      [Math.max(u[0], a[0]), Math.min(u[1], a[1])],
      [Math.max(v[0], b[0]), Math.min(v[1], b[1])],
    ])
    .filter((r) => r.every(([l, h]) => h > l))
    .sort((a, b) => a[1][0] - b[1][0]);
  const knots = [...new Set([u[0], u[1], ...cover.flatMap((r) => r[0])])].sort((a, b) => a - b);
  let m = I(0),
    m1 = I(0),
    m2 = I(0),
    low = Infinity,
    high = -Infinity;
  const distance = (l, h) => [Math.max(0, l, -h), Math.max(h, -l)];
  for (let n = 1; n < knots.length; n++) {
    const l = knots[n - 1],
      h = knots[n],
      X = powers(l, h, normal[0] !== 0),
      rx = sq(distance(l, h));
    let cursor = v[0],
      Y = [I(0), I(0), I(0)],
      open = false;
    const span = (b, t) => {
      if (t <= b) return;
      open = true;
      const slice = powers(b, t, normal[1] !== 0);
      Y = Y.map((a, j) => add(a, slice[j]));
      const support = add(rx, sq(distance(b, t)));
      if (edgeWeight) {
        const area = pos(mul(I(0.5), sub(add(corner(l, b), corner(h, t)), add(corner(l, t), corner(h, b)))));
        const flux = edgeWeight(add(I(1), support));
        for (let i = 0; i < 3; i++) light[i] = add(light[i], mul(area, flux[i]));
      }
      low = Math.min(low, Math.max(0, support[0]));
      high = Math.max(high, support[1]);
    };
    for (const [a, b] of cover)
      if (a[0] <= l && a[1] >= h && b[1] > cursor) {
        span(cursor, b[0]);
        cursor = b[1];
      }
    span(cursor, v[1]);
    if (!open) continue;
    m = add(m, mul(X[0], Y[0]));
    m1 = add(m1, add(mul(X[1], Y[0]), mul(X[0], Y[1])));
    m2 = add(m2, add(mul(X[2], Y[0]), add(mul(I(2), mul(X[1], Y[1])), mul(X[0], Y[2]))));
  }
  if (high < low) return;
  return { light: edgeWeight && light, mass: pos(m), first: pos(m1), second: pos(m2), range: [low, high] };
}

const clamp = (v, lo, hi) => [Math.max(lo, Math.min(hi, v[0])), Math.max(lo, Math.min(hi, v[1]))];
const scale = (x, v) => mul(I(x), v);
// One Beer factor at the nearest metric for all physical boundary spans.
// The residual exponent d>=0 obeys (1-d/2)/(1+d/2) <= exp(-d)
// <= 1/(1+d+d²/2). Use the same metric for the plate and attenuation.
export function apertureBoundaryWeight(edge, length, sigma, plate, eta2, monotone) {
  return (range) => {
    const base = sqrt(I(range[0]))[0];
    const a = sigma.map((s) => mul(I(length), s));
    const beer = a.map((s) => beerEnclosure(Math.max(0, mul(s, I(base))[1 - edge]))[edge]);
    return (t) => {
      const metric = sqrt(t),
        x = I(metric[1 - edge]);
      let transmission;
      if (monotone) transmission = plate(x)[edge];
      else {
        const dt = mul(pos(sub(eta2, I(1))), t),
          q = sqrt(add(I(1), dt));
        transmission = 0;
        for (const b of [I(1), eta2]) {
          const ends = q.map((v) => div(scale(2, mul(b, I(v))), add(sq(b), sq(I(v)))));
          const value = edge
            ? q[0] <= b[1] && q[1] >= b[0]
              ? 1
              : Math.max(ends[0][1], ends[1][1])
            : Math.min(ends[0][0], ends[1][0]);
          transmission = add(I(transmission), scale(0.5, I(value)))[edge];
        }
      }
      return a.map((s, i) => {
        const d = pos(mul(s, sub(x, I(base))));
        const half = scale(0.5, d);
        const residual = edge
          ? div(I(1), add(I(1), add(d, scale(0.5, sq(d)))))
          : pos(div(sub(I(1), half), add(I(1), half)));
        return mul(I(beer[i]), mul(I(transmission), residual));
      });
    };
  };
}
// For either polarization the complete weight at t=1+u²+v² is a
// positive multiple of (t^-2+delta/t)*(1+delta*t)^(-1/2)
// *(B+delta*t)^(-1)*exp(-a*sqrt(t)). Every factor is completely
// monotone. The third derivative is nonpositive. The extremal measures
// of the first two moments therefore enclose this exact integral.
export function weightedAngularOpening(moments, edge, length, sigma, coating, plate) {
  if (!moments) return [0, 0, 0];
  const {
    mass,
    first,
    second,
    range: [l, h],
  } = moments;
  const mean = mass[0] > 0 ? clamp(div(first, mass), l, h) : [l, h];
  const variance = mass[0] > 0 ? pos(sub(div(second, mass), sq(mean))) : undefined;
  function rule(e) {
    const end = e ? l : h,
      gap = e ? sub(mean, I(l)) : sub(I(h), mean);
    const valid = variance && gap[0] > 0;
    let node = I(e ? h : l),
      weight = I(1);
    if (valid) {
      const shift = div(variance, gap);
      node = clamp(e ? add(mean, shift) : sub(mean, shift), l, h);
      weight = clamp(div(variance, add(variance, sq(gap))), 0, 1);
    }
    return { end, node, weight };
  }
  function at(x) {
    const t = add(I(1), I(x)),
      metric = sqrt(t),
      scale = div(plate(metric), sq(t));
    return sigma.map((s) => {
      const exponent = mul(I(length), mul(s, metric))[1 - edge];
      return mul(scale, I(beerEnclosure(Math.max(0, exponent))[edge]))[edge];
    });
  }
  const r = rule(edge),
    endpoint = at(r.end),
    interior = at(r.node[1 - edge]),
    w = I(r.weight[1]);
  return coating.map((c, i) => {
    if (!c[1]) return 0;
    const blend = mul(mass, add(mul(w, I(endpoint[i])), mul(sub(I(1), w), I(interior[i]))));
    const optical = moments.light
      ? edge
        ? Math.min(blend[1], moments.light[i][1])
        : Math.max(blend[0], moments.light[i][0])
      : blend[edge];
    return Math.max(0, mul(c, I(optical))[edge]);
  });
}
