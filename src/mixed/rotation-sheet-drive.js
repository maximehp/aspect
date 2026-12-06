import { interval as I, add, mul, div, beerEnclosure, sqrt, pi } from '../elementary-interval.js';
import { crossQ, dotQ, divQ, subQ, addQ, absQ, exact } from '../authored-scalar.js';
import { rotationAperture, rotationOverlap } from './rotation-aperture.js';
import { coordinates } from './phase-coordinates.js';
import { sheetScalar } from '../sheet-geometry.js';
import { rotationVector, rotationVectorOverlap } from './rotation-vector.js';
const zero = I(0),
  one = I(1),
  neg = (x) => [-x[1], -x[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), zero);
const cross = (a, b) =>
  a.map((_, i) => {
    const j = (i + 1) % 3,
      k = (i + 2) % 3;
    return sub(mul(a[j], b[k]), mul(a[k], b[j]));
  });
const linear = (x, a, y, b) => a.map((v, i) => add(mul(x, v), mul(y, b[i])));
const positive = (x) => x.map((v) => Math.max(0, v));

// Both masks already use the same unwrapped turn for prompt reflection.
// Integrate the direction by its endpoint primitive once for every
// wavelength and polarization. Disjoint arcs have exactly zero mass.
function promptMoment(source, target, vector) {
  const l = Math.max(source[0], target[0]),
    h = Math.min(source[1], target[1]);
  if (!(h > l)) return { mass: zero };
  const mass = sub(I(h), I(l));
  if (!vector) return { mass };
  if (l === 0 && h === 1) return { mass, cos: zero, sin: zero };
  const [a, b] = coordinates([l, l]),
    [x, y] = coordinates([h, h]);
  const tau = mul(I(2), pi);
  const bound = (v) => [Math.max(-mass[1], v[0]), Math.min(mass[1], v[1])];
  return { mass, cos: bound(div(sub(y, b), tau)), sin: bound(div(sub(a, x), tau)) };
}

// For Y on the donor, mu Y = H d + N cross M in sphere-centred
// coordinates. M is conserved even after arbitrarily many reflections.
// Thus mu times an affine spatial drive needs just the direction moment.
export function rotationSheetDrive(authored, chart, medium, coefficients, cosine, lowerOnly = false) {
  if (!Array.isArray(coefficients) || coefficients.length !== 3 || !coefficients.every(sheetScalar)) return;
  const [base, u, v] = coefficients.map(exact),
    span = addQ(absQ(u), absQ(v));
  const uniform = !span.n && !cosine;
  if (subQ(base, span).n < 0n) return;
  const lo = Math.max(0, I(subQ(base, span))[0]),
    hi = I(addQ(base, span))[1];
  const { axisU, axisV } = chart,
    raw = crossQ(axisU, axisV),
    area2 = dotQ(raw, raw);
  if (!area2.n) return;
  const offset = chart.center.map((x, i) => I(subQ(x, authored.center[i])));
  const size = sqrt(I(area2));
  let normal = raw.map((x) => div(I(x), size));
  if (dot(normal, offset)[1] < 0) normal = normal.map(neg);
  const H = dot(normal, offset);
  if (!(H[0] > 0)) return;
  const dual = (row) => row.map((x) => I(divQ(x, area2)));
  const gradient = linear(I(u), dual(crossQ(axisV, raw)), I(v), dual(crossQ(raw, axisU)));
  const constant = sub(I(base), dot(gradient, offset));
  const slope = linear(constant, normal, H, gradient);
  return ({ first, next, arcs, reflected, transmission, moment, n, d, turn, gains, words, measure }) => {
    const M = moment.map((x) => mul(I(authored.radius), x));
    const intercept = dot(gradient, cross(normal, M));
    function weighted(mass, direction, range) {
      const mu = positive(dot(normal, direction)),
        speed = positive(dot(normal, range));
      const projected = add(mul(intercept, mass), dot(slope, direction));
      if (cosine)
        return positive([
          Math.max(projected[0], mul(I(lo), mu)[0]),
          Math.min(projected[1], mul(I(hi), mu)[1]),
        ]);
      // Recover the unprojected affine drive by bounding mu*(f-lo)
      // and mu*(hi-f) separately against both speed extremes.
      let lower = mul(I(lo), mass)[0],
        upper = mul(I(hi), mass)[1];
      const above = sub(projected, mul(I(lo), mu)),
        below = sub(mul(I(hi), mu), projected);
      if (speed[1] > 0) {
        lower = Math.max(lower, add(mul(I(lo), mass), div(above, I(speed[1])))[0]);
        upper = Math.min(upper, sub(mul(I(hi), mass), div(below, I(speed[1])))[1]);
      }
      if (speed[0] > 0) {
        lower = Math.max(lower, sub(mul(I(hi), mass), div(below, I(speed[0])))[0]);
        upper = Math.min(upper, add(mul(I(lo), mass), div(above, I(speed[0])))[1]);
      }
      return positive([lower, upper]);
    }
    function air(c) {
      const speed = dot(normal, d);
      const distance =
        speed[0] > 0 ? div(sub(H, mul(I(authored.radius), dot(normal, n))), speed) : [0, medium.far];
      const depth = mul(medium.sigma[c], positive(mul([medium.fraction ?? 0, 1], distance)));
      return [medium.uncertain ? 0 : beerEnclosure(depth[1])[0], beerEnclosure(depth[0])[1]];
    }
    const ranges = uniform
      ? undefined
      : arcs[0].map((arc) => {
          const [x, y] = coordinates(arc);
          return linear(x, first, y, next);
        });
    function band(pol, front, back, prompt) {
      return gains[pol].map(({ R, q, total }, c) => {
        // Outer masks may extend beyond the donor, where its affine
        // continuation can be negative. Charge full brightness there.
        // Subtract the guaranteed deficit on the inner mask only.
        const totals = [0, 0, 0]; // admitted supply, admitted deficit, possible capacity
        for (const e of lowerOnly ? [0] : [0, 1]) {
          function charge(mass, factor, read) {
            if (!mass[1] || !factor[1] || !hi) return;
            const cap = mul(I(hi), mass);
            if (e) {
              totals[2] = add(I(totals[2]), mul(factor, cap))[1];
              return;
            }
            const value = uniform ? mul(I(base), mass) : read(),
              deficit = lowerOnly ? zero : positive(sub(cap, value));
            for (const [i, x] of [value, deficit].entries()) {
              if (x[0] > 0) totals[i] = Math.max(0, add(I(totals[i]), mul(factor, x))[0]);
            }
          }
          if (!back && reflected[e]) charge(one, mul(R, air(c)), () => weighted(one, d, d));
          for (const [j, arc] of arcs[e].entries()) {
            const range = ranges?.[j];
            const integrate = (m, gain) =>
              charge(m.mass, mul(transmission[e][j][c], gain), () =>
                weighted(m.mass, linear(m.cos, first, m.sin, next), range),
              );
            if (!back) {
              integrate(
                e || uniform
                  ? { mass: rotationAperture(turn, ...arc, q, words) }
                  : rotationVector(turn, arc, q, words),
                total,
              );
              continue;
            }
            if (R[1])
              for (const [i, m] of prompt[e][j].entries())
                integrate(m, mul(R, front.transmission?.[e][i][c] ?? one));
            if (total[1])
              for (const [i, target] of back.arcs[e].entries()) {
                const m =
                  e || uniform
                    ? { mass: rotationOverlap(turn, arc, target, q, words) }
                    : rotationVectorOverlap(turn, arc, target, q, words);
                integrate(m, mul(total, back.transmission?.[e][i][c] ?? one));
              }
          }
        }
        const [credit, deficit, cap] = totals;
        if (lowerOnly) return credit;
        const radiance = [credit, cap ? Math.max(0, sub(I(cap), I(deficit))[1]) : 0];
        return { radiance, ...(measure && { power: cap ? positive(mul(measure, radiance)) : zero }) };
      });
    }
    return {
      point: () => ({ s: band(0), p: band(1) }),
      collect(front, back) {
        const prompt = arcs.map((list, e) =>
          list.map((arc) => front.arcs[e].map((target) => promptMoment(arc, target, !e && !uniform))),
        );
        return { s: band(0, front, back, prompt), p: band(1, front, back, prompt) };
      },
    };
  };
}
