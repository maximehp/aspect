// An extrusion preserves signed axial velocity at every side reflection.
// Replace a successful side exit by continued reflection for a lower on
// escape through ANY face. The resulting axial process folds at the caps.
import { interval as I, add, mul, div, sqrt, beerEnclosure, logRatio } from '../elementary-interval.js';
import { dotQ, subQ } from '../authored-scalar.js';
import { conservedAxes } from './prism-angular-response.js';
const one = I(1),
  two = I(2),
  sub = (a, b) => add(a, [-b[1], -b[0]]),
  sq = (x) => mul(x, x);
const low = (x) => (Number.isFinite(x) ? Math.max(0, x) : 0);
const dot = (a, b) => a.reduce((s, x, j) => add(s, mul(x, b[j])), I(0));

// Critical cosine c, u=mu+sqrt(mu²-c²). The smaller polarized
// transmission is 1-(c/u)^4. Integrate T and T/mu over [c,1].
export function capTransmission(index) {
  if (!(index > 1)) return;
  const t = div(one, I(index)),
    c = sqrt(sub(one, sq(t))),
    u = add(one, t);
  if (!(c[0] > 0)) return;
  const v = sq(div(c, u));
  const primitive = mul(u, sub(add(div(add(one, v), two), div(sq(v), I(6))), div(mul(v, sq(v)), I(10))));
  const mass = sub(primitive, mul(c, div(I(16), I(15))));
  const inverse = sub(add(logRatio(c, u, sub(u, c)), v), add(div(sq(v), I(4)), I(0.75)));
  if (!(mass[0] > 0 && inverse[0] > 0)) return;
  return { mass, inverse };
}

function barrier(H, alpha, transmission) {
  const { mass, inverse } = transmission;
  const tau = mul(H, div(inverse, mass))[1];
  if (!Number.isFinite(tau)) return;
  const p = I(low(mul(mass, beerEnclosure(tau))[0]));
  if (!p[0]) return;
  const delta = sub(one, alpha);
  const flat = low(div(p, add(delta, mul(alpha, p)))[0]);
  const result = { first: p[0], flat, A: 0, B: 0 };
  if (!(delta[0] > 0 && H[0] > 0)) return result;
  // At optical coordinate y, a reflected exponential step has mean
  // squared endpoint >= y²+2/3-C cosh(y), C=H/sinh(H).
  // A successful exit replaces at most alpha*(A+B H²) by one.
  const e = beerEnclosure(H[0]);
  const den = sub(one, sq(e));
  const C = den[0] > 0 ? I(Math.min(1, div(mul(two, mul(H, e)), den)[1])) : one;
  const ratio = add(two, div(mul(two, alpha), mul(I(3), delta)));
  const cost = add(mul(two, delta), mul(alpha, add(C, mul(p, add(ratio, sq(H))))));
  const B = div(p, cost),
    A = mul(ratio, B);
  if (add(A, mul(B, sq(H)))[1] <= 1) {
    result.A = low(A[0]);
    result.B = low(B[0]);
  }
  return result;
}

// Before leaving a solid, each extinction either absorbs with probability
// delta or restarts isotropically. Escape probability E therefore limits
// the expected number of launches to (1-alpha*E)/delta. This gives the
// equivalent escape coefficient for a uniform renewal comparison.
export function renewalExit(alpha, escape, first) {
  const delta = sub(one, alpha);
  const denominator = sub(one, mul(alpha, I(escape)));
  if (!(delta[0] > 0 && denominator[0] > 0)) return first;
  return Math.max(first, low(div(mul(delta, I(escape)), denominator)[0]));
}

// From the first extinction, every reset spends delta on absorption.
// Each departure spends at least 1-returnGain outside. A complete visit
// supplies at least effectiveExit departures per isotropic launch in
// expectation, including visits after re-entry. Charge the two losses once.
export function extinctionBudget(alpha, effectiveExit, returnGain) {
  const delta = sub(one, alpha);
  const outside = mul(I(effectiveExit), sub(one, I(returnGain)));
  const cost = add(delta, mul(alpha, outside));
  if (!(cost[0] > 0)) return { absorbed: 1, scattered: Infinity };
  return {
    absorbed: Math.min(1, div(delta, cost)[1]),
    scattered: div(alpha, cost)[1],
  };
}

export function axialEscape(faces, index, sigma, albedo) {
  const transmission = capTransmission(index);
  if (!transmission) return [];
  return conservedAxes(faces).map((f) => {
    const depth = faces.flatMap((g) =>
      g.points.map((p) =>
        dotQ(
          f.raw,
          f.origin.map((x, j) => subQ(x, p[j])),
        ),
      ),
    );
    const far = depth.reduce((a, b) => (subQ(a, b).n > 0 ? a : b));
    const half = div(I(far), mul(two, f.metric)),
      origin = f.origin.map(I),
      normal = f.normal;
    const bands = sigma.map((s, c) => barrier(mul(s, half), albedo[c], transmission));
    function read(cell, c) {
      const band = bands[c];
      if (!band) return { first: 0, escape: 0 };
      const z = cell
        ? sub(
            dot(
              normal,
              origin.map((x, j) => sub(x, cell[j])),
            ),
            half,
          )
        : I(0);
      const y = mul(sigma[c], I(Math.max(0, z[0], -z[1])));
      const square = sq(y);
      const first = low(mul(I(band.first), add(one, div(square, two)))[0]);
      const quadratic = low(add(I(band.A), mul(I(band.B), square))[0]);
      const renewed = low(add(I(first), mul(sub(one, I(first)), mul(albedo[c], I(band.flat))))[0]);
      return { first, escape: Math.max(band.flat, quadratic, renewed) };
    }
    return { half, normal, origin, bands, read };
  });
}
