// Bound the last isotropic air event by the actual origin of its incoming
// line. All histories before that launch remain unrestricted.
import { interval as I, add, mul, div, sqrt, pi, angle } from '../elementary-interval.js';
import { cubeRootUpper } from './volume-collision-response.js';
const axes = [0, 1, 2],
  zero = I(0),
  one = I(1);
const sub = (x, y) => add(x, [-y[1], -y[0]]);
const sq = (x) => mul(x, x);
const scale = (x, y) => mul(x, I(y));
const near = (x) => Math.max(0, x[0], -x[1]);
const gap = (delta) => sqrt(delta.reduce((s, x) => add(s, sq(I(near(x)))), zero))[0];
const upper = (x) => (x >= 0 ? x : Infinity);
const ratio = (a, b) => (a[1] === 0 ? zero : b[0] > 0 ? div(a, b) : [0, Infinity]);
const delta = (box, cell) => box.map((x, j) => sub(x, cell[j]));
const fourPi = scale(pi, 4),
  pi2 = sq(pi),
  pi3 = mul(pi, pi2);

// For an oriented line launched in a box to reach the r-neighbourhood
// of the receiver, its direction must lie in the solid angle of the
// difference box expanded by r. Project onto the nearest separating
// plane. Including the origin in both transverse intervals covers all
// depths. Sum the four rectangular solid angles in their own quadrants.
export function enteringFraction(d, r) {
  const v = d.map((q) => add(q, [-r, r]));
  const j = axes.reduce((a, b) => (near(v[b]) > near(v[a]) ? b : a), 0);
  const h = I(near(v[j]));
  if (!(h[0] > 0)) return 1;
  const a = v[(j + 1) % 3],
    b = v[(j + 2) % 3];
  let sum = zero;
  for (const x of [-a[0], a[1]])
    for (const y of [-b[0], b[1]]) {
      if (!(x > 0 && y > 0)) continue;
      const R = sqrt(add(sq(h), add(sq(I(x)), sq(I(y)))));
      const t = div(mul(I(x), I(y)), mul(h, R));
      if (!(t[0] > 0) || !Number.isFinite(t[1])) return 0.5;
      sum = add(sum, angle(t));
    }
  return Math.min(0.5, upper(div(sum, fourPi)[1]));
}
// Outside radius r the full line integral of 1/d² is at most pi/r.
// At each fixed direction the azimuthal mean of the squared projected
// line coefficient is exactly one. Apply the positive-part price to
// the SUM of active line intensities, capped by radiance at every site.
// Multiple separated active pieces on one line need only its supremum.
export function redirectPrice(origins, P, L, scatter, stats) {
  if (!(P > 0 && L > 0 && scatter > 0)) return 0;
  if (!Number.isFinite(P)) return Infinity;
  const fraction = (r) =>
    Math.min(
      1,
      origins.reduce((s, d) => add(I(s), I(enteringFraction(d, r)))[1], 0),
    );
  // Only choose the price here. Certify the full inequality at that price.
  const first = Math.sqrt(P / L) / 2;
  const f = fraction(first),
    r = first / Math.sqrt(f);
  if (!(r > 0 && Number.isFinite(r))) return Infinity;
  const F = fraction(r),
    lambda = div(pi, I(r));
  // Avoid assuming a rounded product L*F is an upper.
  const certified = div(mul(scale(pi2, 4), mul(I(L), I(F))), lambda);
  const value = div(scale(add(scale(lambda, P), certified), scatter), scale(pi2, 4));
  if (stats)
    Object.assign(stats, {
      P,
      r,
      F,
      firstFraction: f,
      price: lambda[1],
      intercept: div(scale(certified, scatter), scale(pi2, 4))[1],
    });
  return upper(value[1]);
}

// Integral of the two free-flight inverse squares in R³ is pi³/R.
// In the common plane the two projected cosines reduce this exactly
// to pi/R on the shared side (zero on the opposite side). The centred
// disk maximizes 1/R against an area density with given mass and peak.
// Maximize a linear reward plus two concave powers over absorption
// shares with sum <= 1. Any nonnegative supporting price above the
// other linear rewards works. Bound the two scalar suprema outwards.
export function absorptionDual(other, self, D, air, C) {
  if (!(other || self || D || air || C)) return 0;
  if (![other, self, D, air, C].every(Number.isFinite)) return Infinity;
  const mu = Math.max(0, other, self + D / Math.sqrt(2), air + (2 * C * Math.cbrt(2)) / 3);
  if (!Number.isFinite(mu)) return Infinity;
  function excess(rate, k, square) {
    const g = sub(I(mu), I(rate))[0];
    if (k === 0) return Math.max(0, -g);
    const threshold = square ? scale(I(k), 0.5) : div(scale(I(k), 2), I(3));
    if (g <= threshold[0]) return sub(I(k), I(g))[1];
    // The stationary value on the unbounded positive half-line also
    // covers the ambiguous endpoint comparison.
    return (
      square ? ratio(sq(I(k)), I(4 * g)) : ratio(scale(mul(sq(I(k)), I(k)), 4), scale(sq(I(g)), 27))
    )[1];
  }
  return upper(add(I(mu), add(I(excess(self, D, true)), I(excess(air, C, false))))[1]);
}
export function lastAirGeometry(donors, redirectors, medium, linePower, lamps) {
  const channels = axes.map((c) => {
    const a = medium.absorption[c],
      s = medium.scattering[c];
    return {
      s,
      air: a > 0 ? div(I(s), scale(pi, 4 * a)) : undefined,
      launches: linePower ? scale(add(one, I(linePower.terminal[c])), 0.5)[1] : Infinity,
    };
  });
  // These coefficients depend only on unit source power, owner and
  // material. In particular no recipient needs to repeat the volume
  // rearrangement or reconstruct the depletion cost of every owner.
  const units = channels.map(() => new Map());
  function prepare(power, c) {
    const { s, air, launches } = channels[c];
    const m = scale(air, power);
    const radius = cubeRootUpper(div(scale(m, 3), scale(fourPi, s))[1]);
    const factor = div(I(s), scale(pi2, 4));
    const volume = mul(factor, mul(pi3, mul(scale(pi, 2 * s), sq(I(radius)))));
    const C = mul(volume, sqrt(I(0.5)))[1];
    const rows = donors.map((d) => {
      const p = d.price[c];
      if (!Number.isFinite(p)) return;
      const mass = div(scale(I(power), p), pi);
      return {
        D: mul(factor, scale(mul(pi, sqrt(mul(pi, scale(mass, d.rho[c])))), 2))[1],
        reset: ratio(I(d.rho[c]), sub(one, I(d.rho[c]))),
        surface: scale(scale(mul(factor, pi2), power), p),
      };
    });
    return { C, m, rows, factor, P: mul(I(power), I(launches))[1] };
  }
  for (const lamp of lamps)
    for (const c of axes) {
      const power = lamp.exceptional[c],
        { s, air, launches } = channels[c];
      if (
        power > 0 &&
        s &&
        air &&
        Number.isFinite(power) &&
        Number.isFinite(launches) &&
        !units[c].has(power)
      )
        units[c].set(power, prepare(power, c));
    }
  return (cell, self, gapToConnectors) => {
    const ownIndex = donors.findIndex((d) => d.i === self && d.g && !d.glossy);
    if (ownIndex < 0) return;
    const local = donors[ownIndex];
    let origins, distances;
    return (power, c, rates, B, limit, stats) => {
      const { s, air, launches } = channels[c];
      if (!power) return 0;
      if (!s || !air || !Number.isFinite(B) || !Number.isFinite(launches) || !(gapToConnectors > 0))
        return Infinity;
      if (!units[c].has(power)) return Infinity;
      const { C, m, rows, factor, P } = units[c].get(power);
      if (!rows[ownIndex]) return Infinity;
      const D = rows[ownIndex].D;
      const far = gapToConnectors === Infinity ? zero : ratio(m, mul(pi, sq(I(gapToConnectors))));
      // Spending the relaxed simplex entirely in gas already pays B
      // and the connector charge. Even a perfect angular exclusion
      // cannot make this particular comparison beat the incumbent.
      if (add(I(B), far)[0] >= limit) {
        if (stats) Object.assign(stats, { dominated: true, connector: far[1], B, limit });
        return Infinity;
      }
      origins ??= redirectors.map((b) => delta(b, cell));
      distances ??= donors.map((d) => (d === local ? Infinity : gap(delta(d.box, cell))));
      const line = {};
      if (!Number.isFinite(redirectPrice(origins, P, 1, s, line)) || !line.price) return Infinity;
      const perLaunch = scale(mul(factor, I(line.price)), power);
      const airLinear = add(add(I(B), far), mul(perLaunch, mul(fourPi, air)))[1];
      let own = 0,
        other = 0,
        owner;
      for (const [j, d] of donors.entries()) {
        const p = d.price[c],
          rate = rates.get(d)?.[c] ?? 0;
        if (!Number.isFinite(p + rate) || (!distances[j] && p)) return Infinity;
        const { reset, surface } = rows[j];
        let a = add(mul(perLaunch, reset), div(scale(I(rate), power), pi));
        if (d === local) {
          own = a[1];
          continue;
        }
        if (p) a = add(a, ratio(surface, I(2 * distances[j])));
        if (a[1] > other) {
          other = a[1];
          owner = d.i;
        }
      }
      const value = upper(add(I(line.intercept), I(absorptionDual(other, own, D, airLinear, C)))[1]);
      if (stats)
        Object.assign(stats, { ...line, owner, other, own, D, airLinear, C, connector: far[1], value });
      return value;
    };
  };
}
