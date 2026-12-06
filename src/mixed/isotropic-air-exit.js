// Opposite final free flights begin at the same isotropic collision. Their
// optical lengths share one chord of the bounded host medium. This bounds
// terminal angular power after all scatterings, before the next material.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure, logRatio } from '../elementary-interval.js';
import { exact, addQ, subQ } from '../authored-scalar.js';
import { cubeRootUpper } from './volume-collision-response.js';
const one = I(1),
  zero = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const probability = (r) => [Math.max(0, r[0]), Math.min(1, r[1])];
const square = (r) => mul(r, r);
const positive = (q) => Math.max(0, q);
function leastTransmission(s, length) {
  return length === 0 || s === 0 ? 1 : beerEnclosure(mul(I(s), I(length))[1])[0];
}
export function isotropicAirExit(medium) {
  const { half, scattering, absorption } = medium;
  if (
    medium.center?.length !== 3 ||
    !medium.center.every(Number.isFinite) ||
    (medium.phase ?? 'isotropic') !== 'isotropic' ||
    (medium.anisotropy ?? 0) !== 0 ||
    ![half, scattering, absorption].every(
      (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0),
    ) ||
    half.some((x) => x === 0)
  )
    return;
  const widths = half.map((h) => mul(I(2), I(h))),
    diameter = sqrt(widths.reduce((s, w) => add(s, square(w)), zero))[1];
  const volume = widths.reduce((s, w) => mul(s, w), one);
  const sphereVolumeRadius3 = div(mul(I(3), volume), mul(I(4), pi))[1];
  if (!Number.isFinite(diameter) || !Number.isFinite(sphereVolumeRadius3)) return;
  const radius = cubeRootUpper(sphereVolumeRadius3);
  const optics = scattering.map((s, c) => {
    const sigma = add(I(s), I(absorption[c])),
      a = !s ? zero : !absorption[c] ? one : probability(div(I(s), sigma));
    const t = s || absorption[c] ? sigma[1] : 0,
      survive = leastTransmission(t, Math.min(radius, diameter / 2));
    return { sigma: t, a, survive, more: Math.min(1, mul(I(a[1]), sub(one, I(survive)))[1]) };
  });
  const escape = optics.map(({ a, survive: minimum }) => {
    const survive = I(minimum);
    // s/(1-a+a*s) increases with both s and a.
    const removed = sub(one, mul(I(a[0]), sub(one, survive)));
    return a[0] === 1 ? 1 : Math.max(0, Math.min(1, div(survive, removed)[0]));
  });
  // For an antipodal set of fractional solid angle v, its mean central
  // half-chord cubed is at most 3V/(4*pi*v), by spherical coordinates.
  const halfLength = (v, limit) =>
    v > 0 ? Math.min(limit / 2, cubeRootUpper(div(I(sphereVolumeRadius3), I(v))[1])) : limit / 2;
  function cone(axis, cutoff = 0) {
    if (
      axis?.length !== 3 ||
      !axis.every(Number.isFinite) ||
      !Number.isFinite(cutoff) ||
      cutoff < 0 ||
      cutoff > 1
    )
      return;
    const scale = Math.max(...axis.map(Math.abs));
    if (!scale) return;
    const v = axis.map((x) => (scale >= 1e-300 ? div(I(Math.abs(x)), I(scale)) : I(0))),
      length = sqrt(v.reduce((s, x) => add(s, square(x)), zero));
    const n = v.map((x) => (length[0] > 0 ? probability(div(x, length)) : [0, 1])),
      c = I(cutoff);
    const f = probability(mul(I(0.5), sub(one, c))),
      sin = sqrt(sub(one, square(c)));
    let chord = diameter;
    for (let j = 0; j < 3; j++) {
      const min = sub(mul(c, n[j]), mul(sin, sqrt(sub(one, square(n[j])))))[0];
      if (min > 0) chord = Math.min(chord, div(widths[j], I(min))[1]);
    }
    const capHalf = halfLength(positive(mul(I(2), f)[0]), chord),
      restHalf = halfLength(cutoff, diameter);
    const rows = optics.map(({ a, sigma }, channel) => {
      const s = I(optics[channel].survive);
      const cap = I(leastTransmission(sigma, capHalf)),
        directed = I(leastTransmission(sigma, 2 * capHalf));
      const rest = I(leastTransmission(sigma, restHalf));
      const ratioUpper = (p, others) => {
        const denom = sub(one, mul(I(a[1]), sub(one, add(p, others))));
        return denom[0] > 0 ? div(p, denom)[1] : 1;
      };
      const ratioLower = (p) => {
        // All complementary directions together receive at most 1-f.
        const denom = sub(one, mul(I(a[0]), sub(f, p)));
        return positive(div(p, denom)[0]);
      };
      const p = I(f[1]),
        opposite = mul(f, directed),
        outside = mul(c, rest);
      const both = probability(mul(I(2), f));
      const pairedLo = mul(both, cap);
      const pairedDen = sub(one, mul(I(a[0]), sub(both, pairedLo)));
      const baseDen = sub(one, mul(I(a[1]), sub(one, s)));
      const hi = Math.min(1, baseDen[0] > 0 ? div(p, baseDen)[1] : 1, ratioUpper(p, add(opposite, outside)));
      const pairHi = Math.min(1, baseDen[0] > 0 ? div(both, baseDen)[1] : 1, ratioUpper(I(both[1]), outside));
      const oppositeRatio = leastTransmission(sigma, chord);
      return {
        one: cutoff === 1 ? [0, 0] : [ratioLower(opposite), hi],
        pair:
          cutoff === 1
            ? [0, 0]
            : [
                cutoff === 0 ? escape[channel] : pairedDen[0] > 0 ? positive(div(pairedLo, pairedDen)[0]) : 0,
                pairHi,
              ],
        // Per-steradian density relative to isotropic launch. Unlike a
        // finite cone the atom uses the full directional chord maximum.
        density: [oppositeRatio, baseDen[0] > 0 ? div(one, baseDen)[1] : Infinity],
        oppositeRatio,
      };
    });
    return {
      one: [0, 1].map((e) => rows.map((r) => r.one[e])),
      pair: [0, 1].map((e) => rows.map((r) => r.pair[e])),
      relativeDensity: [0, 1].map((e) => rows.map((r) => r.density[e])),
      oppositeRatio: rows.map((r) => r.oppositeRatio),
      chord,
    };
  }
  // A ray reaching the indicated coating must have its final scatter on
  // its incident side. Charge the first scattering in this physical slab
  // as a stopping event, including arbitrarily many previous air returns.
  const bounds = half.map((h, j) => [
    I(subQ(exact(medium.center[j]), exact(h)))[0],
    I(addQ(exact(medium.center[j]), exact(h)))[1],
  ]);
  const hemisphere = cone([1, 0, 0]).one[1];
  function slab(axis, side, plane) {
    if (
      ![0, 1, 2].includes(axis) ||
      ![-1, 1].includes(side) ||
      plane?.length !== 2 ||
      !plane.every(Number.isFinite) ||
      plane[1] < plane[0]
    )
      return;
    const h = Math.min(
      widths[axis][1],
      positive(side > 0 ? sub(I(bounds[axis][1]), I(plane[0]))[1] : sub(I(plane[1]), I(bounds[axis][0]))[1]),
    );
    function entry(distance) {
      if (!h || distance >= diameter) return optics.map(() => 0);
      const minCos = positive(div(I(distance), I(diameter))[0]),
        span = sub(one, I(minCos));
      const edge = positive(div(I(h), I(diameter))[0]);
      const limit = Math.min(1, Math.max(edge, minCos));
      const baseline = mul(I(diameter), I(positive(sub(I(limit), I(minCos))[1])));
      const mean =
        limit > 0 && span[0] > 0
          ? Math.min(
              diameter,
              div(add(baseline, mul(I(h), logRatio(I(limit), one, sub(one, I(limit))))), span)[1],
            )
          : diameter;
      return optics.map(({ a, sigma }) => {
        if (!a[1]) return 0;
        // Dropping Beer loss on the approach preserves the ceiling even
        // for the most penetrating path to the front of the slab.
        const loss = sub(one, I(leastTransmission(sigma, mean)));
        return Math.min(1, mul(mul(I(0.5), span), mul(I(a[1]), loss))[1]);
      });
    }
    const first = entry(0),
      hit = first.map((v, c) => {
        if (!v) return 0;
        const den = add(sub(one, I(optics[c].more)), I(v));
        return den[0] > 0 ? Math.min(1, div(I(v), den)[1]) : 1;
      });
    function gain(distance) {
      if (!Number.isFinite(distance) || distance < 0) return;
      const begin = distance ? entry(distance) : first;
      return begin.map((v, c) => {
        if (!hit[c]) return 0;
        const more = optics[c].more;
        return Math.min(hit[c], add(mul(I(more), I(hit[c])), mul(I(v), sub(one, I(hit[c]))))[1]);
      });
    }
    return {
      height: h,
      hemisphere: hemisphere.slice(),
      firstEntry: hit,
      from(point) {
        if (point?.length !== 3 || !point.every(Number.isFinite)) return;
        const d = side > 0 ? sub(I(plane[0]), I(point[axis])) : sub(I(point[axis]), I(plane[1]));
        if (!h) return [0, 0, 0];
        if (d[0] <= 0) return hemisphere.slice();
        return gain(d[0]).map((v, c) => Math.min(1, mul(I(v), I(hemisphere[c]))[1]));
      },
      capture(mass, inSlab) {
        return mass.map((v, c) => {
          if (!h || !v) return 0;
          const inMass = Math.min(v, inSlab[c]);
          return mul(I(hemisphere[c]), add(mul(I(hit[c]), I(v)), mul(sub(one, I(hit[c])), I(inMass))))[1];
        });
      },
    };
  }
  return { escape: [escape, [1, 1, 1]], cone, slab };
}
