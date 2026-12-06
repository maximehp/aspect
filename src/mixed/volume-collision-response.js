// All collisions of an isotropic homogeneous medium before its next physical
// boundary. A nonnegative isotropic source is bounded on its true spatial
// support. The continuation is positive and is dominated by the infinite
// free-space transport Green function. Dimensionless distance = extinction * m.
import { interval, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { newtonShell } from './isotropic-newton.js';

const I = interval,
  one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const product = (a, b) => mul(I(a), I(b))[1];
const sum = (a, b) => add(I(a), I(b))[1];
const positive = (v) => Number.isFinite(v) && v >= 0;

export function cubeRootUpper(value) {
  if (!value) return 0;
  if (!Number.isFinite(value)) return Infinity;
  const seed = I(Math.cbrt(value));
  // AM-GM verifies the ceiling independently of the library cube root.
  return div(add(mul(I(2), seed), div(I(value), mul(seed, seed))), I(3))[1];
}

function shellWidth(d, radiusCubed) {
  if (!radiusCubed) return 0;
  const radius = cubeRootUpper(radiusCubed);
  if (!d) return radius;
  // R-d = radiusCubed/(R²+Rd+d²). A lower R avoids subtracting
  // nearly equal large distances at a remote receiver.
  const rhs = add(mul(mul(I(d), I(d)), I(d)), I(radiusCubed));
  const hi = cubeRootUpper(rhs[1]);
  const lo = Math.max(d, div(I(Math.max(0, rhs[0])), mul(I(hi), I(hi)))[0]);
  const denominator = add(add(mul(I(lo), I(lo)), mul(I(lo), I(d))), mul(I(d), I(d)));
  return denominator[0] > 0 ? Math.min(radius, div(I(radiusCubed), denominator)[1]) : radius;
}

const absorbed = (h) => (!h ? 0 : Math.min(1, sub(one, beerEnclosure(h))[1]));
const flight = (d, h) => (h === 0 ? 0 : product(beerEnclosure(d)[1], absorbed(h)));
function yukawa(d, h, a) {
  if (!h) return 0;
  const near = beerEnclosure(Math.max(0, mul(I(a), I(d))[0]))[1];
  // Integral of r exp(-a*r), from d to d+h.
  const area = product(h, sum(d, product(0.5, h)));
  if (!a) return area;
  const x = product(a, h),
    exp = beerEnclosure(x);
  const travel = div(I(absorbed(x)), I(a))[1];
  const end = sub(one, mul(add(one, I(x)), exp))[1];
  const curvature = div(I(end), mul(I(a), I(a)))[1];
  return product(near, Math.min(area, sum(product(d, travel), curvature)));
}

export function collisionKernelCoefficients(c) {
  // With t=frequency², F(t)=atan(sqrt(t))/sqrt(t), H=cF/(1-cF).
  // Stieltjes inversion gives a positive pole and a continuous measure.
  // Bound both analytically, retaining the leading short-flight singularity.
  const effective = Math.max(c, div(I(2), I(3))[1]);
  const den = sub(I(3), mul(I(2), I(effective)));
  const slow = Math.max(0, sqrt(div(mul(I(3), sub(one, I(effective))), den))[0]);
  const scale = div(I(c), I(effective));
  const ratio = mul(scale, scale);
  const d = Math.max(0, mul(I(effective), sub(I(2), div(mul(mul(pi, pi), I(effective)), I(4))))[1]);
  const fast = div(mul(I(effective), I(d)), sub(one, I(d)));
  return { slow, pole: mul(ratio, div(I(3), den))[1], fast: Math.max(0, mul(ratio, fast)[1]) };
}

export function volumeCollisionResponse(scattering, absorption, bodyVolume, supportVolume) {
  const measures = Array.isArray(supportVolume)
    ? supportVolume
    : [supportVolume, supportVolume, supportVolume];
  if (
    !positive(bodyVolume) ||
    measures.length !== 3 ||
    !measures.every(positive) ||
    ![scattering, absorption].every((row) => row?.length === 3 && row.every(positive))
  )
    return;
  const channels = scattering.map((s, k) => {
    const volume = Math.min(bodyVolume, measures[k]);
    if (!s || !volume) return { zero: true };
    const sigma = add(I(s), I(absorption[k]));
    const c = Math.min(1, div(I(s), sigma)[1]);
    const measure = div(mul(I(3), mul(mul(sigma, sigma), sigma)), mul(I(4), pi));
    const supportCubed = mul(measure, I(volume))[1];
    const bodyRadius = cubeRootUpper(mul(measure, I(bodyVolume))[1]);
    const gain = Math.min(1, product(c, absorbed(bodyRadius)));
    const first = Math.min(1, product(c, absorbed(cubeRootUpper(supportCubed))));
    const loss = sub(one, I(gain))[0];
    const repeat = loss > 0 ? div(mul(I(first), I(gain)), I(loss))[1] : Infinity;
    return {
      sigma,
      c,
      supportCubed,
      repeat,
      firstAtZero: first,
      volume,
      repeatedMass: loss > 0 ? div(mul(I(volume), I(gain)), I(loss))[1] : Infinity,
      ...collisionKernelCoefficients(c),
    };
  });
  if (
    channels.some(
      (s) =>
        !s.zero && ![s.c, s.sigma[0], s.sigma[1], s.supportCubed, s.slow, s.pole, s.fast].every(positive),
    )
  )
    return;
  function gains(distance) {
    if (!positive(distance))
      throw RangeError('Expected a lower distance from the complete physical source support');
    return channels.map((s) => {
      if (s.zero) return { first: 0, higher: 0, all: 0 };
      // A smaller separation still bounds the decreasing response. Keep
      // the cubic shell calculation finite on extremely remote inputs.
      const optical = mul(I(distance), s.sigma)[0];
      const d = Number.isNaN(optical) ? 0 : Math.min(1e50, Math.max(0, optical));
      const h = shellWidth(d, s.supportCubed);
      const shellFlight = product(s.c, flight(d, h));
      const first = Number.isFinite(shellFlight) ? Math.min(s.firstAtZero, shellFlight) : s.firstAtZero;
      const spatial = sum(product(s.pole, yukawa(d, h, s.slow)), product(s.fast, yukawa(d, h, 1)));
      // The finite-body comparison and infinite-medium comparison bound the
      // same complete positive response. Neither one requires a bounce cutoff.
      const newton = newtonShell(s.c, d, h);
      const higher = Math.min(
        s.repeat,
        Number.isFinite(newton) ? newton : Infinity,
        Number.isFinite(spatial) ? spatial : Infinity,
      );
      return { first, higher, all: sum(first, higher) };
    });
  }
  // Rearrangement of a bounded source within a cone. Its solid-angle
  // fraction is measured at the receiving point, with the lower radius
  // measured in world distance. Only the first free flight has this cone.
  function firstInCone(distance, fraction) {
    if (!positive(distance) || !positive(fraction) || fraction > 1)
      throw RangeError('Expected a nonnegative separation and a solid-angle fraction in [0,1]');
    return channels.map((s) => {
      if (s.zero || !fraction) return 0;
      const optical = mul(I(distance), s.sigma)[0];
      const d = Number.isNaN(optical) ? 0 : Math.min(1e50, Math.max(0, optical));
      const cubed = div(I(s.supportCubed), I(fraction))[1];
      const cap = product(s.c, product(fraction, beerEnclosure(d)[1]));
      if (!Number.isFinite(cubed)) return Math.min(s.firstAtZero, cap);
      const weighted = product(product(s.c, fraction), flight(d, shellWidth(d, cubed)));
      return Math.min(s.firstAtZero, cap, Number.isFinite(weighted) ? weighted : cap);
    });
  }
  // Unit-height isotropic source with a finite integrated mass. Along
  // each incoming ray its occupied length l costs at least l^3/3 in
  // volume. The Lambertian measure is mu dOmega/pi, so Hölder bounds
  // its mean length by cbrt(48 V / (25 pi)). Equality at zero opacity
  // uses radial extent proportional to sqrt(mu). A shifted air entry
  // only increases the geometric volume required for the same length.
  function matteTerms(distance, firstHeight, bodyHeight, diagonal, inside) {
    const later = gains(0);
    return channels.map((s, i) => {
      if (s.zero || bodyHeight <= 0) return { first: 0, later: 0 };
      function collect(volume, height, separation) {
        if (height <= 0 || !volume) return 0;
        const mu = separation > 0 ? Math.min(1, div(I(height), I(separation))[1]) : 1;
        const angular = Math.min(1, product(mu, mu));
        if (!angular) return 0;
        // Only directions with cos(theta) <= mu can meet the source.
        // The cosine-weighted mean length *conditional* on this cone
        // is at most cbrt(48 V/(25 pi mu)); it is also <= 2 H / mu.
        const geometric = cubeRootUpper(div(mul(I(48), I(volume)), mul(mul(I(25), pi), I(mu)))[1]);
        const depth = Math.min(
          diagonal,
          geometric,
          div(mul(I(2), I(height)), I(mu))[1],
          separation > 0
            ? div(I(volume), mul(mul(pi, I(separation)), mul(I(separation), I(mu))))[1]
            : Infinity,
        );
        const extinction = s.sigma[1];
        const value = product(angular, absorbed(product(extinction, depth)));
        return inside && separation > 0
          ? product(value, beerEnclosure(Math.max(0, mul(s.sigma, I(separation))[0]))[1])
          : value;
      }
      const hi = later[i].all;
      const v =
        hi > 0 && Number.isFinite(s.repeatedMass)
          ? Math.min(bodyVolume, div(I(s.repeatedMass), I(hi))[1])
          : bodyVolume;
      return {
        first: collect(s.volume, firstHeight, distance),
        later: hi ? product(hi, collect(v, bodyHeight, 0)) : 0,
      };
    });
  }
  function matteGain(...args) {
    return matteTerms(...args).map(({ first, later }) =>
      first && later ? sum(first, later) : first || later,
    );
  }
  return { gains, firstInCone, matteTerms, matteGain };
}
