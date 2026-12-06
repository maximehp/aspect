// Bound the radiation of a finite mirror in homogeneous isotropic air.
// Keep both angular radiance and projected angular mass at the mirror.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { volumeCollisionResponse } from './volume-collision-response.js';

const axes = [0, 1, 2];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const product = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const absMin = (r) => Math.max(0, r[0], -r[1]);

export function mirrorAreaPotential(area, box, origin, n) {
  const radius2 = div(I(area), pi);
  return function potential(cell) {
    const delta = cell.map((v, j) => sub(v, origin[j]));
    const normal = absMin(delta.reduce((s, v, j) => add(s, mul(v, n[j])), I(0)));
    const gap2 = cell.reduce((s, v, j) => {
      const gap = I(absMin(sub(v, box[j])));
      return add(s, mul(gap, gap));
    }, I(0));
    const distance = Math.max(normal, sqrt([Math.max(0, gap2[0]), gap2[1]])[0]);
    // The centred equal-area disk maximizes the integral of 1/r at
    // a fixed height, even when the receiver touches the mirror plane.
    const disk = div(mul(I(2), I(area)), add(I(normal), sqrt(add(mul(I(normal), I(normal)), radius2))))[1];
    return Math.min(disk, distance > 0 ? div(I(area), I(distance))[1] : Infinity);
  };
}

export function halfLineScatterCoefficient(peak, cosineMean, scattering) {
  // Along a ray at angle theta to the receiver, changing variable to
  // the receiver's viewing angle gives a circular arc of length pi-theta.
  // Its maximal positive projected integral is 2*cos(theta/2). Integrating
  // the resulting 1/sin(theta/2) over the most concentrated admissible
  // cap gives 4*pi*sqrt(peak*cosineMean) for unit focal separation.
  return peak && cosineMean && scattering
    ? div(mul(I(scattering), sqrt(mul(I(peak), I(cosineMean)))), pi)[1]
    : 0;
}
export function mirrorScatterEnvelope(air, med, diameter, peak, cosineMean, power) {
  const height = peak.map((v) => product(0.5, v));
  const volume = axes.map((c) => {
    if (!med.scattering[c] || !height[c] || !power[c]) return 0;
    const collision = sub(I(1), beerEnclosure(product(air.sigma[c][1], diameter)));
    return Math.min(
      air.body,
      div(mul(I(power[c]), collision), mul(mul(I(4), pi), mul(air.sigma[c], I(height[c]))))[1],
    );
  });
  const kernel = volumeCollisionResponse(med.scattering, med.absorption, air.body, volume);
  if (!kernel) return;
  const first = axes.map((c) => halfLineScatterCoefficient(peak[c], cosineMean[c], med.scattering[c]));
  return {
    collect(d) {
      const top = add(I(med.center[d.axis]), mul(I(d.sign), I(med.half[d.axis])));
      const depth = Math.max(0, mul(I(d.sign), sub(top, I(d.qbox[d.axis][0])))[1]);
      const terms = kernel.matteTerms(0, depth, depth, diameter, false);
      const rgb = axes.map((c) => product(d.color[c], product(air.albedo[c], height[c])));
      const one = axes.map((c) => product(rgb[c], terms[c].first));
      const later = axes.map((c) => product(rgb[c], terms[c].later));
      const coefficient = axes.map((c) => product(first[c], d.color[c]));
      return {
        later,
        first(v) {
          return coefficient.map((x, c) => Math.min(one[c], product(x, v)));
        },
      };
    },
  };
}
