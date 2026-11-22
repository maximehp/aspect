// Compose ordinary derivatives on the actual signed-distance charts before
// applying the fluid equations to their combined density and the velocity.
import { capillaryEnergy } from './capillary-energy.js';
import { capillaryLocal } from './capillary-local.js';
import { profileDerivatives } from './capillary-profiles.js';

const step = [1, 5, 25];
const orders = [], patterns = [];
for (let z = 0; z <= 4; z++) for (let y = 0; y <= 4-z; y++) for (let x = 0; x <= 4-z-y; x++) {
  const key = x+5*y+25*z;
  orders[key] = [x,y,z];
  // Each differentiation either acts on F, starting a new derivative of
  // the distance, or differentiates one of the existing distance factors.
  let partitions = [[]];
  for (const [axis, count] of orders[key].entries()) for (let n = 0; n < count; n++) {
    const next = [];
    for (const terms of partitions) {
      next.push([...terms, step[axis]]);
      for (let j = 0; j < terms.length; j++) {
        const raised = [...terms];
        raised[j] += step[axis];
        next.push(raised);
      }
    }
    partitions = next;
  }
  const merged = new Map();
  for (const factors of partitions) {
    const name = factors.sort((a,b) => a-b).join(',');
    if (merged.has(name)) merged.get(name).weight++;
    else merged.set(name, {factors, weight:1});
  }
  patterns[key] = [...merged.values()];
}

const resting = () => 0;

// motion(point, velocityDerivative) takes a world-space point and a callback
// for derivatives of velocity components 0..2 at that point. Omitting the
// velocity supplies a fluid instantaneously at rest throughout its vicinity.
export function prepareCapillaryProfileMotion(input) {
  const material = capillaryEnergy(input);
  const {background = material.vapor, interfaces} = input;
  if (!(Number.isFinite(background) && background > 0) || !Array.isArray(interfaces))
    throw RangeError('Expected a positive background density and an array of interfaces.');
  const charts = interfaces.map(({sign = 1, distanceDerivative}) => {
    if ((sign !== 1 && sign !== -1) || typeof distanceDerivative !== 'function')
      throw RangeError('Supply a signed-distance derivative function and a density jump sign of +1 or -1.');
    return {sign, distanceDerivative};
  });
  return function motion(point, velocityDerivative = resting) {
    if (point?.length !== 3 || !Array.from(point).every(Number.isFinite) || typeof velocityDerivative !== 'function')
      throw RangeError('Expected a finite world point and a velocity derivative function.');
    const profiles = charts.map(({sign, distanceDerivative}) => {
      const cache = [];
      function distance(key) {
        if (cache[key] !== undefined) return cache[key];
        const value = distanceDerivative(point, ...orders[key]);
        if (!Number.isFinite(value)) throw RangeError('Expected finite derivatives on a regular signed-distance chart.');
        cache[key] = value;
        return value;
      }
      const derivatives = profileDerivatives(material, distance(0), 4);
      if (Math.abs(Math.hypot(...step.map(distance)) - 1) > 1e-10)
        throw RangeError('Expected a unit signed-distance gradient.');
      return {sign, distance, derivatives};
    });
    return capillaryLocal(material, (component, x, y, z) => {
      if (component > 0) return velocityDerivative(component-1, x, y, z);
      const key = x+5*y+25*z;
      let sum = key === 0 ? background : 0, correction = 0;
      for (const {sign, distance, derivatives} of profiles) {
        for (const {factors, weight} of patterns[key]) {
          let term = sign * weight * derivatives[factors.length];
          for (const factor of factors) term *= distance(factor);
          // Oppositely oriented jumps and mixed derivatives may cancel.
          const next = sum + term;
          correction += Math.abs(sum) >= Math.abs(term) ? (sum-next)+term : (term-next)+sum;
          sum = next;
        }
      }
      return sum+correction;
    });
  };
}
