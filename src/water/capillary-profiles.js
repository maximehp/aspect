import { capillaryEnergy } from './capillary-energy.js';

const vector = v => v?.length === 3 && Array.from(v).every(Number.isFinite);

// Return F(d) - vapor followed by ordinary normal derivatives of F.
// The decaying exponential stays finite in both tails of a thin layer.
export function profileDerivatives({vapor, liquid, width}, distance, order = 2) {
  const weight = Math.exp(-Math.abs(distance) / width), denom = 1 + weight;
  const fraction = distance >= 0 ? 1 / denom : weight / denom;
  const shape = weight / denom ** 2, jump = liquid - vapor;
  const first = jump * shape / width, skew = 1 - 2 * fraction;
  const values = [jump * fraction, first, first * skew / width];
  if (order >= 3) values.push(first * (1 - 6 * shape) / width ** 2);
  if (order >= 4) values.push(first * skew * (1 - 12 * shape) / width ** 3);
  return values.slice(0, order + 1);
}

// Each chart supplies signed distance (increasing toward the dense side),
// its unit normal, its Laplacian K, and the world gradient of K. The
// identities hold on the regular part of the signed-distance chart.
// Profiles may carry either orientation of a density jump. Overlap changes
// the energy derivative through the *combined* density.
export function prepareCapillaryProfiles(input) {
  const material = capillaryEnergy(input);
  const { vapor, liquid, A, kappa, energy, derivative } = material;
  const { background = vapor, interfaces } = input;
  if (!(Number.isFinite(background) && background > 0) || !Array.isArray(interfaces))
    throw RangeError('A capillary profile needs a positive background density and an array of interfaces.');
  const charts = interfaces.map(({ distanceJet, sign = 1 }) => {
    if (typeof distanceJet !== 'function' || (sign !== 1 && sign !== -1))
      throw RangeError('Supply a signed-distance function and a density jump sign of +1 or -1.');
    return { distanceJet, sign };
  });
  return function sample(point) {
    if (!vector(point)) throw RangeError('Expected a finite world point.');
    let density = background;
    const terms = charts.map(({ distanceJet, sign }) => {
      const { distance, normal, laplacian, laplacianGradient } = distanceJet(point);
      if (!Number.isFinite(distance) || !Number.isFinite(laplacian) || !vector(laplacianGradient) ||
          !vector(normal) || Math.abs(Math.hypot(...normal) - 1) > 1e-10)
        throw RangeError('Expected regular signed-distance derivatives and a unit normal.');
      const [jump, first, second] = profileDerivatives(material, distance);
      density += sign * jump;
      return { rho: vapor + jump, sign, first, second, normal, laplacian, laplacianGradient };
    });
    if (!(Number.isFinite(density) && density > 0))
      throw RangeError('The combined capillary field must have positive finite density.');
    const gradient = [0, 0, 0], acceleration = [0, 0, 0];
    let chemicalPotential = derivative(density);
    for (const { rho, sign, first, second, normal, laplacian, laplacianGradient } of terms) {
      // The planar profile satisfies kappa F'' = f'(F). Cancel its steep
      // normal derivatives analytically before evaluating curvature and
      // overlap. For one flat equilibrium layer these terms vanish exactly.
      chemicalPotential -= sign * (derivative(rho) + kappa * first * laplacian);
      const difference = 12 * A * (rho - density) * ((rho - vapor) + (density - liquid));
      const normalAcceleration = first * difference + kappa * second * laplacian;
      for (let i = 0; i < 3; i++) {
        gradient[i] += sign * first * normal[i];
        acceleration[i] += sign * (normalAcceleration * normal[i] + kappa * first * laplacianGradient[i]);
      }
    }
    // The divergence of this bulk Cauchy stress is density * acceleration.
    const isotropic = energy(density) - density * chemicalPotential +
      kappa * gradient.reduce((sum, value) => sum + value * value, 0) / 2;
    return { density, gradient, chemicalPotential, acceleration,
      traction(normal) {
        const slope = gradient.reduce((sum, v, i) => sum + v * normal[i], 0);
        return normal.map((n, i) => isotropic * n - kappa * slope * gradient[i]);
      },
    };
  };
}
