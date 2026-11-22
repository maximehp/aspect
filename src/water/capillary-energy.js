// Isothermal energy per volume and gradient-energy coefficient. All
// derivatives are with respect to mass density in the same unit system.
export function capillaryEnergy({ vapor, liquid, A, kappa }) {
  if (![vapor, liquid, A, kappa].every(Number.isFinite) ||
      !(liquid > vapor && vapor > 0 && A > 0 && kappa > 0))
    throw RangeError('Supply positive vapor and liquid densities in increasing order and positive energy coefficients.');
  const halfJump = (liquid - vapor) / 2, midpoint = vapor + halfJump;
  return {
    vapor, liquid, A, kappa, midpoint, halfJump,
    width: Math.sqrt(kappa / (2 * A)) / (liquid - vapor),
    energy: rho => A * ((rho - liquid) * (rho - vapor)) ** 2,
    derivative: rho => 4 * A * (rho - midpoint) * (rho - liquid) * (rho - vapor),
  };
}
