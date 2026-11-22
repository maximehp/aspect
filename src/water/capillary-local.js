// The continuity equation and the gradient of chemical potential determine
// the first two time derivatives at a point from spatial derivatives there.
import { capillaryEnergy } from './capillary-energy.js';

const axes = [0, 1, 2];
// Encode a derivative (x,y,z) by x+5y+25z. All requested total orders are
// at most four, so adding codes adds derivative orders without a carry.
const axisStep = [1, 5, 25];
const choose = [[1], [1,1], [1,2,1], [1,3,3,1], [1,4,6,4,1]];
const orders = [], productRules = [];
for (let z = 0; z <= 4; z++) for (let y = 0; y <= 4-z; y++) for (let x = 0; x <= 4-z-y; x++) {
  const key = x+5*y+25*z, terms = [];
  orders[key] = [x, y, z];
  for (let k = 0; k <= z; k++) for (let j = 0; j <= y; j++) for (let i = 0; i <= x; i++) {
    const left = i+5*j+25*k;
    terms.push([left, key-left, choose[x][i]*choose[y][j]*choose[z][k]]);
  }
  productRules[key] = terms;
}

// derivative(0,dx,dy,dz) is the ordinary spatial derivative of mass
// density; components 1..3 are velocity. Inputs and outputs are ordinary
// derivatives, with no factorials divided out. All are at one point/time.
export function capillaryLocal(material, derivative) {
  const {A, kappa, midpoint, halfJump} = capillaryEnergy(material);
  if (typeof derivative !== 'function') throw TypeError('Supply a pointwise density and velocity derivative function.');
  const cache = [[], [], [], []];
  function D(component, key) {
    if (cache[component][key] !== undefined) return cache[component][key];
    const value = derivative(component, ...orders[key]);
    if (!Number.isFinite(value)) throw RangeError('Expected a finite initial spatial derivative.');
    cache[component][key] = value;
    return value;
  }
  const rho = D(0, 0);
  if (!(rho > 0)) throw RangeError('The local density must be positive.');
  const u = axes.map(i => D(i+1, 0));
  const densityGradient = axisStep.map(s => D(0, s));
  const gradient = axes.map(i => axisStep.map(s => D(i+1, s)));
  const z = rho-midpoint;
  const f2 = 4*A*(3*z*z-halfJump*halfJump), f3 = 24*A*z;
  function laplacian(key) {
    return D(0, key+2) + D(0, key+10) + D(0, key+50);
  }
  function massRate(key) {
    // ∂^key ρ_t = −Σᵢ ∂^(key+eᵢ)(ρ uᵢ).
    let result = 0;
    for (const i of axes) for (const [a, b, weight] of productRules[key+axisStep[i]])
      result -= weight * D(0, a) * D(i+1, b);
    return result;
  }
  const rhoT = massRate(0), rhoTGradient = axisStep.map(massRate);
  const uT = axes.map(i => {
    let value = -f2*densityGradient[i] + kappa*laplacian(axisStep[i]);
    for (const j of axes) value -= u[j]*gradient[i][j];
    return value;
  });
  const uTGradient = axes.map(i => axes.map(j => {
    const s = axisStep[i]+axisStep[j];
    let value = -f3*densityGradient[i]*densityGradient[j] - f2*D(0,s) + kappa*laplacian(s);
    for (const k of axes)
      value -= gradient[k][j]*gradient[i][k] + u[k]*D(i+1,axisStep[k]+axisStep[j]);
    return value;
  }));
  let rhoTT = 0;
  for (const j of axes)
    rhoTT -= rhoTGradient[j]*u[j] + rhoT*gradient[j][j] + densityGradient[j]*uT[j] + rho*uTGradient[j][j];
  const uTT = axes.map(i => {
    let value = -f3*rhoT*densityGradient[i] - f2*rhoTGradient[i];
    for (const j of axes) {
      value += kappa*massRate(axisStep[i]+2*axisStep[j]);
      value -= uT[j]*gradient[i][j] + u[j]*uTGradient[i][j];
    }
    return value;
  });
  const first = [rhoT, ...uT], second = [rhoTT, ...uTT];
  if (!first.every(Number.isFinite) || !second.every(Number.isFinite))
    throw RangeError('Capillary local evolution exceeded finite arithmetic.');
  return {value:[rho, ...u], first, second};
}
