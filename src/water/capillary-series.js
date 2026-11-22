// Time-Taylor coefficients of the inviscid periodic Euler–Korteweg equations.
// Each spatial coefficient is a finite Fourier sum. Products add integer
// wavevectors without a grid, a spectral cutoff, or discarded small modes.
import { capillaryEnergy } from './capillary-energy.js';

const axes = [0, 1, 2];
const finiteVector = v => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite);

function accumulate(field, wave, real, imag) {
  if (real === 0 && imag === 0) return;
  const old = field.get(wave);
  if (old) { real += old[0]; imag += old[1]; }
  if (!Number.isFinite(real) || !Number.isFinite(imag))
    throw RangeError('Capillary Fourier coefficient exceeded finite arithmetic.');
  if (real === 0 && imag === 0) field.delete(wave);
  else field.set(wave, [real, imag]);
}

function spatialDerivative(input, axis) {
  const result = new Map();
  for (const [wave, [a, b]] of input) {
    const q = wave.q[axis];
    accumulate(result, wave, -q*b, q*a);
  }
  return result;
}

function addDerivative(result, field, axis, factor) {
  for (const [wave, [a, b]] of field) {
    const q = wave.q[axis] * factor;
    accumulate(result, wave, -q*b, q*a);
  }
}

// Wavevectors are in periods of the box. A scalar field is
// {mean, modes:[{k:[nx,ny,nz], cos, sin}]}. Vector amplitudes and means
// have three components. Omitted amplitudes are zero; repeated modes add.
export function prepareCapillarySeries({
  lengths, vapor, liquid, A, kappa, density, velocity = {}, order, maxProducts = 2_000_000,
}) {
  const {midpoint, halfJump} = capillaryEnergy({vapor, liquid, A, kappa});
  if (!finiteVector(lengths) || lengths.some(x => x <= 0)) throw RangeError('Expected three positive finite box lengths.');
  if (!Number.isSafeInteger(order) || order < 0 || order > 64) throw RangeError('Capillary Taylor order must be an integer from 0 to 64.');
  if (!Number.isSafeInteger(maxProducts) || maxProducts < 0) throw RangeError('Expected a nonnegative integer product budget.');
  const box = [...lengths], frequencies = box.map(x => 2*Math.PI/x);
  const registry = new Map();
  function waveAt(indices) {
    if (!finiteVector(indices) || !indices.every(Number.isSafeInteger)) throw RangeError('Expected three safe integer wave indices.');
    const key = indices.join(',');
    if (registry.has(key)) return registry.get(key);
    const q = indices.map((n, i) => n * frequencies[i]), q2 = q.reduce((s, v) => s + v*v, 0);
    if (!Number.isFinite(q2)) throw RangeError('Capillary wavevector exceeded finite arithmetic.');
    const wave = {indices:[...indices], q, q2};
    registry.set(key, wave);
    return wave;
  }
  const constant = waveAt([0, 0, 0]);
  function readField(input, vector) {
    if (!input || typeof input !== 'object' || !Array.isArray(input.modes ?? []))
      throw RangeError('Expected a Fourier field with an optional mean and modes array.');
    const fields = Array.from({length:vector ? 3 : 1}, () => new Map());
    function amplitude(value) {
      if (value === undefined) return fields.map(() => 0);
      if (vector ? !finiteVector(value) : !Number.isFinite(value))
        throw RangeError('Expected finite Fourier amplitudes of the field dimension.');
      return vector ? value : [value];
    }
    amplitude(input.mean).forEach((v, i) => accumulate(fields[i], constant, v, 0));
    for (const mode of input.modes ?? []) {
      if (!mode || typeof mode !== 'object') throw RangeError('Expected a Fourier mode.');
      const wave = waveAt(mode.k), opposite = waveAt(mode.k.map(x => -x));
      const cos = amplitude(mode.cos), sin = amplitude(mode.sin);
      fields.forEach((field, i) => {
        if (wave === constant) accumulate(field, wave, cos[i], 0);
        else {
          accumulate(field, wave, cos[i]/2, -sin[i]/2);
          accumulate(field, opposite, cos[i]/2, sin[i]/2);
        }
      });
    }
    return fields;
  }
  const rho = [readField(density, false)[0]], u = [readField(velocity, true)];
  if (!((rho[0].get(constant)?.[0] ?? 0) > 0)) throw RangeError('The initial mean density must be positive.');

  let modeProducts = 0;
  function addProduct(result, left, right, factor = 1) {
    const products = left.size * right.size;
    if (products > maxProducts - modeProducts)
      throw RangeError(`Capillary Fourier product budget exhausted (${maxProducts}).`);
    modeProducts += products;
    for (const [a, x] of left) for (const [b, y] of right) {
      const sum = a === constant ? b : b === constant ? a : waveAt(a.indices.map((v, i) => v + b.indices[i]));
      accumulate(result, sum, factor*(x[0]*y[0]-x[1]*y[1]), factor*(x[0]*y[1]+x[1]*y[0]));
    }
  }
  const shifted = new Map(rho[0]);
  accumulate(shifted, constant, -midpoint, 0);
  const z = [shifted], square = [], gradients = [], costs = [0];
  const linear = -4*A*halfJump*halfJump;
  for (let n = 0; n < order; n++) {
    const previousCost = modeProducts;
    // Maintain the coefficients of z² so the cubic constitutive term
    // requires only binary convolutions in space and Taylor order.
    const squared = new Map();
    for (let i = 0; 2*i <= n; i++) addProduct(squared, z[i], z[n-i], 2*i === n ? 1 : 2);
    square.push(squared);
    const chemical = new Map();
    for (let i = 0; i <= n; i++) addProduct(chemical, z[i], square[n-i], 4*A);
    for (const [wave, [a, b]] of z[n]) {
      const factor = linear + kappa*wave.q2;
      accumulate(chemical, wave, factor*a, factor*b);
    }
    const nextRho = new Map(), nextU = axes.map(() => new Map());
    const factor = -1/(n+1);
    gradients.push(u[n].map(component => axes.map(d => spatialDerivative(component, d))));
    for (const d of axes) {
      const massFlux = new Map();
      for (let i = 0; i <= n; i++) {
        addProduct(massFlux, rho[i], u[n-i][d]);
        for (const axis of axes)
          addProduct(nextU[d], u[i][axis], gradients[n-i][d][axis], factor);
      }
      addDerivative(nextRho, massFlux, d, factor);
      addDerivative(nextU[d], chemical, d, factor);
    }
    rho.push(nextRho);
    z.push(nextRho);
    u.push(nextU);
    costs.push(modeProducts - previousCost);
  }

  const coefficients = rho.map((r, n) => [r, ...u[n]]);
  const retained = new Set();
  const perOrder = coefficients.map((fields, n) => {
    const active = new Set();
    for (const field of fields) for (const wave of field.keys()) { active.add(wave); retained.add(wave); }
    return {order:n, wavevectors:active.size, modeProducts:costs[n]};
  });
  function sample(point, time = 0) {
    if (!finiteVector(point) || !Number.isFinite(time)) throw RangeError('Expected a finite position and time.');
    const angles = point.map((p, i) => ((p % box[i])/box[i]) * (2*Math.PI));
    const phases = new Map();
    for (const wave of retained) {
      const angle = wave.indices.reduce((s, v, i) => s + v*angles[i], 0);
      phases.set(wave, [Math.cos(angle), Math.sin(angle)]);
    }
    const values = [0, 0, 0, 0];
    for (let n = order; n >= 0; n--) coefficients[n].forEach((field, d) => {
      let term = 0;
      for (const [wave, [a, b]] of field) {
        const [cos, sin] = phases.get(wave);
        term += a*cos - b*sin;
      }
      values[d] = values[d]*time + term;
    });
    if (!values.every(Number.isFinite)) throw RangeError('Capillary series evaluation exceeded finite arithmetic.');
    return {density:values[0], velocity:values.slice(1)};
  }
  return {sample, counts:{order, wavevectors:retained.size, modeProducts, perOrder}};
}
