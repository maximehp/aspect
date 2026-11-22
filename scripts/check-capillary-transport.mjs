import assert from 'node:assert/strict';
import { capillaryLocal } from '../src/water/capillary-local.js';
import { prepareCapillarySeries } from '../src/water/capillary-series.js';

// Independent real-space reference. The 1D primitive momentum equation is
// u_t = -∂x(u²/2 + W'(ρ) - κ ∂xxρ). No spectral operations or series in time.
const material = {vapor: 1, liquid: 3, A: 1, kappa: .1};
const W = r => ((r - 2) ** 2 - 1) ** 2;
const chemical = r => 4 * (r - 2) * ((r - 2) ** 2 - 1);
const curvature = r => 12 * (r - 2) ** 2 - 4;
const initial = 2 - .0002, amplitude = .12, duration = .008;
const samples = [0, 1 / 8, 1 / 4, 3 / 8, 1 / 2];

function neck(k, order) {
  return prepareCapillarySeries({...material, lengths: [Math.PI / k, 1, 1], order,
    density: {mean: initial + amplitude / 2, modes: [{k: [1,0,0], cos: -amplitude / 2}]},
    velocity: {mean: [0,0,0], modes: []}});
}

function reference(k, n) {
  const L = Math.PI / k, dx = L / n;
  const steps = Math.ceil(duration / (.3 * dx ** 2 / Math.sqrt(material.kappa * (initial + amplitude))));
  const dt = duration / steps;
  const field = new Float64Array(2 * n), stage = new Float64Array(2 * n);
  const flux = new Float64Array(n), head = new Float64Array(n);
  const slopes = Array.from({length: 4}, () => new Float64Array(2 * n));
  for (let i = 0; i < n; i++) field[i] = initial + amplitude * Math.sin(k * i * dx) ** 2;
  // Centered fourth-order periodic derivatives. All tested n are powers of two.
  const mask = n - 1;
  const d1 = (v, i) => (v[(i-2)&mask] - 8*v[(i-1)&mask] + 8*v[(i+1)&mask] - v[(i+2)&mask]) / (12*dx);
  function rhs(y, out) {
    for (let i = 0; i < n; i++) {
      const r = y[i], u = y[n+i];
      const lap = (-y[(i-2)&mask] + 16*y[(i-1)&mask] - 30*r + 16*y[(i+1)&mask] - y[(i+2)&mask]) / (12*dx*dx);
      flux[i] = r*u;
      head[i] = u*u/2 + chemical(r) - material.kappa*lap;
    }
    for (let i = 0; i < n; i++) {
      out[i] = -d1(flux, i);
      out[n+i] = -d1(head, i);
    }
  }
  let crossing = null;
  for (let s = 0; s < steps; s++) {
    const start = field[0];
    rhs(field, slopes[0]);
    for (let j = 1; j <= 3; j++) {
      const h = j === 3 ? dt : dt / 2;
      for (let i = 0; i < field.length; i++) stage[i] = field[i] + h * slopes[j-1][i];
      rhs(stage, slopes[j]);
    }
    for (let i = 0; i < field.length; i++)
      field[i] += dt/6 * (slopes[0][i] + 2*slopes[1][i] + 2*slopes[2][i] + slopes[3][i]);
    if (crossing === null && start < 2 && field[0] >= 2)
      crossing = dt * (s + (2 - start) / (field[0] - start));
  }
  const values = samples.map(f => [field[f*n], field[n+f*n]]);
  return {n, steps, crossing, values};
}

function difference(a, b) {
  return [0,1].map(j => Math.max(...a.map((v, i) => Math.abs(v[j] - b[i][j]))));
}
function crossingTime(series) {
  if (series.sample([0,0,0], duration).density < 2) return null;
  let lo = 0, hi = duration;
  for (let j = 0; j < 40; j++) {
    const mid = (lo + hi) / 2;
    if (series.sample([0,0,0], mid).density < 2) lo = mid;
    else hi = mid;
  }
  return (lo + hi) / 2;
}

// Check the actual cut momentum rate by integrating the series velocity.
// W' and the two space derivatives here are analytic at t=0. In 1D the
// capillary stress P = ρW' - W - κρρxx + κρx²/2 satisfies P_x = ρ μ_x.
function cutMomentumRate(k, series) {
  const right = Math.PI / (4*k);
  function traction(x) {
    const r = initial + amplitude * Math.sin(k*x) ** 2;
    const dx = amplitude*k*Math.sin(2*k*x), ddx = 2*amplitude*k*k*Math.cos(2*k*x);
    return r*chemical(r) - W(r) - material.kappa*(r*ddx - dx*dx/2);
  }
  const analytic = traction(0) - traction(right);
  function momentum(t) {
    const panels = 64;
    let sum = 0;
    for (let i = 0; i <= panels; i++) {
      const {density, velocity} = series.sample([right*i/panels,0,0], t);
      sum += (i === 0 || i === panels ? 1 : i % 2 ? 4 : 2) * density * velocity[0];
    }
    return sum * right / (3*panels);
  }
  const h = .0001;
  const estimated = (8*momentum(h/2) - momentum(h)) / (3*h);
  assert.ok(Math.abs(analytic - estimated) < 1e-7, 'initial momentum flux through the two cuts');
  return {analytic, estimated};
}

const necks = [];
for (const k of [1, 4]) {
  const refs = [64,128,256].map(n => reference(k, n)), target = refs[2];
  const coarse = difference(refs[0].values, refs[1].values);
  const fine = difference(refs[1].values, target.values);
  assert.ok(fine.every((e, j) => e < coarse[j]/8 && e < 2e-7));
  const results = [];
  let series;
  for (const order of [2,4,6,8]) {
    series = neck(k, order);
    const values = samples.map(f => {
      const q = series.sample([f*Math.PI/k,0,0], duration);
      return [q.density, q.velocity[0]];
    });
    results.push({order, errors: difference(values, target.values), crossing: crossingTime(series)});
  }
  const final = results.at(-1);
  assert.ok(final.errors.every(e => e < 2e-7));
  const secondDerivative = initial * 2*amplitude*k*k*(curvature(initial) + 4*material.kappa*k*k);
  assert.equal(Math.sign(target.values[0][0] - initial), Math.sign(secondDerivative));
  if (k === 4) {
    assert.ok(target.crossing > 0 && target.crossing < duration);
    assert.ok(final.crossing > 0 && Math.abs(final.crossing - target.crossing) < 1e-7);
    assert.ok(final.errors.every((e, j) => e < results[0].errors[j]/100));
  } else {
    assert.equal(target.crossing, null);
    assert.equal(final.crossing, null);
  }
  necks.push({k, secondDerivative, densityAtCenter: target.values[0][0], duration,
    referenceN: refs.map(r => r.n), referenceCrossings: refs.map(r => r.crossing), referenceRefinement: {coarse, fine},
    series: results, cutMomentumRate: cutMomentumRate(k, series)});
}

// A direct three-dimensional differential check independent of all spectral
// products. All three wavevectors are linearly independent. Velocity has
// transverse polarizations, so convection cannot be written as ∇|u|²/2.
const lengths = [2.8,3.7,4.1];
const density = {mean: 2.45, modes: [
  {k:[1,1,0], cos:.12}, {k:[0,1,1], sin:-.055}, {k:[1,0,1], cos:.09}
]};
const velocity = {mean: [.16,-.19,.12], modes: [
  {k:[1,1,0], sin:[.12,.27,-.09]}, {k:[0,1,1], cos:[.21,-.11,.28]},
  {k:[1,0,1], sin:[-.18,.07,.24]}
]};
const series = prepareCapillarySeries({...material, lengths, density, velocity, order: 2});
const dot = (a,b) => a.reduce((s,v,i) => s+v*b[i], 0);
function direct(point) {
  const grad = [0,0,0], gradLap = [0,0,0], u = [...velocity.mean];
  const du = Array.from({length:3}, () => [0,0,0]);
  let r = density.mean;
  for (const m of density.modes) {
    const p = m.k.map((v,i) => 2*Math.PI*v/lengths[i]), phase = dot(p, point);
    r += (m.cos ?? 0)*Math.cos(phase) + (m.sin ?? 0)*Math.sin(phase);
    const slope = -(m.cos ?? 0)*Math.sin(phase) + (m.sin ?? 0)*Math.cos(phase);
    p.forEach((v,i) => { grad[i] += v*slope; gradLap[i] -= dot(p,p)*v*slope; });
  }
  for (const m of velocity.modes) {
    const p = m.k.map((v,i) => 2*Math.PI*v/lengths[i]), phase = dot(p, point);
    for (let i = 0; i < 3; i++) {
      const c = m.cos?.[i] ?? 0, s = m.sin?.[i] ?? 0;
      u[i] += c*Math.cos(phase) + s*Math.sin(phase);
      p.forEach((v,j) => du[i][j] += v*(-c*Math.sin(phase) + s*Math.cos(phase)));
    }
  }
  return [ -dot(grad,u) - r*(du[0][0]+du[1][1]+du[2][2]),
    ...grad.map((v,i) => -dot(u,du[i]) - curvature(r)*v + material.kappa*gradLap[i]) ];
}
let derivativeError = 0;
const probes = [[0,0,0],[.17,.33,.61],[.55,1.41,.72],[1.74,.62,2.21]];
const rates = probes.map(p => {
  const observe = t => { const q = series.sample(p,t); return [q.density, ...q.velocity]; };
  const h = .0002, a = observe(0), b = observe(h/2), c = observe(h), exact = direct(p);
  exact.forEach((v,i) => derivativeError = Math.max(derivativeError, Math.abs((4*b[i]-3*a[i]-c[i])/h - v)));
  return exact;
});
assert.ok(derivativeError < 1e-8);
assert.ok(rates.some(r => Math.abs(r[3]) > .1));
for (const neck of necks) console.log(JSON.stringify(neck));
console.log(JSON.stringify({mixed3D: {rates, derivativeError, counts: series.counts}}));

function periodicDerivative(point) {
  return (component, dx, dy, dz) => {
    const field = component === 0 ? density : velocity;
    const extract = v => (component === 0 ? v : v?.[component-1]) ?? 0;
    const order = dx + dy + dz;
    let result = order === 0 ? extract(field.mean) : 0;
    for (const m of field.modes) {
      const q = m.k.map((v,i) => 2*Math.PI*v/lengths[i]);
      const phase = dot(q,point) + order*Math.PI/2;
      result += q[0]**dx * q[1]**dy * q[2]**dz *
        (extract(m.cos)*Math.cos(phase) + extract(m.sin)*Math.sin(phase));
    }
    return result;
  };
}

let periodicFirst = 0, periodicSecond = 0;
for (const point of probes) {
  const local = capillaryLocal(material, periodicDerivative(point));
  const observe = t => { const q = series.sample(point,t); return [q.density, ...q.velocity]; };
  const h = .03125, plus = observe(h), minus = observe(-h), at = observe(0);
  for (let i = 0; i < 4; i++) {
    assert.ok(Math.abs(local.value[i] - at[i]) < 1e-14);
    periodicFirst = Math.max(periodicFirst, Math.abs(local.first[i] - (plus[i]-minus[i])/(2*h)));
    periodicSecond = Math.max(periodicSecond, Math.abs(local.second[i] - (plus[i]+minus[i]-2*at[i])/(h*h)));
  }
}
assert.ok(periodicFirst < 1e-12 && periodicSecond < 1e-10);

// Three translated, anisotropic Gaussians in unbounded space. Each precision
// is the reciprocal variance on that axis. Fields approach a constant at infinity.
const background = [2.47,.14,-.09,.12];
const packets = [
  {center:[.2,-.4,.5], precision:[1.2,2.1,.7], amplitude:[.18,-.12,.2,.11]},
  {center:[-.3,.65,-.2], precision:[2.2,.6,1.9], amplitude:[-.095,.18,.04,-.15]},
  {center:[.61,.2,-.34], precision:[.81,1.54,2.4], amplitude:[.064,.08,-.23,.07]}
];
function gaussianDerivative(point) {
  const terms = packets.map(({center, precision, amplitude}) => {
    const d = point.map((v,i) => v-center[i]);
    const exp = Math.exp(-d.reduce((s,v,i) => s+precision[i]*v*v/2, 0));
    const factors = precision.map((a,i) => {
      const p = [1,-a*d[i]];
      for (let n = 1; n < 4; n++) p.push(-a*d[i]*p[n] - n*a*p[n-1]);
      return p;
    });
    return {amplitude, exp, factors};
  });
  return (component, dx, dy, dz) => terms.reduce((sum, {amplitude,exp,factors}) =>
    sum + amplitude[component]*exp*factors[0][dx]*factors[1][dy]*factors[2][dz],
  dx+dy+dz === 0 ? background[component] : 0);
}

// Separate evaluation of U_t in real coordinates. The Laplacian of a Gaussian
// is a quadratic polynomial times that Gaussian; differentiate this expression
// directly. Neither this evaluator nor the stencils below calls capillaryLocal.
function gaussianRate(point) {
  const value = [...background], grad = value.map(() => [0,0,0]), gradLap = [0,0,0];
  for (const {center, precision:a, amplitude} of packets) {
    const d = point.map((v,i) => v-center[i]);
    const e = Math.exp(-d.reduce((s,v,i) => s+a[i]*v*v/2, 0));
    const logGrad = d.map((v,i) => -v*a[i]);
    const lapFactor = logGrad.reduce((s,v,i) => s+v*v-a[i], 0);
    for (let i = 0; i < 4; i++) {
      value[i] += e*amplitude[i];
      for (let j = 0; j < 3; j++) grad[i][j] += e*amplitude[i]*logGrad[j];
    }
    for (let j = 0; j < 3; j++)
      gradLap[j] += amplitude[0]*e*(logGrad[j]*lapFactor + 2*a[j]*a[j]*d[j]);
  }
  const r = value[0], u = value.slice(1);
  const rate = [-dot(u,grad[0]) - r*(grad[1][0]+grad[2][1]+grad[3][2]),
    ...gradLap.map((v,i) => -dot(u,grad[i+1]) - curvature(r)*grad[0][i] + material.kappa*v)];
  return {value, grad, rate};
}

function secondByStencil(point, h) {
  const cache = new Map();
  function state(offset) {
    const key = offset.join(',');
    if (!cache.has(key)) cache.set(key, gaussianRate(point.map((v,i) => v+h*offset[i])));
    return cache.get(key);
  }
  const origin = [0,0,0], axes = [0,1,2];
  function stencil(offset, axis, f, weights) {
    return weights.reduce((s,weight,i) => {
      const at = [...offset];
      at[axis] += i-2;
      return s + weight*f(at);
    }, 0);
  }
  const d1 = (axis, f) => stencil(origin, axis, f, [1,-8,0,8,-1])/(12*h);
  function headRate(offset) {
    const {value,rate} = state(offset);
    const lap = axes.reduce((s,j) =>
      s+stencil(offset,j,p=>state(p).rate[0],[-1,16,-30,16,-1])/(12*h*h), 0);
    return curvature(value[0])*rate[0] - material.kappa*lap;
  }
  const {value, rate, grad} = state(origin), u = value.slice(1), ut = rate.slice(1);
  const densityRate = -axes.reduce((s,j) => s+d1(j,p=>{
    const q = state(p);
    return q.rate[0]*q.value[j+1] + q.value[0]*q.rate[j+1];
  }), 0);
  return [densityRate, ...axes.map(i => -dot(ut,grad[i+1])
    - dot(u,axes.map(j=>d1(j,p=>state(p).rate[i+1]))) - d1(i,headRate))];
}

const errors = [0,0,0], spacings = [.04,.02,.01];
let localFirst = 0;
const gaussianRates = [[.23,-.19,.41],[-.62,.47,-.3],[.79,.84,.12]].map(point => {
  const local = capillaryLocal(material, gaussianDerivative(point)), first = gaussianRate(point).rate;
  localFirst = Math.max(localFirst,...first.map((v,i) => Math.abs(v-local.first[i])));
  for (const [j,h] of spacings.entries()) {
    const other = secondByStencil(point,h);
    errors[j] = Math.max(errors[j], ...other.map((v,i) => Math.abs(v-local.second[i])));
  }
  return local.second;
});
assert.ok(localFirst < 1e-12);
assert.ok(errors[1] < errors[0]/10 && errors[2] < errors[1]/10 && errors[2] < 1e-6,
  'second time derivative must agree under spatial refinement');
console.log(JSON.stringify({local: {periodicFirst, periodicSecond, gaussianRates, localFirst, spacings, errors}}));
