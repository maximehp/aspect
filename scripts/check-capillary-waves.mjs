import assert from 'node:assert/strict';
import { prepareCapillaryWaves } from '../src/water/capillary-waves.js';
import { prepareCapillarySeries } from '../src/water/capillary-series.js';

const material = {vapor:1, liquid:3, A:1, kappa:.4, rho0:3};
const zeros = [0,0,0], dot = (x,y) => x.reduce((s,v,i) => s+v*y[i], 0);
const close = (x,y,tol=3e-13) => assert.ok(Math.abs(x-y) <= tol, `${x} versus ${y}`);

// This density perturbation is a*(1-cos(k·x))^3. Every spatial derivative
// through fifth order vanishes at the origin. The reference sums the three
// standing-wave solutions, with their respective physical dispersion.
const a = .02, k = [.9,-.41,.34], dk = Math.hypot(...k), weights = [2.5,-3.75,1.5,-.25];
const modes = weights.slice(1).map((v,j) => ({k:k.map(w=>w*(j+1)), cos:a*v}));
const packet = prepareCapillaryWaves({...material, density:{mean:a*weights[0], modes}});
for (const degree of [0,2,4])
  close(weights.reduce((sum,w,n) => sum+w*n**degree, 0), 0);
const t = .3, origin = packet.sample(zeros,0), later = packet.sample(zeros,t);
close(origin.density,material.rho0);
const omega = n => n*dk*Math.sqrt(3*(8 + material.kappa*(n*dk)**2));
const signal = a*weights.reduce((s,w,n) => s+w*Math.cos(omega(n)*t), 0);
close(later.density, material.rho0 + signal);
assert.ok(Math.abs(signal) > 1e-3);

// Independently integrate continuity and all three primitive momentum
// components by RK4. This never decomposes velocities into polarizations.
function integrate(config, wave, time, steps = 128) {
  const {rho0} = config, g = 12*(rho0-2)**2 - 4 + config.kappa*dot(wave.k,wave.k);
  function rhs(y) {
    const c = y.slice(2,5), s = y.slice(5);
    return [-rho0*dot(wave.k,s), rho0*dot(wave.k,c),
      ...wave.k.map((v,i)=>-v*g*y[1]+(wave.fc?.[i] ?? 0)), ...wave.k.map((v,i)=>v*g*y[0]+(wave.fs?.[i] ?? 0))];
  }
  let y = [wave.rc, wave.rs, ...wave.uc, ...wave.us];
  const step = time/steps;
  for (let i = 0; i < steps; i++) {
    const stage = (s,h) => y.map((v,j) => v+h*s[j]);
    const p = rhs(y), q = rhs(stage(p,step/2)), r = rhs(stage(q,step/2)), s = rhs(stage(r,step));
    y = y.map((v,j) => v + step*(p[j]+2*q[j]+2*r[j]+s[j])/6);
  }
  return y;
}
const errors = [];
for (const [label, rho0, kappa, k] of [
  ['stable',3,.4,[.9,-.4,.73]], ['unstable',2,.1,[-.64,.2,.43]],
  ['neutral',2,1,[0,2,0]], ['near-neutral stable',2,1+2**-38,[0,2,0]],
  ['near-neutral unstable',2,1-2**-38,[0,2,0]]
]) {
  const boost = [.26,-.17,.43], config = {...material,rho0,kappa,boost};
  const wave = {k, rc:.13, rs:-.19, uc:[.07,-.29,.12], us:[.14,.11,-.05],
    fc:[.21,-.07,.16], fs:[-.14,.02,.09]};
  const reverse = k.map(v=>-v), clock = prepareCapillaryWaves({...config,
    density:{modes:[{k,cos:wave.rc},{k:reverse,sin:-wave.rs}]},
    velocity:{modes:[{k:reverse,cos:wave.uc,sin:wave.us.map(v=>-v)}]},
    acceleration:{modes:[{k,cos:wave.fc,sin:wave.fs}]}});
  const time = .47, y = integrate(config,wave,time,1024);
  let error = 0;
  for (const p of [[.71,-.43,1.23],[-.17,2.09,-.34]]) {
    const state = clock.sample(p,time), phase = dot(k,p.map((v,j)=>v-time*boost[j]));
    const c = Math.cos(phase), s = Math.sin(phase);
    const expected = [rho0+y[0]*c+y[1]*s, ...boost.map((v,j)=>v+y[2+j]*c+y[5+j]*s)];
    error = Math.max(error, ...[state.density,...state.velocity].map((v,j)=>Math.abs(v-expected[j])));
  }
  assert.ok(error < 2e-11);
  errors.push({band:label,error});
}

// Purely transverse flow travels unchanged with the uniform boost.
const transverse = prepareCapillaryWaves({...material, boost:[.3,.1,-.2],
  velocity:{modes:[{k:[.7,.7,0],cos:[-.16,.16,.35]}]}});
const before = transverse.sample([.6,-1.7,.33]);
const moved = transverse.sample([.6+.3*12,-1.7+.1*12,.33-.2*12],12);
before.velocity.forEach((v,j)=>close(moved.velocity[j],v));
close(moved.density,material.rho0);

// With λ=2 and these initial cos-density and sin-velocity amplitudes the
// spinodal solution is pure exp(-2t). Its absent growing partner overflows
// at t=360. At moderate time the decaying amplitude remains measurable.
const decaying = prepareCapillaryWaves({...material,rho0:2,kappa:2,
  density:{modes:[{k:[1,0,0],cos:.125}]}, velocity:{modes:[{k:[1,0,0],sin:[.125,0,0]}]}});
for (const time of [10,360]) {
  const measured = decaying.sample([Math.PI/2,0,0],time).velocity[0], exact = .125*Math.exp(-2*time);
  assert.ok(Math.abs(measured-exact) <= Math.max(2*Number.MIN_VALUE,2e-14*exact));
}
const uniform = prepareCapillaryWaves({...material, density:{mean:.1,modes:[{k:zeros,cos:.2,sin:7}]}});
close(uniform.sample([.3,2,7],42).density,3.3);
const gravity = prepareCapillaryWaves({...material, acceleration:{mean:[0,-1,2],modes:[{k:zeros,cos:[1,-2,1]}]}});
assert.deepEqual(gravity.sample(zeros,2).velocity,[2,-6,6]);
const balanced = prepareCapillaryWaves({...material,rho0:2,kappa:2,
  density:{modes:[{k:[1,0,0],cos:.125}]}, acceleration:{modes:[{k:[1,0,0],sin:[.25,0,0]}]}});
assert.deepEqual(balanced.sample(zeros,360), {density:2.125,velocity:zeros});
console.log(JSON.stringify({jetMatchThroughSpatialOrder:5, time:t, packetDensitySignal:signal, errors,
  transverseVelocity:moved.velocity, decayingAt10:decaying.sample([Math.PI/2,0,0],10).velocity[0]}));

// The two transverse first-order velocities are stationary in this frame.
// Their quadratic convective acceleration drives the sum and difference
// wavevectors, with zero initial second-order density and velocity.
const p = [1,0,0], q = [0,2,0], left = [0,.18,.09], right = [-.23,0,.14];
const crossModes = [1,-1].map(sign => ({
  k:q.map((v,i)=>v+sign*p[i]),
  sin:right.map((v,i)=>(dot(left,q)*v+sign*dot(right,p)*left[i])/2)
}));
const emitted = prepareCapillaryWaves({...material, acceleration:{modes:crossModes}});
const point = [.74,-.39,.18], end = .31, signalAtEnd = emitted.sample(point,end);
const reference = [material.rho0,0,0,0];
for (const m of crossModes) {
  const y = integrate(material,{k:m.k,rc:0,rs:0,uc:zeros,us:zeros,fs:m.sin},end,1024);
  const phase = dot(m.k,point), c = Math.cos(phase), s = Math.sin(phase);
  reference[0] += y[0]*c + y[1]*s;
  for (let i = 0; i < 3; i++) reference[i+1] += y[2+i]*c + y[5+i]*s;
}
const observed = [signalAtEnd.density,...signalAtEnd.velocity];
const forceError = Math.max(...observed.map((v,i)=>Math.abs(v-reference[i])));
assert.ok(forceError < 2e-12 && Math.abs(reference[0]-material.rho0) > 1e-3);

// Independently extract the even-in-amplitude response of the full nonlinear
// equations at a short time. Averaging ±ε removes both isolated transverse
// modes and all other odd powers of ε.
const short = .025, target = emitted.sample(point,short);
const targetPerturbation = [target.density-material.rho0,...target.velocity];
function evenResponse(eps) {
  const states = [-eps,eps].map(strength => {
    const sol = prepareCapillarySeries({...material, lengths:[2*Math.PI,2*Math.PI,2*Math.PI],
      order:6,density:{mean:material.rho0},velocity:{modes:[{k:p,cos:left.map(v=>v*strength)},
        {k:q,cos:right.map(v=>v*strength)}]}}).sample(point,short);
    return [sol.density-material.rho0,...sol.velocity];
  });
  return Math.max(...targetPerturbation.map((v,i)=>Math.abs((states[0][i]+states[1][i])/(2*eps**2)-v)));
}
const evenErrors = [.5,.25].map(evenResponse);
assert.ok(evenErrors[1] < evenErrors[0]/2 && evenErrors[1] < 1e-6);
console.log(JSON.stringify({quadraticSource: {time:end, point, generatedDensity:signalAtEnd.density-material.rho0,
  generatedVelocity:signalAtEnd.velocity, forceError, nonlinearComparisonTime:short, evenErrors}}));
