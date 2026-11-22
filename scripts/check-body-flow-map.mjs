import assert from 'node:assert/strict';
import { performance } from 'node:perf_hooks';
import { createBodyFlowMap } from '../src/fluid/body-flow-map.js';

import { specimen as base } from '../water-study/flow-specimen.js';

const { width, depth, gravity, density, polygon, center, bodyMass, inertia } = base;
const norm = v => Math.hypot(...v);
const maxDiff = (a,b) => Math.max(...a.map((x,i) => Math.abs(x-b[i])));
const relative = (a,b) => norm(a.map((x,i) => x-b[i])) / norm(b);
const probeAt = [3.65,-0.49], zero = [0,0,0];

function emptyTank(panelSize) {
  const modes = 4, model = createBodyFlowMap({ ...base, polygon: [], modes, panelSize });
  const expected = Array.from({length:modes},(_,i) => {
    const k = (i+1)*Math.PI/width;
    return Math.sqrt(gravity*k*Math.tanh(k*depth));
  });
  const frequencies = model.frequencies.sort((a,b) => a-b);
  const state = model.initial(), h = 0.77, k = 2*Math.PI/width, omega = expected[1];
  state.velocity[1] = 0.02;
  const end = model.advance(state,h,zero).state, r = model.probe(...probeAt);
  const [x,y] = probeAt, grad = [-Math.sin(k*x)*Math.cosh(k*(y+depth))/Math.sinh(k*depth),
    Math.cos(k*x)*Math.sinh(k*(y+depth))/Math.sinh(k*depth)];
  const velocity = grad.map(z => z*0.02*Math.cos(omega*h));
  const location = grad.map((z,i) => probeAt[i]+z*0.02*Math.sin(omega*h)/omega);
  return { frequencyRelative: Math.max(...frequencies.map((v,i) => Math.abs(v/expected[i]-1))),
    velocityRelative: relative(r.velocityAt(end),velocity),
    mapErrorM: maxDiff(r.materialAt(end),location) };
}

// Integrate the pressure impulse directly at independent points on the input
// polygon. The body is counterclockwise, so the fluid normal points left.
function pressureIntegral(model,first,last) {
  const impulse = [0,0,0], samples = 48;
  polygon.forEach(([x,y],i) => {
    const [u,v] = polygon[(i+1)%polygon.length], dx = u-x, dy = v-y;
    for (let j = 0; j < samples; j++) {
      const t = (j+0.5)/samples, px = x+dx*t, py = y+dy*t;
      const probe = model.probe(px,py);
      const pressure = -density*(probe.potentialAt(last)-probe.potentialAt(first));
      const fx = -dy*pressure/samples, fy = dx*pressure/samples;
      impulse[0] += fx; impulse[1] += fy;
      impulse[2] += (px-center[0])*fy-(py-center[1])*fx;
    }
  });
  return impulse;
}

// Compare the material image of independent edge labels with the actual
// translated and rotated line. Tangential sliding is allowed.
function wallGap(model,state,modes,scale) {
  const scaled = { ...state, position:state.position.map(x => scale*x) };
  const [bx,by,angle] = scaled.position.slice(modes), c = Math.cos(angle), s = Math.sin(angle);
  let largest = 0;
  polygon.forEach(([x,y],i) => {
    const [u,v] = polygon[(i+1)%polygon.length], length = Math.hypot(u-x,v-y);
    const nx = (v-y)/length, ny = (x-u)/length;
    for (const fraction of [0.23,0.47,0.78]) {
      const px = x+fraction*(u-x), py = y+fraction*(v-y);
      const actualX = center[0]+bx+c*(px-center[0])-s*(py-center[1]);
      const actualY = center[1]+by+s*(px-center[0])+c*(py-center[1]);
      const [mx,my] = model.probe(px+1e-8*nx,py+1e-8*ny).materialAt(scaled);
      largest = Math.max(largest,Math.abs((mx-actualX)*(c*nx-s*ny)+(my-actualY)*(s*nx+c*ny)));
    }
  });
  return largest;
}

function run(panelSize,modes,benchmark = false) {
  const start = performance.now();
  const model = createBodyFlowMap({ ...base, modes, panelSize });
  const setupMs = performance.now()-start;
  const probe = model.probe(...probeAt), initial = model.initial(), h = 0.18;
  let state = initial, beforeLast, lastImpulse, atMaxDisplacement;
  for (const sign of [1,-1,-1,1]) {
    beforeLast = state;
    const step = model.advance(state,h,[0.4*sign,0.13*sign,0.19*sign]);
    state = step.state; lastImpulse = step.impulse;
    if (state.time === 2*h) atMaxDisplacement = state;
  }
  assert.ok(norm(state.position.slice(modes)) < 1e-15 && norm(state.velocity.slice(modes)) < 1e-15);
  const held = model.advance(state,0.6,zero).state;
  const quiet = model.advance(initial,4*h+0.6,zero).state;
  const second = model.advance(held,0.35), control = model.advance(quiet,0.35);
  const secondVelocity = Array.from(second.state.velocity.slice(modes));
  assert.equal(norm(control.state.velocity),0);
  assert.ok(norm(secondVelocity) > 1e-4 && model.energy(held).fluid > 1e-4);
  const pressure = pressureIntegral(model,held,second.state);
  const dryImpulse = secondVelocity.map((v,i) => v*(i === 2 ? inertia : bodyMass));
  assert.ok(relative(second.impulse,dryImpulse) < 1e-10);
  const split = model.advance(model.advance(held,0.125).state,0.225).state;
  assert.ok(maxDiff(split.position,second.state.position) < 1e-12);
  assert.ok(maxDiff(split.velocity,second.state.velocity) < 1e-12);
  const energyError = Math.abs(model.energy(second.state).total/model.energy(held).total-1);
  assert.ok(energyError < 1e-10);
  const displacement = probe.materialAt(held).map((x,i) => x-probeAt[i]);
  const pressureForceError = relative(pressure.slice(0,2),second.impulse.slice(0,2));
  const pressureTorqueError = Math.abs(pressure[2]/second.impulse[2]-1);
  const driven = pressureIntegral(model,beforeLast,state);
  const drivenPressureForceError = relative(driven.slice(0,2),lastImpulse.slice(0,2));
  const drivenPressureTorqueError = Math.abs(driven[2]/lastImpulse[2]-1);
  const report = { panelSize, modes, panels:model.panelCount, setupMs, reciprocity:model.reciprocityError,
    fluidEnergyJ:model.energy(held).fluid, velocity:probe.velocityAt(held), displacement,
    releasedVelocity:secondVelocity, impulse:Array.from(second.impulse), pressureForceError, pressureTorqueError,
    drivenPressureForceError, drivenPressureTorqueError, energyError };
  report.wallGapM = wallGap(model,atMaxDisplacement,modes,1);
  report.wallGapAtEightfoldStrokeM = wallGap(model,atMaxDisplacement,modes,8);
  if (benchmark) {
    const repeats = 2000;
    let work = 0;
    function measure(fn) {
      const times = [];
      for (let j = 0; j < 7; j++) {
        const t = performance.now();
        for (let i = 0; i < repeats; i++) work += fn(i);
        if (j > 0) times.push((performance.now()-t)*1000/repeats);
      }
      return times.sort((a,b) => a-b)[3];
    }
    report.freeAdvanceUs = measure(i => model.advance(held,0.1+i*1e-5).state.velocity[modes]);
    report.preparedProbeUs = measure(() => probe.materialAt(held)[0]);
    const t = performance.now();
    for (let i = 0; i < 200; i++) work += model.probe(probeAt[0]+i*1e-4,probeAt[1]).materialAt(held)[0];
    report.newProbeUs = (performance.now()-t)*1000/200;
    assert.ok(Number.isFinite(work));
  }
  console.log(JSON.stringify(report));
  return report;
}

function reflectedRelease() {
  const modes = 8, options = { ...base, modes, panelSize:0.08 };
  const reflected = { ...options, polygon: polygon.map(([x,y]) => [width-x,y]),
    center:[width-center[0],center[1]] };
  const model = createBodyFlowMap(reflected);
  let state = model.initial();
  for (const sign of [1,-1,-1,1]) state = model.advance(state,0.18,[-0.4*sign,0.13*sign,-0.19*sign]).state;
  state = model.advance(state,0.6,zero).state;
  const { impulse } = model.advance(state,0.35);
  return [-impulse[0],impulse[1],-impulse[2]];
}

function symmetricHeave() {
  const model = createBodyFlowMap({ ...base, modes:8, panelSize:0.08, center:[3,-1],
    polygon:[[2.4,-1],[3,-1.55],[3.6,-1],[3,-0.45]] });
  const { impulse } = model.advance(model.initial(),0.2,[0,0.1,0]);
  assert.ok(Math.abs(impulse[1]) > 0.01 && Math.abs(impulse[0]) < 1e-9 && Math.abs(impulse[2]) < 1e-9);
  // Equal current maps with opposite incoming wave velocities have different
  // futures. Position coefficients by themselves cannot be the saved state.
  const a = model.initial(), b = model.initial(), probe = model.probe(...probeAt);
  a.velocity[1] = 0.01;
  b.velocity[1] = -0.01;
  assert.deepEqual(probe.materialAt(a),probe.materialAt(b));
  const ia = model.advance(a,0.25).impulse, ib = model.advance(b,0.25).impulse;
  assert.ok(Math.abs(ia[1]) > 1e-4 && Math.abs(ia[1]+ib[1]) < 1e-12);
}

const flat = [0.16,0.08].map(emptyTank);
console.log('Flat tank',flat);
assert.ok(flat[1].frequencyRelative < 0.005 && flat[1].velocityRelative < 0.01 && flat[1].mapErrorM < 0.0001);
assert.ok(flat[1].frequencyRelative < flat[0].frequencyRelative);
const coarse = run(0.16,8), medium = run(0.08,8), fine = run(0.04,8,true);
const low = run(0.04,4), high = run(0.04,12);
console.log('Impulse changes', {
  panelCoarseToMedium: relative(coarse.impulse,medium.impulse), panelMediumToFine: relative(medium.impulse,fine.impulse),
  mode4to8: relative(low.impulse,fine.impulse), mode8to12: relative(fine.impulse,high.impulse)
});
assert.ok(relative(medium.impulse,fine.impulse) < 0.05);
const wallRefined = run(0.02,8);
assert.ok(wallRefined.wallGapM < 0.001 && wallRefined.wallGapAtEightfoldStrokeM > 0.001);
assert.ok(wallRefined.pressureForceError < 0.02 && wallRefined.drivenPressureForceError < 0.02);
assert.ok(wallRefined.pressureTorqueError < 0.02 && wallRefined.drivenPressureTorqueError < 0.02);
assert.ok(relative(reflectedRelease(),medium.impulse) < 1e-10);
symmetricHeave();
