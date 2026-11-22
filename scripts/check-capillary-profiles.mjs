import assert from 'node:assert/strict';
import { capillaryEnergy } from '../src/water/capillary-energy.js';
import { prepareCapillaryProfiles } from '../src/water/capillary-profiles.js';
import { prepareCapillaryProfileMotion } from '../src/water/capillary-profile-motion.js';

const material = { vapor: 1, liquid: 3, A: 1, kappa: .08 };
const { width, derivative } = capillaryEnergy(material);
const add = (p, v, t) => p.map((x, i) => x + t * v[i]);
const dot = (a, b) => a.reduce((sum, v, i) => sum + v * b[i], 0);
const axes = [[1,0,0], [0,1,0], [0,0,1]];
const plane = (normal, level) => point => ({
  distance: dot(point, normal) - level, normal, laplacian: 0, laplacianGradient: [0,0,0],
});

// No density-gradient stencil, spatial discretization or stability step as
// the interface becomes thin. A uniform boost transports the entire profile.
const oblique = [2/3, -1/3, 2/3];
let planarChecks = 0;
for (const shrink of [1, 32, 1024]) {
  const model = { ...material, kappa: material.kappa / shrink ** 2 };
  const sample = prepareCapillaryProfiles({ ...model, interfaces: [{ distanceJet: plane(oblique, 0) }] });
  for (const z of [-15, -2, -.25, 0, 1, 12]) {
    const point = oblique.map(n => n * z * width / shrink);
    const state = sample(point);
    assert.ok(Math.abs(state.density - (1 + 2 / (1 + Math.exp(-z)))) < 2e-14);
    assert.deepEqual(state.acceleration, [0,0,0]);
    assert.ok(state.chemicalPotential === 0);
    planarChecks++;
  }
}

// A ring has two distinct principal curvatures and a hole. The signed
// distance is smooth in the box below, away from the torus medial axes.
const R = .9, tube = .3;
function ring(point) {
  const [x,y,z] = point, r = Math.hypot(x,z), s = Math.hypot(r-R,y);
  const radial = [x/r,0,z/r];
  const outward = radial.map((v,i) => (v*(r-R) + (i === 1 ? y : 0)) / s);
  return {
    distance: tube - s, normal: outward.map(v => -v), laplacian: -(2 - R/r)/s,
    laplacianGradient: outward.map((v,i) => (2-R/r)*v/s**2 - R*radial[i]/(r*r*s)),
  };
}
const tilt = plane(oblique, .69);
const sample = prepareCapillaryProfiles({ ...material,
  interfaces: [{ distanceJet: ring }, { distanceJet: tilt }] });
const fraction = d => 2 / (1 + Math.exp(-d / width));
// Separate oracle uses only scalar distances; all derivatives are taken
// from independently sampled density or chemical potential.
function rho([x,y,z]) {
  return 1 + fraction(tube - Math.hypot(Math.hypot(x,z)-R,y))
    + fraction((2*x-y+2*z)/3-.69);
}
const h = .0004;
function mu(p) {
  const lap = axes.reduce((sum, e) => sum +
    (-rho(add(p,e,2*h)) + 16*rho(add(p,e,h)) - 30*rho(p) + 16*rho(add(p,e,-h)) -
      rho(add(p,e,-2*h))) / (12*h*h), 0);
  return derivative(rho(p)) - material.kappa * lap;
}
let worstAcceleration = 0;
for (const point of [[1.03,.16,.21], [.85,.22,.28], [1.14,.11,-.08], [.73,.21,.31]]) {
  const state = sample(point);
  assert.ok(Math.abs(state.density - rho(point)) < 3e-15);
  for (const [i,e] of axes.entries()) {
    const independent = (mu(add(point,e,2*h)) - 8*mu(add(point,e,h)) +
      8*mu(add(point,e,-h)) - mu(add(point,e,-2*h))) / (12*h);
    worstAcceleration = Math.max(worstAcceleration, Math.abs(independent - state.acceleration[i]));
  }
}
assert.ok(worstAcceleration < .0001, String(worstAcceleration));

// Independent bulk and surface integrations of the same instantaneous
// momentum budget on an oblique finite control volume inside both fields.
const center=[.94,.20,.13], frame=[oblique, [-2/3,-2/3,1/3], [1/3,-2/3,-2/3]];
const half=[.09,.06,.11], nodes=[-.9324695142031521,-.6612093864662645,-.2386191860831969,
  .2386191860831969,.6612093864662645,.9324695142031521];
const weights=[.1713244923791704,.3607615730481386,.4679139345726910,
  .4679139345726910,.3607615730481386,.1713244923791704];
const volumeForce=[0,0,0], surfaceForce=[0,0,0];
const local = q => q.reduce((p, v, i) => add(p,frame[i],half[i]*v),center);
const gauss = nodes.map((x,i)=>[x,weights[i]]);
for (const [x,wx] of gauss) for (const [y,wy] of gauss) for (const [z,wz] of gauss) {
  const s = sample(local([x,y,z])), weight = half[0]*half[1]*half[2]*wx*wy*wz;
  s.acceleration.forEach((v,i) => { volumeForce[i] += weight*s.density*v; });
}
for (let i=0; i<3; i++) for (const sign of [-1,1]) {
  const j=(i+1)%3,k=(i+2)%3,normal=frame[i].map(v=>sign*v);
  for (const [x,wx] of gauss) for (const [y,wy] of gauss) {
    const q=[]; q[i]=sign; q[j]=x; q[k]=y;
    const stress = sample(local(q)).traction(normal);
    stress.forEach((v,d) => { surfaceForce[d] += half[j]*half[k]*wx*wy*v; });
  }
}
const stressBalance = Math.hypot(...surfaceForce.map((v,i)=>v-volumeForce[i]));
assert.ok(stressBalance < 3e-7, String(stressBalance));
assert.throws(() => sample([0,0,0]), /regular signed-distance/);

// Read two crossing analytic layers through the motion and stress interfaces.
// Independent momentum balance gives rho_tt = -div(rho*a) from rest.
const charts=[[oblique,.1],[[0,1,0],-.03]].map(([n,level])=>({
  distanceJet:plane(n,level),
  distanceDerivative(p,x,y,z) {
    if (x+y+z === 0) return dot(n,p)-level;
    return x+y+z === 1 ? x*n[0]+y*n[1]+z*n[2] : 0;
  },
}));
const input={...material,interfaces:charts}, stressField=prepareCapillaryProfiles(input);
const motion=prepareCapillaryProfileMotion(input), p=[.07,.02,.09];
const q=motion(p), checked=stressField(p);
assert.ok(Math.hypot(...q.first.slice(1).map((v,i)=>v-checked.acceleration[i]))<1e-11);
const derivativeStep=1e-5;
const fluxAt=(point,i)=>{ const s=stressField(point); return s.density*s.acceleration[i]; };
const massRate=-axes.reduce((sum,e,i)=>sum+(fluxAt(add(p,e,derivativeStep),i)-
  fluxAt(add(p,e,-derivativeStep),i))/(2*derivativeStep),0);
assert.ok(Math.abs(q.second[0]-massRate)<1e-6*Math.abs(massRate));
console.log({planarChecks, smallestWidth:width/1024, worstAcceleration, volumeForce, stressBalance,
  crossedLayerDensityAcceleration:q.second[0]});
