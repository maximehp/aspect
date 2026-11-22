// Local virtual work and finite-space observation identities.
import assert from 'node:assert/strict';
import { compileVolumeLaw, createVolumeMaterial } from '../src/water/volume-law.js';

function box(y,Y) {
  return {vertices:[[-1,y,-1],[1,y,-1],[1,Y,-1],[-1,Y,-1],[-1,y,1],[1,y,1],[1,Y,1],[-1,Y,1]],
    faces:[[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]]};
}
const radius=.5,relaxationTime=.25;
const setup={water:[{id:'fluid',parts:[box(0,4)]}],solids:[{id:'drive',parts:[box(-1,0)],velocity:[1,0,0]}],
  gravity:[0,0,0],density:1,radius,relaxationTime};
const p=[0,.25,0],far=[0,3.99,0],h=1/64;
const close=(x,y,eps=3e-12)=>assert.ok(Math.abs(x-y)<=eps,`${x} versus ${y}`);
const options={speedTolerance:1,velocityProbes:[{point:p,tolerance:.0001}]};
const law=compileVolumeLaw(setup),coarse=law.project(h,{speedTolerance:1}),fine=law.project(h,options);
const regions=fine.responses.get('fluid').regions;
assert.equal(coarse.supportPieces,2); assert.ok(fine.supportPieces>=3);
assert.equal(fine.velocityErrorAt(p),0); assert.equal(fine.velocityErrorAt([0,8,0]),null);
const loose=law.project(h,{speedTolerance:1,velocityProbes:[{point:p,tolerance:1}]});
assert.equal(loose.supportPieces,2);
const actual=Math.abs(fine.responses.get('fluid').velocityAt(p)[0]-coarse.responses.get('fluid').velocityAt(p)[0]);
assert.ok(actual<=loose.probeRefinementBounds[0].bound);
const remote=r=>r.responses.get('fluid').velocityAt(far)[0];
assert.ok(Math.abs(remote(fine))<Math.abs(remote(coarse))/100);
const atRest={...setup,solids:[{...setup.solids[0],velocity:[0,0,0]}]};
const imposed=compileVolumeLaw(atRest).project(h,{...options,motions:new Map([['drive',{velocity:[1,0,0]}]])});
assert.equal(imposed.supportPieces,fine.supportPieces); close(imposed.responses.get('fluid').velocityAt(p)[0],fine.responses.get('fluid').velocityAt(p)[0]);
const rotated=v=>[v[1],v[2],v[0]], turn=o=>({...o,parts:o.parts.map(b=>({...b,vertices:b.vertices.map(rotated)})),
  ...(o.velocity ? {velocity:rotated(o.velocity)} : {})});
const turned=compileVolumeLaw({...setup,water:[turn({id:'fluid',parts:[box(0,1.5),box(1.5,4)]})],solids:setup.solids.map(turn)})
  .project(h,{...options,velocityProbes:[{point:rotated(p),tolerance:.0001}]});
assert.equal(turned.supportPieces,fine.supportPieces);
rotated(fine.responses.get('fluid').velocityAt(p)).forEach((x,i)=>close(x,turned.responses.get('fluid').velocityAt(rotated(p))[i]));

// At time zero only the prescribed translation supplies horizontal pair
// work. Integrate r_x² over disk sections with the true lateral overlap of
// two squares of side two. A horizontal variation times any function of y
// has zero divergence and does no normal contact work on this interface.
function diskMoment(s) { return Math.PI*s**4-8*s**5/5+s**6/6; }
function diskIntegral(lower,weight) {
  const n=1024,strength=15/(4*Math.PI*relaxationTime*radius**5);
  let sum=0;
  for(let i=0;i<=n;i++) {
    const d=lower+(radius-lower)*i/n,s=Math.sqrt(Math.max(0,radius**2-d*d));
    sum+=(i===0 || i===n ? 1 : i%2 ? 4 : 2)*weight(d)*diskMoment(s);
  }
  return strength*sum*(radius-lower)/(3*n);
}
const expected=[diskIntegral(0,d=>d),diskIntegral(0,d=>d*d/2)];
const edgeReference=diskIntegral(.49,()=>1/4);
// One pair of occupied boxes defines the entire force curve before any
// motion regions are requested. Evaluate the continuum virtual work per
// unit depth and compare against the independent disk-overlap formula.
function forceAt(model,y,normal=[0,1,0]) {
  const result=model.sectionPairForce([0,y,0],normal);
  assert.equal(result.status,'integrated',result.reason);
  return result.force;
}
let sectionRelative=0;
for(const y of [0,.07,.25,.49,radius-2**-18]) {
  const [x,lateral,z]=forceAt(law,y),reference=diskIntegral(y,()=>1);
  sectionRelative=Math.max(sectionRelative,Math.abs(x/reference-1));
  close(lateral,0); close(z,0);
}
assert.ok(sectionRelative<5e-10);
assert.deepEqual(forceAt(law,0,[0,-1,0]),[0,0,0]);
assert.deepEqual(forceAt(law,radius),[0,0,0]);
const spun=compileVolumeLaw({...setup,water:setup.water.map(turn),solids:setup.solids.map(turn)});
const spunForce=spun.sectionPairForce(rotated([0,.49,0]),rotated([0,1,0])).force;
rotated(forceAt(law,.49)).forEach((v,i)=>close(v,spunForce[i]));

// For an oblique section x+y+z=s of the unit simplex, a uniform point
// X on the section has E[Xx^k Xy^m]=s^(k+m) 2! k! m!/(2+k+m)!.
// A uniform source Y has E[Yx^k Yy^m]=3! k! m!/(3+k+m)!.
// With G=diag(1,-1,0), expand E[(Yx-Xx)^3-(Yx-Xx)(Yy-Xy)^2].
const unit={vertices:[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],faces:[[0,2,1],[0,1,3],[0,3,2],[1,2,3]]};
const simplexInput={...setup,radius:3,solids:[],water:[{id:'s',parts:[unit],gradient:[[1,0,0],[0,-1,0],[0,0,0]]}]};
const simplex=compileVolumeLaw(simplexInput);
let obliqueRelative=0;
for(const s of [.125,.53,.93]) {
  const q=simplex.sectionPairForce([s,0,0],[1,1,1]);
  assert.equal(q.status,'integrated',q.reason);
  const k=15/(4*Math.PI*relaxationTime*3**5),area=Math.sqrt(3)*s*s/2;
  const reference=k*area/6*((1-s)/30+s*s/24-s**3/15);
  obliqueRelative=Math.max(obliqueRelative,Math.abs(q.force[0]/reference-1));
  close(q.force[1],-reference,2e-17); close(q.force[2],0,2e-17);
}
assert.ok(obliqueRelative<3e-12);
assert.equal(compileVolumeLaw({...simplexInput,radius:.2}).sectionPairForce([.53,0,0],[1,1,1]).status,'unresolved');

// Integrating that same measurement through a solved affine water field
// must give its pair impulse, including water acting on water internally.
function sectionImpulse(projection,n) {
  const cuts=[0,radius,4-radius,4];
  let total=[0,0,0];
  for(let j=1;j<cuts.length;j++) for(let i=0;i<=n;i++) {
    const a=cuts[j-1],b=cuts[j],y=a+(b-a)*i/n;
    const force=forceAt(projection,y,y===4 ? [0,-1,0] : [0,1,0]);
    const w=(i===0 || i===n ? 1 : i%2 ? 4 : 2)*h*(b-a)/(3*n);
    total=total.map((v,k)=>v+w*force[k]);
  }
  return total;
}
const roughImpulse=sectionImpulse(coarse,32),sectional=sectionImpulse(coarse,128),impulse=coarse.responses.get('fluid').pairImpulse;
assert.ok(Math.abs(sectional[0]-impulse[0])<Math.abs(roughImpulse[0]-impulse[0])/100);
sectional.forEach((v,i)=>close(v,impulse[i],5e-11));

function weakMoments(dt) {
  const q=law.project(dt,{speedTolerance:1,velocityProbes:[{point:[0,.49,0],tolerance:0}]});
  assert.equal(q.status,'projected',q.reason);
  const fluid=q.responses.get('fluid'),bulk=fluid.regions.find(r=>r.center[1]>radius);
  const work=[0,0];
  for(const r of fluid.regions) if(r!==bulk) {
    const width=r.volume/4;
    work[0]+=r.mass*r.velocity[0]/dt;
    work[1]+=r.mass*(r.center[1]*r.velocity[0]+width**2*r.gradient[0][1]/12)/dt;
  }
  return {work,farRate:bulk.velocity[0]/dt,edgeRate:fluid.velocityAt([0,.49,0])[0]/dt};
}
const first=weakMoments(2**-17),next=weakMoments(2**-20);
for(let i=0;i<2;i++) {
  assert.ok(Math.abs(next.work[i]-expected[i])<Math.abs(first.work[i]-expected[i])/7);
  close(next.work[i],expected[i],1e-6);
}
assert.ok(Math.abs(next.farRate)<5e-9);
assert.ok(next.edgeRate>0); close(next.edgeRate,edgeReference,.015*edgeReference);

// On any affine region the extrema of the difference from the section
// mean occur at its ends or where the two slopes agree. The independent
// disk integral has increasing derivative. Include both traces at a cut.
function profileError(accelerationTolerance,subject=law) {
  const dt=2**-18;
  const q=subject.project(dt,{speedTolerance:dt*accelerationTolerance,maxSplits:0});
  assert.equal(q.status,'projected',q.reason);
  assert.equal(q.splits,0);
  const strength=15/(4*Math.PI*relaxationTime*radius**5);
  const derivative=y=>-strength/4*diskMoment(Math.sqrt(Math.max(0,(radius-y)*(radius+y))));
  let error=0,minimum=Infinity,cutoffOnset;
  for(const region of q.responses.get('fluid').regions) {
    const y=region.center[1];
    if(y>=radius) continue;
    const width=region.volume/4,slope=region.gradient[0][1]/dt;
    const lo=Math.max(0,y-width/2),hi=Math.min(radius,y+width/2);
    if(Math.abs(hi-radius)<1e-12) {
      // At onset each independent tangential affine variation measures the
      // mass projection of the direct load. Integrating its endpoint weight
      // (6t-2)/width through the disk integral gives (3t²-2t) below.
      cutoffOnset=diskIntegral(lo,d=>{
        const t=(d-lo)/(radius-lo);
        return (3*t*t-2*t)/4;
      });
    }
    const predicted=d=>(region.velocity[0]+region.gradient[0][1]*(d-y))/dt;
    minimum=Math.min(minimum,predicted(lo),predicted(hi));
    let a=lo,b=hi;
    for(let i=0;i<52;i++) {
      const mid=(a+b)/2;
      if(slope>derivative(mid)) a=mid; else b=mid;
    }
    for(const d of [lo,hi,(a+b)/2])
      error=Math.max(error,Math.abs(predicted(d)-diskIntegral(d,()=>1/4)));
  }
  return {accelerationTolerance,error,minimum,cutoffOnset,supports:q.supportPieces,limited:q.limitedProfiles,
    capIndicator:q.capProfileIndicator/dt};
}
const profiles=[.02,.004,.001].map(t=>profileError(t));
assert.ok(profiles[0].error<.02 && profiles[1].error<.004);
assert.ok(profiles[1].error<profiles[0].error);
assert.equal(profiles[1].limited,0);
assert.equal(profiles[2].limited,0); assert.ok(profiles[2].error<.001);
assert.ok(profiles.every(p=>p.minimum>=0 && Number.isFinite(p.cutoffOnset)));
const underBudget=profileError(.001,compileVolumeLaw({...setup,regionLimit:6}));
assert.ok(underBudget.limited>0 && underBudget.capIndicator>.001);

// The same source supplies the same initial section load even when the
// whole receiving amount is shallower than the interaction radius.
const shallowSetup={...setup,water:[{id:'fluid',parts:[box(0,.2)]}]};
const shallow=compileVolumeLaw(shallowSetup);
const thin=profileError(.001,shallow);
assert.ok(thin.supports>2 && thin.error<.001);
const quiet=shallow.project(2**-18,{speedTolerance:1});
assert.equal(quiet.supportPieces,2);

// Restart the carried field and stop the drive. A separate frozen-geometry
// composition measures the impulse delivered to a newly free rigid amount.
const clock=createVolumeMaterial(setup);
assert.equal(clock.advance(h,options).status,'advanced');
const restart=createVolumeMaterial(clock.snapshot());
const stop={speedTolerance:.001,motions:new Map([['drive',{velocity:[0,0,0]}]])};
for(const m of [clock,restart]) assert.equal(m.advance(h,stop).status,'advanced');
assert.deepEqual(clock.snapshot(),restart.snapshot()); close(clock.velocityAt(p)[0],h*diskIntegral(.25,()=>1/4),.0002);
let bottom=0;
const memory=regions.slice().sort((a,b)=>a.center[1]-b.center[1]).map(r=>{
  const top=bottom+r.volume/4,parts=[box(bottom,top)]; bottom=top;
  return {parts,velocityOrigin:r.center,velocity:r.velocity,gradient:r.gradient};
});
const receiver={id:'reader',parts:[box(-1,0)],free:true};
const read=water=>compileVolumeLaw({...setup,water,solids:[receiver]}).project(h,{speedTolerance:1}).responses.get('reader');
const warm=read([{id:'fluid',regions:memory}]),cold=read(setup.water);
assert.ok(warm.velocity[0]>.00005); close(warm.mass*warm.velocity[0],warm.pairImpulse[0]); close(cold.velocity[0],0);

const tetra={vertices:[[0,0,0],[1,0,0],[.2,1,0],[.1,.3,1]],faces:[[0,2,1],[0,1,3],[1,2,3],[2,0,3]]};
const skew=compileVolumeLaw({...setup,radius:.8,water:[{id:'fluid',parts:[tetra],gradient:[[1,0,0],[0,-1,0],[0,0,0]]}],solids:[]});
const corner=tetra.vertices[0],unrefined=skew.project(.02,{speedTolerance:5,maxSplits:0});
const before=unrefined.velocityErrorAt(corner),tolerance=.97*before;
close(before,4*unrefined.speedRmsBound); // Affine point evaluation on a simplex.
const demand={speedTolerance:5,velocityProbes:[{point:corner,tolerance}]};
assert.equal(skew.project(.02,{...demand,maxSplits:0}).status,'unresolved');
const refined=skew.project(.02,{...demand,maxSplits:16});
assert.equal(refined.status,'projected'); assert.ok(refined.splits>0 && refined.velocityErrorAt(corner)<=tolerance);
console.log({sectionRelative,obliqueRelative,sectional,impulse,profiles,underBudget,thin,expected,computed:next.work,farRate:next.farRate,edgeRate:next.edgeRate,edgeReference,
  coarseFar:remote(coarse),layeredFar:remote(fine),laterReaderSpeed:warm.velocity[0],cornerBound:[before,refined.velocityErrorAt(corner)]});
