// Algebraic identities for the trial space and its persisted coordinates.
import assert from 'node:assert/strict';
import { compileVolumeLaw, createVolumeMaterial } from '../src/water/volume-law.js';

function slab(left,right,bottom,top) {
  return {vertices:[[left,bottom,0],[right,bottom,0],[right,top,0],[left,top,0],
    [left,bottom,1],[right,bottom,1],[right,top,1],[left,top,1]],
    faces:[[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]]};
}

const wet=slab(-2,2,0,1), dry=slab(-.5,.5,-1,0);
function material(parts=[wet],support=[dry]) {
  return {water:[{id:'water',parts,velocity:[0,-1,0]}],solids:support.length ? [{id:'solid',parts:support}] : [],
    gravity:[0,0,0],density:1,relaxationTime:Infinity,radius:.45};
}
const close=(x,y,eps=5e-13)=>assert.ok(Math.abs(x-y)<=eps,`${x} versus ${y}`);
const probe=x=>[x,.5,.5];

const inputs=[material(),material([slab(-2,-.25,0,1),slab(-.25,2,0,1)],[slab(-.5,-.1,-1,0),slab(-.1,.5,-1,0)])];
for(const input of inputs) {
  const q=compileVolumeLaw(input).project(.01), r=q.responses.get('water');
  assert.equal(r.regions.length,3);
  close(r.volume,4);
  close(r.velocityAt(probe(0))[1],-175/279);
  for(const sign of [-1,1]) {
    const v=r.velocityAt(probe(sign*1.5));
    close(v[0],sign*2/279); close(v[1],-1); close(v[2],0);
  }
  close(r.normalImpulse[1],104/279);
  close(q.responses.get('solid').normalImpulse[1],-104/279);
}

const rest=compileVolumeLaw(inputs[0]).project(.01,{motions:new Map([['water',{velocity:[0,0,0]}]])});
assert.equal(rest.responses.get('water').regions,undefined);
assert.equal(rest.refinementBounds.get('water'),0);

const separated=material([slab(-2,-1,0,1),slab(-.5,.5,0,1)]);
const two=compileVolumeLaw(separated).project(.01).responses.get('water');
close(two.volume,2); close(two.velocityAt(probe(-1.5))[1],-1);
close(two.velocityAt(probe(0))[1],-2/3);
assert.equal(two.velocityAt(probe(-.75)),null);

// A retained affine field is stated at its own mass centroid. Splitting a
// disconnected support, or overriding its motion, must translate that origin.
const affine=material([slab(-2,-1,0,1),slab(1,2,0,1)]);
affine.solids=[];
affine.water[0].gradient=[[0,0,0],[2,0,0],[0,0,0]];
const law=compileVolumeLaw(affine);
for(const x of [-1.7,1.8]) close(law.velocityAt(probe(x))[1],2*x-1);
const override=law.project(.01,{motions:new Map([['water',{angularVelocity:[0,0,2]}]])});
for(const x of [-1.7,1.8]) close(override.responses.get('water').velocityAt(probe(x))[1],2*x);

const input={...material(),relaxationTime:.3}, clock=createVolumeMaterial(input);
const initial=compileVolumeLaw(input).project(.01);
close(initial.responses.get('water').pairImpulse[1]+initial.responses.get('solid').pairImpulse[1],0);
assert.ok(initial.ownerSpeedRmsBounds.get('water')<.01);
assert.equal(clock.advance(1/256).status,'advanced');
const saved=clock.snapshot(), reloaded=createVolumeMaterial(saved);
const second=clock.advance(1/256);
assert.equal(second.status,'advanced');
assert.equal(reloaded.advance(1/256).status,'advanced');
assert.deepEqual(reloaded.snapshot(),clock.snapshot());
assert.equal(clock.snapshot().water[0].regions.length,3);
const certified=compileVolumeLaw(saved).project(1/256);
const refinementBound=certified.refinementBounds.get('water');
assert.ok(refinementBound<.01);
assert.equal(certified.responses.get('water').regions.length,3);
for(const x of [-1.5,0,1.5]) assert.deepEqual(clock.velocityAt(probe(x)),reloaded.velocityAt(probe(x)));
console.log({normalImpulse:104/279,centralSpeed:-175/279,wingSpeed:-1,
  firstSupportBound:initial.ownerSpeedRmsBounds.get('water'),nextRefinementBound:refinementBound,restoredTime:clock.time});

// Keep the convex parts fixed and change only the names attached to them.
const pieces=[slab(-2,-.25,0,1),slab(-.25,2,0,1)];
const tagged={...material(pieces),water:pieces.map((p,id)=>({id,parts:[p],velocity:[0,-1,0]}))};
close(compileVolumeLaw(tagged).project(.01).responses.get('solid').normalImpulse[1],-104/279);
const labels={...tagged,relaxationTime:.3};
const oneName=createVolumeMaterial({...material(pieces),relaxationTime:.3});
const manyNames=createVolumeMaterial(labels), reversed=createVolumeMaterial({...labels,water:labels.water.slice().reverse()});
for(const clock of [oneName,manyNames,reversed]) assert.equal(clock.advance(1/256).status,'advanced');
const restart=createVolumeMaterial(manyNames.snapshot());
for(const clock of [oneName,manyNames,reversed,restart]) assert.equal(clock.advance(1/256).status,'advanced');
assert.deepEqual(manyNames.snapshot(),restart.snapshot());
for(const [id,expected] of [[0,1.75],[1,2.25]]) close(compileVolumeLaw(manyNames.snapshot()).volumes.get(id),expected);
let labelError=0;
for(const x of [-1.5,0,1.5]) {
  const v=manyNames.velocityAt(probe(x));
  assert.deepEqual(reversed.velocityAt(probe(x)),v);
  labelError=Math.max(labelError,...oneName.velocityAt(probe(x)).map((w,i)=>Math.abs(w-v[i])));
}
close(labelError,0);

// A label-specific imposed velocity changes the material state. The solver
// must release the shared field before it applies that initial condition.
const cubes=[slab(-1,0,0,1),slab(0,1,0,1)];
const touching={...material(),solids:[],water:cubes.map((p,id)=>({id,parts:[p]}))};
const forced=compileVolumeLaw(touching).project(.01,{motions:new Map([[0,{velocity:[-1,0,0]}]])});
close(forced.responses.get(0).velocity[0],-1); close(forced.responses.get(1).velocity[0],0);

// Independent tensor Gauss integration of the central force and its moment
// on half of one affine region. All pairs lie inside the sphere.
const gradient=[[1,.3,0],[0,-.25,.2],[.1,0,-.75]];
const rates={...touching,relaxationTime:.25,radius:4,water:cubes.map((p,id)=>({id,parts:[p],
  gradient,velocityOrigin:[0,0,0],velocity:[0,0,0]}))};
const dt=.1, impulse=compileVolumeLaw(rates).project(dt), left=impulse.responses.get(0),right=impulse.responses.get(1);
const nodes=[-Math.sqrt(3/5),0,Math.sqrt(3/5)], weights=[5/18,4/9,5/18];
function cubeNodes(x) {
  return nodes.flatMap((a,i)=>nodes.flatMap((b,j)=>nodes.map((c,k)=>({
    p:[x+a/2,.5+b/2,.5+c/2],w:weights[i]*weights[j]*weights[k]}))));
}
const F=[0,0,0],T=[0,0,0], strength=dt*15/(4*Math.PI*rates.relaxationTime*rates.radius**5);
for(const a of cubeNodes(-.5)) for(const b of cubeNodes(.5)) {
  const r=b.p.map((v,i)=>v-a.p[i]), d=a.p.map((v,i)=>v-left.center[i]);
  const ext=r.reduce((s,v,i)=>s+v*left.gradient[i].reduce((t,w,j)=>t+w*r[j],0),0);
  const f=r.map(v=>v*strength*ext*a.w*b.w);
  for(let i=0;i<3;i++) {
    const j=(i+1)%3,k=(i+2)%3;
    F[i]+=f[i]; T[i]+=d[j]*f[k]-d[k]*f[j];
  }
}
for(let i=0;i<3;i++) {
  close(left.pairImpulse[i],F[i],1e-16); close(left.pairAngularImpulse[i],T[i],1e-16);
  close(right.pairImpulse[i],-F[i],1e-16);
  close(left.fieldImpulse[i]+right.fieldImpulse[i],0);
}
console.log({labelError,pairForceIntegralError:Math.max(...F.map((v,i)=>Math.abs(v-left.pairImpulse[i]))),
  pairTorqueIntegralError:Math.max(...T.map((v,i)=>Math.abs(v-left.pairAngularImpulse[i])))});

const rigid={...rates,water:cubes.map((p,id)=>({id,parts:[p],velocity:[1,-2,0],velocityOrigin:[0,0,0],angularVelocity:[0,0,2]}))};
const uniform=compileVolumeLaw(rigid).project(.1);
assert.equal(uniform.inertial,true);
assert.equal(uniform.fullBlocks+uniform.radialBlocks+uniform.fiberIntegrals,0);
for(const id of [0,1]) close(uniform.responses.get(id).velocity[1],id===0 ? -3 : -1);
const still={...material(),relaxationTime:.3};
still.water[0].velocity=[0,0,0];
const resting=createVolumeMaterial(still), before=resting.snapshot();
const rested=resting.advance(32);
assert.equal(rested.events.length,1);
assert.equal(rested.events[0].projection.inertial,true);
assert.equal(resting.time,32);
assert.deepEqual(resting.snapshot().water,before.water);
assert.deepEqual(resting.snapshot().solids,before.solids);

// In a common accelerating frame, one interval and its two halves have
// the same center. A transient crossing must be found even if both endpoint
// poses are clear.
const packet={...material([slab(0,1,1,2)],[]),gravity:[0,-2,0]};
packet.water[0].velocity=[.25,0,0];
const whole=createVolumeMaterial(packet), halves=createVolumeMaterial(packet);
assert.equal(whole.advance(.75).status,'advanced');
for(let k=0;k<2;k++) assert.equal(halves.advance(.375).status,'advanced');
const finalVertices=whole.snapshot().water[0].parts[0].vertices;
for(const [i,p] of finalVertices.entries()) {
  const v=packet.water[0].parts[0].vertices[i];
  close(p[0],v[0]+.25*.75); close(p[1],v[1]-.75**2);
  for(let j=0;j<3;j++) close(p[j],halves.snapshot().water[0].parts[0].vertices[i][j]);
}
const turning=material([slab(0,1,0,1)],[slab(0,1,1.125,1.375)]);
turning.water[0].velocity=[0,1,0];
const crossing=compileVolumeLaw(turning).step(1,{acceleration:[0,-2,0]});
assert.equal(crossing.status,'unresolved');
close(crossing.suggestedSeconds,(1-Math.sqrt(.5))/2);
const coupled={...material([slab(0,1,0,1)],[slab(1,2,0,1)]),relaxationTime:.3};
coupled.water[0].velocity=[.25,0,0]; coupled.solids[0].free=true;
const frame=compileVolumeLaw(coupled), h=1/256, gravity=[.25,-2,.5];
const baseline=frame.step(h), falling=frame.step(h,{acceleration:gravity});
assert.equal(baseline.status,'carried'); assert.equal(falling.status,'carried');
for(const key of ['water','solids']) {
  const a=baseline[key][0],b=falling[key][0];
  for(const [i,p] of a.parts[0].vertices.entries()) for(let j=0;j<3;j++)
    close(b.parts[0].vertices[i][j]-p[j],.5*h*h*gravity[j]);
  for(let j=0;j<3;j++) close(b.velocity[j]-a.velocity[j],h*gravity[j]);
}
console.log({returnedToStartingHeightContact:crossing.suggestedSeconds,freeTranslation:finalVertices[0]});

// Exterior geometry selects the motion support. Extra convex seams and a
// changed source name cannot change the occupied-path decision at a recess.
const seamCases=[material([wet]),material(pieces),tagged];
const compared=seamCases.map(input=>createVolumeMaterial({...input,relaxationTime:.3}));
let seamError=0;
for(let k=0;k<2;k++) {
  const projections=compared.map(m=>{
    const step=m.advance(1/256); assert.equal(step.status,'advanced'); return step.events[0].projection;
  });
  assert.equal(projections[0].supportPieces,4);
  for(const p of projections) {
    assert.equal(p.supportPieces,projections[0].supportPieces);
    assert.equal(p.partialBlocks,projections[0].partialBlocks);
    assert.equal(p.radialBlocks,projections[0].radialBlocks);
    assert.equal(p.unresolvedPartitionPieces,0);
  }
  for(const x of [-1.5,0,1.5]) {
    const v=compared[0].velocityAt(probe(x));
    for(const m of compared.slice(1)) for(const [i,u] of m.velocityAt(probe(x)).entries())
      seamError=Math.max(seamError,Math.abs(u-v[i]));
  }
}
close(seamError,0);

const elbow=[
  [slab(0,2,0,1),slab(0,1,1,2)],
  [slab(0,1,0,2),slab(1,2,0,1)],
  [slab(0,1,0,1),slab(0,1,1,2),slab(1,2,0,1)]
];
const elbowResults=elbow.map(parts=>{
  const data=material(parts,[]);
  data.water[0].gradient=[[1,.5,0],[0,-1,0],[0,0,0]];
  data.relaxationTime=.3;
  const law=compileVolumeLaw(data),q=law.project(.005);
  assert.equal(q.status,'projected'); assert.equal(q.supportPieces,2);
  assert.equal(q.unresolvedPartitionPieces,0);
  assert.equal(law.velocityAt([1.5,1.5,.5]),null);
  return q.responses.get('water').gradient.flat();
});
const elbowError=Math.max(...elbowResults.flatMap(g=>g.map((x,i)=>Math.abs(x-elbowResults[0][i]))));
close(elbowError,0);
const ring=material([slab(0,1,0,3),slab(2,3,0,3),slab(1,2,0,1),slab(1,2,2,3)],[]);
const hollow=compileVolumeLaw(ring);
close(hollow.volumes.get('water'),8); assert.equal(hollow.velocityAt([1.5,1.5,.5]),null);
const hollowProjection=hollow.project(.01);
assert.equal(hollowProjection.unresolvedPartitionPieces,0);
console.log({seamError,elbowError,hollowSupports:hollowProjection.supportPieces});

// Six oblique tetrahedra tile the same slab. Resolving the force by source
// can be harder than the bulk motion, including when every tetra has an ID.
const corners=Array.from({length:8},(_,i)=>[i&1 ? 2 : -2,(i>>1)&1,(i>>2)&1]);
const tetrahedra=[];
for(let i=0;i<3;i++) for(let j=0;j<3;j++) if(i!==j)
  tetrahedra.push({vertices:[0,1<<i,(1<<i)|(1<<j),7].map(k=>corners[k]),faces:[[0,2,1],[0,1,3],[1,2,3],[2,0,3]]});
const namedTetrahedra={...material(),water:tetrahedra.map((p,id)=>({id,parts:[p],velocity:[0,-1,0]}))};
const oblique=[input,{...material(tetrahedra),relaxationTime:.3},{...namedTetrahedra,relaxationTime:.3}]
  .map(data=>compileVolumeLaw(data).project(.01));
for(const p of oblique) {
  assert.equal(p.status,'projected',p.reason);
  for(const key of ['supportPieces','partialBlocks','radialBlocks','splits']) assert.equal(p[key],oblique[0][key]);
  const body=p.responses.get('solid'),ref=oblique[0].responses.get('solid');
  for(const key of ['pairImpulse','normalImpulse','pairAngularImpulse','normalAngularImpulse'])
    body[key].forEach((v,i)=>close(v,ref[key][i]));
}
assert.equal(oblique[1].boundedSourceBlocks,0);
const mixed=oblique[2],portions=[...mixed.responses].filter(([id])=>id!=='solid').map(([,r])=>r);
assert.ok(mixed.boundedSourceBlocks>0);
for(const r of portions) {
  assert.ok(r.pairImpulseErrorBound>0 && Number.isFinite(r.pairAngularImpulseErrorBound));
  close(r.volume,2/3);
}
function wrenchAboutOrigin(r) {
  const c=r.center,f=r.pairImpulse,t=r.pairAngularImpulse;
  return [...f,...t.map((v,i)=>v+c[(i+1)%3]*f[(i+2)%3]-c[(i+2)%3]*f[(i+1)%3])];
}
const totalWrench=[...mixed.responses.values()].map(wrenchAboutOrigin).reduce((a,b)=>a.map((v,i)=>v+b[i]));
totalWrench.forEach(v=>close(v,0));
console.log({obliqueReaction:mixed.responses.get('solid').normalImpulse[1],boundedSourceBlocks:mixed.boundedSourceBlocks,
  largestSourceImpulseBound:Math.max(...portions.map(r=>r.pairImpulseErrorBound))});
