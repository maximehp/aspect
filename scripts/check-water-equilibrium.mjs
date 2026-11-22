// Manufactured stationary equations on an oblique tetrahedron.
import assert from 'node:assert/strict';
import { compileVolumeLaw, createVolumeMaterial } from '../src/water/volume-law.js';
import { boundary, cross, length, place, plus, scale, sub } from '../src/water/geometry.js';

const tetra=vertices=>({vertices,faces:[[0,2,1],[0,1,3],[1,2,3],[2,0,3]]});
const mesh=tetra([[0,0,0],[-1,1,-1],[1,1,-1],[0,1,1]]), outer=place(boundary(mesh));
const walls=outer.hull.filter(f=>f.points.some(p=>p[1]===0)).map((f,i)=>{
  const c=scale(f.points.reduce((s,p)=>plus(s,p),[0,0,0]),1/3);
  return {id:'wall'+i,parts:[tetra([...f.points,plus(c,f.normal,.25)])]};
});
const gravity=[0,-3,0], h=.25,options={acceleration:gravity};
const setup={water:[{id:'fluid',parts:[mesh]}],solids:walls,density:1,radius:.4,relaxationTime:.3,gravity};
const close=(x,y)=>assert.ok(Math.abs(x-y)<2e-13,`${x} versus ${y}`);
const simple=compileVolumeLaw(setup).project(h,options);
assert.equal(simple.equilibrium,true);
assert.equal(simple.fullBlocks+simple.radialBlocks+simple.fiberIntegrals,0);
close(simple.responses.get('fluid').normalImpulse[1],.5);
for(const f of outer.hull.filter(f=>f.points.some(p=>p[1]===0)).entries()) {
  const [i,{points,normal}]=f, r=simple.responses.get('wall'+i);
  const area=length(cross(sub(points[1],points[0]),sub(points[2],points[0])))/2;
  const force=scale(normal,h*area);
  const center=points.reduce((s,p)=>plus(s,p,p[1]===0 ? .5 : .25),[0,0,0]);
  const torque=cross(sub(center,r.center),force);
  force.forEach((v,j)=>{ close(r.normalImpulse[j],v); close(r.normalAngularImpulse[j],torque[j]); });
}
const clock=createVolumeMaterial(setup);
const carried=clock.advance(32);
assert.equal(carried.status,'advanced'); assert.equal(carried.events.length,1);
assert.equal(carried.events[0].projection.equilibrium,true);
assert.deepEqual(clock.snapshot().water,setup.water);

const inside=p=>plus(outer.middle,sub(p,outer.middle),.5);
const shell=outer.hull.map(f=>({vertices:[...f.points,...f.points.map(inside)],
  faces:[[0,1,2],[3,5,4],[0,3,4,1],[1,4,5,2],[2,5,3,0]]}));
const core={id:'body',parts:[tetra(outer.vertices.map(inside))],free:true};
const filled={...setup,water:[{id:'fluid',parts:shell}],solids:[...walls,core]};
const neutral=compileVolumeLaw(filled).project(h,options);
assert.equal(neutral.equilibrium,true); assert.equal(neutral.unresolvedPartitionPieces,0);
close(neutral.responses.get('body').normalImpulse[1],1/16);
neutral.responses.get('body').normalAngularImpulse.forEach(v=>close(v,0));
const v=[.25,-.1,.5], translated={...filled,water:filled.water.map(o=>({...o,velocity:v})),solids:filled.solids.map(o=>({...o,velocity:v}))};
const moving=compileVolumeLaw(translated).step(h,options);
assert.equal(moving.status,'carried'); assert.equal(moving.projection.equilibrium,true);
for(const [i,p] of moving.water[0].parts[0].vertices.entries()) {
  const q=filled.water[0].parts[0].vertices[i];
  for(let j=0;j<3;j++) close(p[j],q[j]+h*v[j]);
}

const verticalSpeeds=[];
for(const density of [.8,1.2]) {
  const changed={...filled,relaxationTime:Infinity,solids:[...walls,{...core,density}]};
  const q=compileVolumeLaw(changed).project(h,options);
  assert.equal(q.status,'projected',q.reason); assert.ok(!q.equilibrium);
  const vy=q.responses.get('body').velocity[1];
  assert.ok(vy*(1-density)>0); verticalSpeeds.push(vy);
}
const open=compileVolumeLaw({...setup,relaxationTime:Infinity,solids:walls.slice(1)}).project(h,options);
assert.ok(!open.equilibrium); assert.ok(open.responses.get('fluid').velocity[1]<0);
console.log({waterImpulse:simple.responses.get('fluid').normalImpulse[1],coreImpulse:neutral.responses.get('body').normalImpulse[1],
  neutralRmsResidual:neutral.speedRmsBound,verticalSpeeds});

// A half-immersed rigid box of half the surrounding density has a support
// force equal to its weight. Only its submerged faces enter the dual sum.
function brick(x,X,y,Y,z,Z) {
  return {vertices:[[x,y,z],[X,y,z],[X,Y,z],[x,Y,z],[x,y,Z],[X,y,Z],[X,Y,Z],[x,Y,Z]],
    faces:[[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]]};
}
const rim=[brick(-2,2,-.25,0,-2,2),brick(-2.25,-2,0,1,-2,2),brick(2,2.25,0,1,-2,2),
  brick(-2,2,0,1,-2.25,-2),brick(-2,2,0,1,2,2.25)];
const occupied=[brick(-2,2,0,.5,-2,2),brick(-2,-.5,.5,1,-2,2),brick(.5,2,.5,1,-2,2),
  brick(-.5,.5,.5,1,-2,-.5),brick(-.5,.5,.5,1,.5,2)];
const partial={...setup,water:[{id:'fluid',parts:occupied}],solids:[{id:'support',parts:rim},
  {id:'partial',free:true,density:.5,parts:[brick(-.5,.5,.5,1.5,-.5,.5)]}]};
const balance=compileVolumeLaw(partial).project(h,options),supported=balance.responses.get('partial');
assert.equal(balance.equilibrium,true);
close(supported.normalImpulse[1],.375); supported.normalAngularImpulse.forEach(v=>close(v,0));
console.log({partialImmersionImpulse:supported.normalImpulse[1],partialImmersionResidual:balance.speedRmsBound});

// A zero-area trace imposes the same unilateral inequality. The equal
// opposite impulses act at the same point and vanish on separation.
const tip=tetra([[0,0,0],[-1,1,-1],[1,1,-1],[0,1,2]]);
const plane=tetra([[-3,0,-3],[3,0,-3],[0,0,6],[0,-1,0]]);
const upperEdge=tetra([[-1,0,0],[1,0,0],[0,1,-1],[0,1,1]]);
const lowerEdge=tetra([[0,0,-1],[0,0,1],[-1,-1,0],[1,-1,0]]);
const span=1/256,firstImpulses=[];
for(const [water,solid,count,impulse] of [[tip,plane,1,1/6],[upperEdge,plane,2,4/21],[upperEdge,lowerEdge,1,4/21]]) {
  for(const g of [0,-2]) {
    const acceleration=[0,g,0],speed=g ? 0 : -1;
    const data={...setup,gravity:acceleration,water:[{id:'water',parts:[water],velocity:[0,speed,0]}],
      solids:[{id:'solid',parts:[solid]}],relaxationTime:Infinity};
    const q=compileVolumeLaw(data).project(span,{acceleration});
    assert.equal(q.status,'projected'); assert.equal(q.contacts.length,count);
    const fluid=q.responses.get('water'),support=q.responses.get('solid');
    close(fluid.normalImpulse[1],-(speed+span*g)*impulse);
    for(const c of q.contacts) close(fluid.velocityAt(c.point)[1],0);
    for(let i=0;i<3;i++) close(fluid.normalImpulse[i],-support.normalImpulse[i]);
    const totalTorque=[fluid,support].map(r=>plus(r.normalAngularImpulse,cross(r.center,r.normalImpulse)));
    plus(...totalTorque).forEach(v=>close(v,0));
    const m=createVolumeMaterial(data);
    const one=m.advance(span); assert.equal(one.status,'advanced',one.reason); assert.equal(one.events.length,1);
    const restarted=createVolumeMaterial(m.snapshot());
    for(const material of [m,restarted]) assert.equal(material.advance(span).status,'advanced');
    assert.deepEqual(m.snapshot(),restarted.snapshot());
    if(!g) firstImpulses.push(fluid.normalImpulse[1]);
  }
}
const separating={...setup,gravity:[0,-2,0],water:[{id:'water',parts:[tip],velocity:[0,1,0]}],solids:[{id:'solid',parts:[plane]}]};
const liftOff=createVolumeMaterial(separating),apart=liftOff.advance(span);
assert.equal(apart.status,'advanced'); assert.equal(apart.events[0].projection.contacts.length,0);
close(liftOff.snapshot().water[0].parts[0].vertices[0][1],span-span**2);
console.log({featureNormalImpulses:firstImpulses,releaseHeight:span-span**2});
