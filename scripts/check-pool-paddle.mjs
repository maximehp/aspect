import assert from 'node:assert/strict';
import { performance } from 'node:perf_hooks';
import { createPaddlePool } from '../src/fluid/paddle-pool.js';
import { pool,strokePhases,surfaceModes } from '../water-study/pool-stroke.js';

const half=pool.span/2;
// Independent shortest distance to the finite prism, including both end caps.
// The acceptance test reads world trajectories. It never calls the solver mask.
function distance([x,y,z]){
  let inSection=false,nearest=Infinity;
  pool.outline.forEach(([a,b],i)=>{
    const [c,d]=pool.outline[(i+1)%pool.outline.length], dx=c-a,dy=d-b;
    const t=Math.max(0,Math.min(1,((x-a)*dx+(y-b)*dy)/(dx*dx+dy*dy)));
    nearest=Math.min(nearest,Math.hypot(x-a-t*dx,y-b-t*dy));
    if((b>y)!==(d>y) && x<a+(y-b)*dx/dy)inSection=!inSection;
  });
  const xy=inSection?-nearest:nearest, cap=Math.abs(z)-half;
  return Math.hypot(Math.max(0,xy),Math.max(0,cap))+Math.min(0,Math.max(xy,cap));
}
function bladeCoords(s,[x,y,z]){
  const [bx,by,angle]=s.q.slice(-3), c=Math.cos(angle),v=Math.sin(angle);
  const dx=x-pool.origin[0]-bx,dy=y-pool.origin[1]-by;
  return [c*dx+v*dy,-v*dx+c*dy,z-pool.origin[2]];
}
function labels(){
  const points=[];
  pool.outline.forEach(([a,b],i)=>{
    const [c,d]=pool.outline[(i+1)%pool.outline.length];
    for(const t of [.002,.11,.23,.47,.78,.96,.998])for(const z of [-half+0.001,-0.13,0.07,half-0.001]){
      points.push([a+(c-a)*t,b+(d-b)*t,z]);
    }
    points.push([a,b,half],[a,b,-half]);
  });
  for(let i=0;i<11;i++)for(let j=0;j<11;j++){
    const x=-0.56+0.11*i,y=-0.43+0.086*j;
    if(distance([x,y,0]) < -0.001)points.push([x,y,-half],[x,y,half]);
  }
  return points;
}
const add=(point,v,h)=>point.map((x,i)=>x+h*v[i]);
function trial(model,dt,trace,quiet=false){
  const m=model.modes.length;
  let s=model.initial(), gap=0,slide=0,peak=0,peakAngle=0,peakLift=0, stepMs=0,frames=0;
  let work=0,maxWorkError=0,stopped,held,heldImpulse,releaseImpulse,virtualWorkError=0;
  // A separate load readout uses only finite differences of fluid energy,
  // plus time quadrature. No stepper forces or accelerations enter this readout.
  function energySlope(state,key) {
    const epsilon=1e-5, plus=state[key].slice(),minus=state[key].slice();
    plus[m]+=epsilon;minus[m]-=epsilon;
    return (model.energy({...state,[key]:plus}).fluid-model.energy({...state,[key]:minus}).fluid)/(2*epsilon);
  }
  const labels0=trace?labels():[],points=labels0.map(p=>p.map((x,i)=>x+pool.origin[i]));
  const stats=model.stats();
  for(const [phase,{duration,drive}] of strokePhases(quiet).entries()){
    const count=Math.ceil(duration/dt), h=duration/count, before=s;
    let shapeIntegral=0;
    for(let j=0;j<count;j++){
      const clock=performance.now(),next=model.step(s,h,drive);
      stepMs+=performance.now()-clock;frames++;
      if(phase>=4 && trace)shapeIntegral+=h*(energySlope(s,'q')+energySlope(next,'q'))/2;
      if(trace){
        const mid=model.step(s,h/2,drive);
        const at0=model.velocityReader(s),atMid=model.velocityReader(mid),at1=model.velocityReader(next);
        for(const [i,p] of points.entries()){
          const a=at0(p),b=atMid(add(p,a,h/2)),c=atMid(add(p,b,h/2)),d=at1(add(p,c,h));
          points[i]=p.map((x,k)=>x+h*(a[k]+2*b[k]+2*c[k]+d[k])/6);
          const local=bladeCoords(next,points[i]);
          gap=Math.max(gap,Math.abs(distance(local)));
          slide=Math.max(slide,Math.hypot(...local.map((x,k)=>x-labels0[i][k])));
        }
      }
      // Independent power balance: actuator impulse = dry momentum change minus measured fluid impulse.
      if(drive)for(let k=0;k<3;k++){
        const dry=k===2?pool.inertia:pool.bodyMass;
        work+=(dry*(next.v[m+k]-s.v[m+k])-(next.impulse[k]-s.impulse[k]))*(next.v[m+k]+s.v[m+k])/2;
      }
      peak=Math.max(peak,next.q[m]);peakLift=Math.max(peakLift,next.q[m+1]);peakAngle=Math.max(peakAngle,next.q[m+2]);
      maxWorkError=Math.max(maxWorkError,Math.abs(work-model.energy(next).total));
      s=next;
    }
    if(phase===3)stopped=s;
    if(phase===4){held=s;heldImpulse=s.impulse[0]-before.impulse[0];}
    if(phase===5)releaseImpulse=s.impulse[0]-before.impulse[0];
    if(phase>=4 && trace){
      const fromEnergy=shapeIntegral-(energySlope(s,'v')-energySlope(before,'v'));
      virtualWorkError=Math.max(virtualWorkError,Math.abs(fromEnergy-(s.impulse[0]-before.impulse[0])));
    }
  }
  assert.deepEqual(model.stats(),stats);
  const fluidAtStop=model.energy(stopped).fluid,fluidAtRelease=model.energy(held).fluid;
  assert.ok(Math.hypot(...stopped.v.slice(-3),...stopped.q.slice(-3),...held.v.slice(-3),...held.q.slice(-3))<1e-11);
  assert.ok(Math.abs(releaseImpulse-pool.bodyMass*(s.v[m]-held.v[m]))<1e-9);
  return {frames,points:points.length,peak,peakLift,peakAngle,gapMm:gap*1000,slipMm:slide*1000,
    fluidAtStop,fluidAtRelease,heldImpulse,releaseImpulse,freeHorizontalSpeed:s.v[m],
    freeEnergyDrift:Math.abs(model.energy(s).total-model.energy(held).total),maxWorkError,virtualWorkError,meanStepMs:stepMs/frames};
}
const start=performance.now(),model=createPaddlePool(pool),setupMs=performance.now()-start;
console.log('Pool',pool.length,pool.width,pool.depth,'m',model.stats(),{setupMs});
const normal=trial(model,1/60,true), fine=trial(model,1/120,true), empty=trial(model,1/60,false,true);
console.log('60 Hz',normal,'120 Hz',fine,'quiet',empty.releaseImpulse);
const refined=trial(createPaddlePool(pool,0.06),1/120,false);
const moreWaves=trial(createPaddlePool({...pool,waveNumbers:surfaceModes(3.5)}),1/120,false);
console.log('Finer quadrature impulse',refined.releaseImpulse,'68-mode impulse',moreWaves.releaseImpulse);
for(const r of [normal,fine]){
  assert.ok(Math.abs(r.peak-0.1)<1e-11 && Math.abs(r.peakAngle-0.0475)<1e-11);
  assert.ok(r.gapMm<1 && r.slipMm>5);
  assert.ok(r.heldImpulse>0.1 && r.releaseImpulse< -0.1 && r.fluidAtRelease>0.01);
  assert.ok(r.freeEnergyDrift<1e-5);
  assert.ok(r.maxWorkError<0.02);
  assert.ok(r.virtualWorkError<0.002);
}
assert.equal(empty.releaseImpulse,0);
assert.equal(empty.fluidAtRelease,0);
assert.ok(Math.abs(refined.releaseImpulse/fine.releaseImpulse-1)<0.02);
assert.ok(moreWaves.releaseImpulse < -0.1);

// Check the Eulerian field independently of boundary-label integration.
const driven=model.step(model.initial(),0.08,strokePhases()[0].drive);
const velocity=model.velocityReader(driven), eps=1e-5;
let peakDiv=0,maxCrossFlow=0,wallNormal=0;
for(let i=0;i<100;i++){
  const point=[4.49+((37*i)%97)/64,-1.43+((29*i)%101)/125,1.74+((11*i)%89)/90];
  if(distance(bladeCoords(driven,point))<0.0001)continue;
  let div=0;
  for(let d=0;d<3;d++){
    const a=[...point], b=[...point]; a[d]-=eps;b[d]+=eps;
    div+=(velocity(b)[d]-velocity(a)[d])/(2*eps);
  }
  peakDiv=Math.max(peakDiv,Math.abs(div));maxCrossFlow=Math.max(maxCrossFlow,Math.abs(velocity(point)[2]));
}
for(const [d,face] of [[0,0],[0,pool.length],[1,-pool.depth],[2,0],[2,pool.width]]){
  const p=[5.3,-0.82,1.9];p[d]=face;wallNormal=Math.max(wallNormal,Math.abs(velocity(p)[d]));
}
console.log({peakDiv,maxCrossFlow,wallNormal});
assert.ok(peakDiv<1e-5 && maxCrossFlow>0.001 && wallNormal<1e-10);
