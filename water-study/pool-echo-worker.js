import {inventory,impactModes,pourMode} from '../src/pool/pour.js';
import { crossedSurface } from '../src/pool/waves.js';
import { createPoolEcho } from '../src/fluid/pool-echo.js';
import {createPoolRelease, releaseTime} from '../src/fluid/pool-release.js';
import { strokeTime, offCenterCork } from './pool-stroke.js';

async function operator(file){
  const response=await fetch(new URL('../benchmarks/'+file,import.meta.url));
  if(!response.ok)throw Error('Missing paddle boundary operator');
  return new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
}
const release=new URL(self.location.href).searchParams.has('release');
const base=createPoolEcho(await operator('pool-wave-operator.bin.gz'));
let inflow=0;
const impact=impactModes(base.geometry,base.modeAreas),rate=base.surfaceRate;
base.surfaceRate=(...args)=>{
  const dy=rate(...args);
  if(inflow)for(let i=0;i<impact.length;i++)dy[i]+=inflow*impact[i];
  return dy;
};
const model=release?createPoolRelease(base,await operator('pool-release-operator.bin.gz')):base;
// The playable view requests pose and surface coefficients. The research
// instruments also request instantaneous forces and torques.
const step=release && new URL(self.location.href).searchParams.has('kinematics')?model.advance:model.step;
const m=model.geometry.modes.length;
const h=.01;
let currentStroke,history=[];
function acceleration(time,quiet){
  if(release && time>=releaseTime-1e-8)return null;
  const phase=Math.floor((time+1e-8)/strokeTime);
  return !quiet && phase<4 ? [1,-1,-1,1][phase]*.1/strokeTime**2 : 0;
}
function advance(state,dt,stroke){
  inflow=stroke==='pour'?(inventory(state.time+dt,false).pool-inventory(state.time,false).pool)/dt:0;
  return step(state,dt,acceleration(state.time,stroke==='quiet'||pourMode(stroke)));
}
self.onmessage=({data:{id,time,stroke}})=>{
  if(stroke!==currentStroke){
    const state=model.initial();
    if(stroke==='crossed')state.data.set(crossedSurface(model.geometry.modes));
    history=[state]; currentStroke=stroke;
  }
  const index=Math.floor((time+1e-9)/h),quiet=stroke==='quiet';
  const poured=pourMode(stroke)?inventory(time,stroke==='catch'):null;
  // Zero initial state stays exactly at rest before any forcing, including
  // a quiet release or a discharge captured entirely outside the pool.
  const atRest=quiet || (poured!==null && poured.pool===0);
  while(!atRest && history.length<=index){
    const s=history.at(-1);history.push(advance(s,h,stroke));
  }
  let s=history[atRest?0:index];
  if(!atRest && time-s.time>1e-8)s=advance(s,time-s.time,stroke);
  const position=new Float64Array(m+3);position.set(s.data.subarray(0,m));
  position.set(release?s.data.subarray(2*m+2,2*m+5):model.geometry.direction.map(a=>a*s.travel),m);
  const sideways=release?s.data[2*m+9]:0;
  const cork={x:offCenterCork.x+(release?s.data[2*m+8]:0),z:offCenterCork.z+sideways};
  self.postMessage({id,position,poured,heave:s.data[2*m],force:release?s.load?.[0]:s.force,torque:s.load?.[2],sideways,cork,
    phase:poured?(poured.air>1e-9?'Pouring':time===0?'Ready':stroke==='catch'?'Pour intercepted':'Waves propagating'):time===0?'Ready':time<.72?(quiet?'Undisturbed':'Driving'):release && time>=releaseTime?'Paddle released':'Paddle held · waves propagating'},[position.buffer]);
};
self.postMessage({traces:[],modes:model.geometry.modes});
