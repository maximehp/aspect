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
const model=release?createPoolRelease(base,await operator('pool-release-operator.bin.gz')):base;
const m=model.geometry.modes.length;
const h=.01;
let currentStroke,history=[];
function acceleration(time,quiet){
  if(release && time>=releaseTime-1e-8)return null;
  const phase=Math.floor((time+1e-8)/strokeTime);
  return !quiet && phase<4 ? [1,-1,-1,1][phase]*.1/strokeTime**2 : 0;
}
self.onmessage=({data:{id,time,stroke}})=>{
  if(stroke!==currentStroke){history=[model.initial()];currentStroke=stroke;}
  const index=Math.floor((time+1e-9)/h),quiet=stroke==='quiet';
  while(history.length<=index){
    const s=history.at(-1);history.push(model.step(s,h,acceleration(s.time,quiet)));
  }
  let s=history[index];
  if(time-s.time>1e-8)s=model.step(s,time-s.time,acceleration(s.time,quiet));
  const position=new Float64Array(m+3);position.set(s.data.subarray(0,m));
  position.set(release?s.data.subarray(2*m+2,2*m+5):model.geometry.direction.map(a=>a*s.travel),m);
  const sideways=release?s.data[2*m+9]:0;
  const cork={x:offCenterCork.x+(release?s.data[2*m+8]:0),z:offCenterCork.z+sideways};
  self.postMessage({id,position,heave:s.data[2*m],force:release?s.load[0]:s.force,torque:s.load?.[2],sideways,cork,
    phase:time===0?'Ready':time<.72?(quiet?'Undisturbed':'Driving'):release && time>=releaseTime?'Paddle released':'Paddle held · waves propagating'});
};
self.postMessage({traces:[],modes:model.geometry.modes});
