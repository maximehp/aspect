import { specimen } from './flow-specimen.js';

const span=0.64;
const length=12, width=5;
export const offCenterCork={x:8.4,z:3.55,side:0.06,draft:0.025};
export function surfaceModes(cutoff, tankLength=length, tankWidth=width) {
  const modes=[];
  for(let n=0;n*Math.PI/tankWidth<=cutoff;n++)for(let m=0;m*Math.PI/tankLength<=cutoff;m++){
    const k=Math.hypot(m*Math.PI/tankLength,n*Math.PI/tankWidth);
    if(k>0 && k<=cutoff)modes.push([m,n]);
  }
  return modes;
}
export const pool={length,width,depth:2,density:1000,gravity:9.81,
  origin:[5.2,-0.96,2.15],outline:specimen.polygon.map(([x,y])=>[x-specimen.center[0],y-specimen.center[1]]),
  span,collar:0.42,bodyMass:span*specimen.bodyMass,inertia:span*specimen.inertia,
  poseBounds:[[-0.025,0.125],[-0.018,0.052],[-0.022,0.07]],
  waveNumbers:surfaceModes(2.5)};
export const strokeTime=0.18, holdTime=0.60, freeTime=0.35;
export function strokePhases(quiet=false,hold=holdTime){
  const a=(quiet?0:0.1)/(strokeTime*strokeTime);
  return [...[1,-1,-1,1].map(sign=>({duration:strokeTime,drive:[a*sign,a*0.325*sign,a*0.475*sign],name:'Driving'})),
    {duration:hold,drive:[0,0,0],name:'Held at rest'},{duration:freeTime,drive:null,name:'Released'}];
}
