// Poisson continuation of jointly settled trace defects. One-sided values
// belong to physical shadow intervals; artificial knots share a single trace.
import {dot,sub} from '../../../../src/cpu-geometry.js';
import {sideWeight} from './edge-ribbon.mjs';import {wedgeInterval} from './wedge-moments.mjs';
export function traceAttenuation(h,L,alpha){
 if(!L)return 1;
 const z=(h/L)**alpha;return z>=1?0:(1-z)**3*(1+3*z+6*z*z);
}
export function continueTrace(e,side,t,h){
 const gate=sideWeight(t,h,e);if(!gate)return null;
 const sum=[0,0,0],mass=(1+e.cosine)/2;
 for(const span of e.spans){
  const lo=span.l-t,hi=span.r-t,width=span.r-span.l;let a,m;
  if(h<1e-12*e.H){if(lo>0||hi<=0)continue;a=1;m=-lo;}
  else if(Math.abs(e.cosine)<1e-10){
   a=Math.atan2(width*h,h*h+lo*hi)/Math.PI;m=-lo*a+h/(2*Math.PI)*Math.log((h*h+hi*hi)/(h*h+lo*lo));
  }else{const [b,c]=wedgeInterval(e.cosine,h,lo,hi);a=b/mass;m=(c-lo*b)/mass;}
  const fade=1/(1+(h/span.scale)**2),mix=e.arms?.[side]?.mix??e.mix,g=gate*(fade+(1-fade)*mix);
  for(let k=0;k<3;k++)sum[k]+=g*(a*span.left[side][k]+(span.right[side][k]-span.left[side][k])*m/width);
 }if(e.arms)for(let k=0;k<3;k++)sum[k]*=traceAttenuation(h,e.arms[side].length,e.exponents[k]);return sum;
}
export function bindTraceContinuations(P,w,position){
 const list=P.traceContinuations;if(!list?.length)return null;const by=new Map();
 for(const e of list)for(let i=0;i<2;i++){const id=2*e.ids[i]+Number(e.signs[i]<0);if(!by.has(id))by.set(id,[]);by.get(id).push([e,i]);}
 return (c,u,v)=>{
  const edges=!c.axes&&by.get(2*c.owner+Number(c.sign<0));if(!edges)return null;
  const p=position(w,c,u,v)[0],sum=[0,0,0];for(const [e,i]of edges){const d=sub(p,e.origin),v=continueTrace(e,i,dot(d,e.axis),Math.max(0,dot(d,e.tangent[i])));if(v)for(let k=0;k<3;k++)sum[k]+=v[k];}return sum;
 };
}
