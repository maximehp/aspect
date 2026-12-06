// Fixed angular functions of the displacement-to-clearance ratio at a joint.
import {dot,sub} from '../../../../src/cpu-geometry.js';
import {sideWeight} from './edge-ribbon.mjs';
function series(a,x){let b=0,c=0;for(let k=a.length-1;k>0;k--){const u=2*x*b-c+a[k];c=b;b=u;}return x*b-c+a[0];}
function cumulative(c,u,m){
 const z=c*u-m,l=Math.hypot(Math.sqrt(1-c*c)*Math.hypot(1,u),z);
 return (Math.atan2(1,-u)+c*Math.atan2(1,m)+z/l*Math.atan2(l,-m*u-c))/(2*Math.PI);
}
function profile(e,strip,side,t,h,order=0){
 const value=[0,0,0];for(const [j,end]of strip.ends.entries()){
  const u=(t-end.t)/Math.max(1e-14*e.length,h),z=2*Math.atan(u)/Math.PI,l=cumulative(e.cosine,u,end.slopes[1-side]),g=(j?-1:1)*strip.jump;
  for(let k=0;k<3;k++)value[k]+=g*((order===2?0:l*e.reflectance[side][k]*strip.flux[1-side][k])+(order===1?0:series(end.later[side][k],z)));
 }return value;
}
export function stripComponents(edges){
 const by=new Map();for(const [j,e]of edges.entries())for(let s=0;s<2;s++){
  const key=2*e.ids[s]+Number(e.signs[s]<0);if(!by.has(key))by.set(key,[]);by.get(key).push([j,s]);
 }
 return (id,sign,p)=>{
  const list=by.get(2*id+Number(sign<0));if(!list)return [];
  const values=[];for(const [j,s]of list){
   const e=edges[j],d=sub(p,e.origin),t=dot(d,e.axis),h=dot(d,e.tangent[s]),weight=sideWeight(t,Math.max(0,h),e);
   if(h< -1e-9||!weight)continue;const sharp=[0,0,0],broad=[0,0,0];
   for(const strip of e.strips){
    if(e.enriched){
     const x=Math.abs(t-strip.ends[0].t)/(2*e.H);if(x>=1)continue;
     const gate=weight*(1-x)**3*(1+3*x+6*x*x),first=profile(e,strip,s,t,h,1),later=profile(e,strip,s,t,h,2);
     for(let k=0;k<3;k++){sharp[k]+=gate*first[k];broad[k]+=gate*later[k];}continue;
    }
    const f=profile(e,strip,s,t,h),b=profile(e,strip,s,t,Math.hypot(h,strip.width));
    if(strip.isolated){
     const wider=profile(e,strip,s,t,Math.max(1e-13*e.length,3*h)),atten=h/(.025*strip.width+h);
     for(let k=0;k<3;k++){sharp[k]+=weight*(f[k]-wider[k]);broad[k]+=weight*atten*(f[k]-b[k]);}
    }else for(let k=0;k<3;k++){sharp[k]+=weight*(f[k]-b[k]);broad[k]+=weight*b[k];}
   }values.push([2*j,sharp],[2*j+1,broad]);
  }return values;
 };
}
export function bindMutualStrips(P,w,position){
 const edges=P.mutualStrips;if(!edges?.length)return null;const parts=stripComponents(edges),owners=new Set(edges.flatMap(q=>q.ids));
 return (c,u,v)=>{
  if(c.axes||!owners.has(c.owner))return null;const p=position(w,c,u,v)[0],sum=[0,0,0];let hit=false;
  for(const [j,r]of parts(c.owner,c.sign,p)){hit=true;for(let k=0;k<3;k++)sum[k]+=edges[j>>1].strength[j%2][k]*r[k];}return hit?sum:null;
 };
}
