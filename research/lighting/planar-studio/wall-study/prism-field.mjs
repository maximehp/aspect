// Relative normal, clearance and angular coverage on two smooth extrusions.
// Each directed pair contributes a single function across flat/curved chart boundaries.
import {dot,cross,sub,unit} from '../../../../src/cpu-geometry.js';
import {featureMass} from './prism-features.mjs';
import {prismAngle,prismPartners} from './prism-angle.mjs';
const ramp=t=>t<=0?0:t>=1?1:t**3*(10-15*t+6*t*t);
export const prismTerms=24;
function projectedGap(a,ax,b,bx){
 const p=sub(a.center,b.center),rails=[...a.axes.filter((_,k)=>k!==ax),...b.axes.filter((_,k)=>k!==bx)];
 // Separating axes give a lower bound on the rounded-core distance.
 return Math.max(...rails.map(n=>Math.abs(dot(n,p))-[a,b].reduce((v,s)=>v+s.axes.reduce((h,e,k)=>h+Math.abs(dot(n,e))*(s.halfSize[k]-s.radius),0),0)))-a.radius-b.radius;
}
export function closePrisms(w){
 const list=[];for(const [id,others]of prismPartners(w,3))for(const {id:other,axis,ax}of others){
  const a=w.shapes[id],b=w.shapes[other],R=a.radius+b.radius,gap=projectedGap(a,ax,b,axis);
  if(R<=1e-9||gap>1.7*R)continue;
  const A=a.axes[ax],d=sub(b.center,a.center),r=d.map((v,k)=>v-dot(d,A)*A[k]);if(Math.hypot(...r)<1e-8*R)continue;
  const B=unit(r),C=cross(A,B);list.push({id,other,axis,ax,R,A,B,C,gap});
 }return list;
}
export function prismComponents(w,pairs){
 const by=new Map();for(const [j,q]of pairs.entries()){if(!by.has(q.id))by.set(q.id,[]);by.get(q.id).push([j,q]);}
 return (id,p,n)=>{
  const arr=by.get(id);if(!arr)return [];const f=w.shapes[id],delta=sub(p,f.center),out=[];
  for(const [j,s]of arr){
   const donor=w.shapes[s.other],long=dot(delta,s.A),H=f.halfSize[s.ax]-f.radius;
   const z=long/H,own=H-Math.abs(long),far=donor.halfSize[s.axis]-donor.radius-Math.abs(dot(sub(p,donor.center),donor.axes[s.axis])),edge=s.receiverEnd?far:Math.min(own,far);
   if(edge<=0)continue;
   const G=prismAngle(donor,s.axis,p,n),gap=G.gap;if(G.inside||gap>=6*s.R)continue;
   const M=G.mass,chi=ramp(edge/s.R)*(1-ramp(gap/(6*s.R)))*M;
   if(chi<=1e-11)continue;
   const c=dot(n,s.B),a=dot(n,s.C),D=gap/(gap+s.R),normal=[1,c,a,c*c-a*a,2*c*a,M,1-M*M,D];
   if(s.features)for(const m of featureMass(donor,s.axis,p,n))normal.push(m/M);
   if(s.receiverEnd){
    const na=dot(n,s.A),cap=1/(1+Math.max(0,own)/f.radius);
    normal.push(na,na*na,na*c,na*a,cap,cap*(1-M));
   }
   const x=[];for(const t of [1,z,2*z*z-1])for(const v of normal)x.push(chi*t*v);
   out.push([j,x,M,gap/s.R]);
  }return out;
 };
}
export function bindPrismFields(P,w,position){
 const group=P.prismFields;if(!group?.length)return null;const parts=prismComponents(w,group),owners=new Set(group.map(q=>q.id));
 return (c,u,v)=>{
  if(!owners.has(c.owner))return null;const [p,n]=position(w,c,u,v),v0=[0,0,0];let used=false;
  for(const [j,x]of parts(c.owner,p,n)){used=true;const a=group[j].coeff;for(let t=0;t<x.length;t++)for(let k=0;k<3;k++)v0[k]+=x[t]*a[3*t+k];}
  return used?v0:null;
 };
}
