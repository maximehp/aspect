// Projected-solid-angle quadrature stratified by a finite parallel donor.
// Each azimuth integrates the near, covered, and far radial intervals separately.
import {dot,sub,cross,unit} from '../../../../src/cpu-geometry.js';
import {supply} from '../charts.mjs';
const tau=2*Math.PI;
export function parallelPairs(w,relativeGap=.17){
 const pairs=new Map();
 for(const [owner,f] of w.faces.entries())for(const sign of [-1,1]){
  const n=f.normal.map(v=>sign*v),best=[];
  for(const [id,g] of w.faces.entries()){
   if(id===owner||Math.abs(dot(f.normal,g.normal))<1-1e-10)continue;
   const d=sub(g.center,f.center),h=dot(d,n),a=Math.hypot(...g.axisU),b=Math.hypot(...g.axisV);
   if(h<1e-7||h>relativeGap*Math.min(a,b,Math.hypot(...f.axisU),Math.hypot(...f.axisV))||Math.abs(dot(g.axisU,g.axisV))>1e-10*a*b)continue;
   if([f.dualU,f.dualV].some(u=>Math.abs(dot(d,u))>1+Math.abs(dot(u,g.axisU))+Math.abs(dot(u,g.axisV))))continue;
   const U=unit(g.axisU),V=unit(cross(n,U)),B=dot(g.axisV,V);
   best.push({owner,id,sign,n,h,U,V,a,b:Math.abs(B),center:g.center});
  }
  if(best.length)pairs.set(2*owner+Number(sign<0),best.sort((x,y)=>x.h-y.h)[0]);
 }return pairs;
}
const primitive=(x,y)=>(x/Math.hypot(1,x)*Math.atan(y/Math.hypot(1,x))+y/Math.hypot(1,y)*Math.atan(x/Math.hypot(1,y)))/tau;
export function shapeExtent(c,p){
 const q=sub(c.center,p),x=dot(q,c.U)/c.h,y=dot(q,c.V)/c.h,a=c.a/c.h,b=c.b/c.h;
 const l=x-a,r=x+a,d=y-b,t=y+b,M=primitive(r,t)-primitive(l,t)-primitive(r,d)+primitive(l,d);
 return {l,r,d,t,M:Math.max(0,Math.min(1,M))};
}
export function partitionLeg(ctx,c,p,N,seed,meta=false,observe,donorSupply=supply){
 const rect=shapeExtent(c,p),{l,r,d,t,M}=rect,{F}=ctx,rho=F.w.shapes[c.owner].color;
 const angles=[0,tau];for(const x of [l,r])for(const y of [d,t])angles.push((Math.atan2(y,x)+tau)%tau);angles.sort((a,b)=>a-b);
 const L=[[0,0,0],[0,0,0]],wt=[0,0],rot=((Math.imul(seed>>>0,2654435761)>>>0)+.5)/4294967296;
 let count=0;
 function ray(cs,sn,u,weight,group){
  if(!(weight>0))return;count++;wt[group]+=weight;
  const z=Math.sqrt(Math.max(0,1-u)),a=Math.sqrt(Math.max(0,u)),dir=c.n.map((v,k)=>v*z+a*(cs*c.U[k]+sn*c.V[k])),[id,len,f]=F.w.trace(p,dir,c.owner);
  if(id<0)return;const q=p.map((x,k)=>x+len*dir[k]),n=dot(f.normal,dir)<0?f.normal:f.normal.map(v=>-v),hit=F.locate(id,q,n);
  if(!hit)return;observe?.(id,q,n,weight,group);const j=ctx.donor(hit),s=donorSupply(F.w,id,q,n);
  for(let k=0;k<3;k++)L[group][k]+=weight*rho[k]*(j[k]+s[k]);
 }
 for(let j=1;j<angles.length;j++){
  const a=angles[j-1],width=angles[j]-a;if(width<1e-14)continue;
  const K=Math.max(1,Math.ceil(N*width/tau)),weight=width/tau/K;
  for(let i=0;i<K;i++){
   const phi=a+width*(i+rot)/K,cs=Math.cos(phi),sn=Math.sin(phi);
   const alpha=Math.max(0,Math.min(l/cs,r/cs),Math.min(d/sn,t/sn)),beta=Math.min(Math.max(l/cs,r/cs),Math.max(d/sn,t/sn));
   const v=((i+.5)*.6180339887498949+rot*.731+j*.41421356237)%1;
   if(beta<=alpha){ray(cs,sn,v,weight,1);continue;}
   const lo=alpha*alpha/(1+alpha*alpha),tail=1/(1+beta*beta),inside=1-tail-lo;
   ray(cs,sn,v*lo,lo*weight,1);
   ray(cs,sn,lo+((v+.38196601125)%1)*inside,inside*weight,0);
   ray(cs,sn,1-((v+.73205080757)%1)*tail,tail*weight,1);
  }
 }
 const value=rho.map((_,k)=>(wt[0]?L[0][k]*M/wt[0]:0)+(wt[1]?L[1][k]*(1-M)/wt[1]:0));
 return meta?{value,covered:M,weight:wt,count,contribution:L}:value;
}
