// The cone from p over a rounded rectangular solid is the spherical convex
// hull of its corner-sphere caps. Spherical arcs and the common tangent
// great circles give its projected cosine mass by the boundary vector area.
import {linearMoments} from './spherical-linear.mjs';
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';
const tau=2*Math.PI,clamp=v=>Math.max(-1,Math.min(1,v));
const plus=(a,b,x)=>a.map((v,i)=>v+x*b[i]),length=a=>Math.hypot(...a);
function roots(a,b,c){
 const m=Math.hypot(a,b);if(m<1e-16||Math.abs(c)>m+1e-15)return [];
 const x=Math.atan2(b,a),y=Math.acos(clamp(-c/m));
 return [x-y,x+y].map(t=>(t%tau+tau)%tau);
}
export function roundedCone(shape,p,nWorld,wantLinear=false,arcSink=null){
 const worldVector=v=>shape.axes[0].map((_,i)=>shape.axes.reduce((z,a,j)=>z+a[i]*v[j],0));
 const R=shape.radius,H=shape.halfSize.map(v=>v-R),d=sub(shape.center,p),C=shape.axes.map(a=>dot(a,d)),n=shape.axes.map(a=>dot(a,nWorld));
 const dist=length(C.map((x,i)=>Math.max(0,Math.abs(x)-H[i])))-R,spread=R+H.reduce((v,h,k)=>v+h*Math.abs(n[k]),0),center=dot(C,n);
 if(center+spread<=0)return {mass:0,area:[0,0,0],...(wantLinear?{solidAngle:0,first:[0,0,0]}:{})};
 if(dist< -1e-12)return {mass:1,area:nWorld.map(v=>v*Math.PI),...(wantLinear?{solidAngle:2*Math.PI,first:nWorld.map(v=>2*v/3)}:{})};
 const moments=wantLinear?linearMoments(n):null;
 const mixed=center-spread<0,enabled=H.map((v,j)=>v>1e-12?j:-1).filter(j=>j>=0),corners=[],area=[0,0,0],limb=[];
 function sum(v,a=1){for(let i=0;i<3;i++)area[i]+=a*v[i];}
 for(let j=0;j<(1<<enabled.length);j++){
  const sign=[0,0,0];for(const [k,ax]of enabled.entries())sign[ax]=(j&(1<<k))?1:-1;
  corners.push({q:C.map((v,i)=>v+sign[i]*H[i]),sign});
 }
 for(const {q,sign}of corners){
  const L=length(q),s=R/L,c=Math.sqrt(Math.max(0,(1-s)*(1+s)));
  if(!c)continue;const v=q.map(x=>x/L),a=unit(cross(Math.abs(v[2])<.8?[0,0,1]:[1,0,0],v)),b=cross(v,a);
  const side=enabled.map(i=>[c*a[i]*sign[i],c*b[i]*sign[i],-s*v[i]*sign[i]]),h=[s*dot(n,a),s*dot(n,b),c*dot(n,v)];
  const test=(cond,t)=>cond[0]*Math.cos(t)+cond[1]*Math.sin(t)+cond[2];
  const point=t=>v.map((x,i)=>c*x+s*(a[i]*Math.cos(t)+b[i]*Math.sin(t)));
  const horizon=mixed?roots(...h):[];for(const t of horizon)if(side.every(g=>test(g,t)>-1e-10))limb.push(point(t));
  const breaks=[0,tau,...side.flatMap(g=>roots(...g)),...horizon].sort((a,b)=>a-b);
  for(let i=1;i<breaks.length;i++){
   const l=breaks[i-1],r=breaks[i],m=(l+r)/2;
   if(r-l<1e-14||(mixed&&test(h,m)<0)||side.some(g=>test(g,m)<0))continue;
   arcSink?.small(worldVector(v),worldVector(a),worldVector(b),c,s,l,r);moments?.small(v,a,b,c,s,l,r);sum(v,s*s*(r-l));sum(a,-s*c*(Math.sin(r)-Math.sin(l)));sum(b,-s*c*(Math.cos(l)-Math.cos(r)));
  }
 }
 for(const [j,corner]of corners.entries())for(const [bit,k]of enabled.entries()){
  if((j>>bit)&1)continue;
  const a=(k+1)%3,b=(k+2)%3,q=corner.q,h=Math.hypot(q[a],q[b]);
  if(h<=R)continue;
  const t=Math.sqrt(Math.max(0,(h-R)*(h+R)));
  for(const side of [-1,1]){
   const m=[0,0,0];m[a]=(-R*q[a]-side*t*q[b])/(h*h);m[b]=(-R*q[b]+side*t*q[a])/(h*h);
   if(enabled.some(i=>i!==k&&m[i]*corner.sign[i]<-1e-13))continue;
   let u=unit(plus(q,m,R)),v=unit(plus(corners[j|(1<<bit)].q,m,R));
   if(dot(cross(u,v),m)>0)[u,v]=[v,u];
   if(mixed){const x=dot(n,u),y=dot(n,v);
    if(x<0&&y<0)continue;
    if((x<0)!==(y<0)){
     const cut=unit(u.map((z,i)=>Math.abs(y)*z+Math.abs(x)*v[i]));limb.push(cut);
     if(x<0)u=cut;else v=cut;
    }
   }
   const nv=cross(u,v),len=length(nv);if(len>1e-15){const ang=Math.atan2(len,dot(u,v));sum(nv,ang/len);moments?.geodesic(u,v,nv.map(x=>x/len),ang);arcSink?.geodesic(worldVector(u),worldVector(nv.map(x=>x/len)),ang);}
  }
 }
 if(mixed&&limb.length>=2){
  let angle=0,endpoints;for(const a of limb)for(const b of limb){const normal=cross(a,b),t=Math.atan2(length(normal),dot(a,b));if(t>angle){angle=t;endpoints=dot(normal,n)>0?[a,b]:[b,a];}}
  sum(n,angle);if(endpoints){moments?.geodesic(...endpoints,n,angle);arcSink?.geodesic(worldVector(endpoints[0]),worldVector(n),angle);}
 }
 const moment=nWorld.map((_,k)=>.5*shape.axes.reduce((z,a,j)=>z+a[k]*area[j],0));
 const result={mass:dot(nWorld,moment)/Math.PI,area:moment};if(moments){const q=moments.finish();result.solidAngle=q.solidAngle;result.first=nWorld.map((_,i)=>shape.axes.reduce((z,a,k)=>z+a[i]*q.first[k],0));}return result;
}
