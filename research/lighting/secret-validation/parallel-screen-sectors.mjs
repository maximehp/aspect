// Three finite rectangles suffice for all mutual screening between aligned, parallel rectangular donors.
// The original finite Lambertian boundary identities evaluate only their four known edges and the horizon.
import {exact,addQ,absQ,dotQ,subQ} from '../../../src/authored-scalar.js';
import {dot,cross,unit,sub} from '../../../src/cpu-geometry.js';
import {point,dot as exactDot,cross as exactCross} from '../../../src/projective-geometry.js';
import {linearMoments} from '../planar-studio/wall-study/spherical-linear.mjs';
import {quadraticArc,hemiSecond} from '../planar-studio/wall-study/angular-quadratic.mjs';

const codirectional=(u,v)=>exactCross(point(u),point(v)).every(x=>x===0n);
const empty=order=>Array(order===2?10:order?4:1).fill(0);
function rectangleMoment(x0,x1,y0,y1,h,A,B,N,n,order){
 if(!(x0<x1&&y0<y1)||h===0)return empty(order);
 const dir=(x,y)=>A.map((a,i)=>x*a+y*B[i]+h*N[i]);
 const q=[dir(x0,y0),dir(x1,y0),dir(x1,y1),dir(x0,y1)];
 const heights=q.map(v=>dot(n,v));
 if(heights.every(v=>v<=0))return empty(order);
 const linear=order?linearMoments(n):null,quadratic=order===2?quadraticArc(n):null;
 let z=0,enter,exit;
 const edge=(u,v)=>{
  const axis=cross(u,v),r=Math.hypot(...axis);
  if(!r)return;
  const theta=Math.atan2(r,dot(u,v));z+=dot(axis,n)*theta/r;
  if(linear){const normal=axis.map(x=>x/r);linear.geodesic(u,v,normal,theta);quadratic?.edge(u,normal,theta);}
 };
 const dirs=q.map(unit);
 for(let i=0;i<4;i++){
  const j=(i+1)%4,a=heights[i],b=heights[j];
  if(a>=0&&b>=0){edge(dirs[i],dirs[j]);continue;}
  if(a<0&&b<0)continue;
  const cut=a===0?dirs[i]:b===0?dirs[j]:unit(q[i].map((x,k)=>x+(q[j][k]-x)*a/(a-b)));
  if(a>=0){exit=cut;edge(dirs[i],cut);}else{enter=cut;edge(cut,dirs[j]);}
 }
 if(exit&&enter)edge(exit,enter);
 const sign=Math.sign(z),out=[Math.abs(z)/(2*Math.PI)];
 if(linear)out.push(...linear.finish().first.map(x=>sign*x));
 if(quadratic)out.push(...quadratic.finish().map(x=>sign*x));
 return out;
}

export function compileParallelScreens(a,b){
 if(!codirectional(a.normal,b.normal)||exactDot(point(a.axisU).slice(0,3),point(a.axisV).slice(0,3))!==0n)return null;
 const same=codirectional(a.axisU,b.axisU)&&codirectional(a.axisV,b.axisV);
 const swap=codirectional(a.axisU,b.axisV)&&codirectional(a.axisV,b.axisU);
 if(!same&&!swap)return null;
 const U=a.axisU.map(exact),V=a.axisV.map(exact),normal=a.normal.map(exact);
 if(dotQ(U,normal).n||dotQ(V,normal).n)return null;
 const displacement=b.center.map((x,k)=>subQ(exact(x),exact(a.center[k])));
 const coplanar=dotQ(displacement,normal).n===0n;
 if(coplanar){
  const overlaps=(u,v)=>subQ(absQ(dotQ(displacement,u)),addQ(dotQ(u,u),absQ(dotQ(u,v.map(exact))))).n<0n;
  if(overlaps(U,same?b.axisU:b.axisV)&&overlaps(V,same?b.axisV:b.axisU))return null;
 }
 const A=unit(a.axisU),B=unit(a.axisV),N=unit(cross(A,B));
 const delta=sub(b.center,a.center),center=[dot(delta,A),dot(delta,B),dot(delta,N)];
 const au=Math.hypot(...a.axisU),av=Math.hypot(...a.axisV),bu=Math.hypot(...(same?b.axisU:b.axisV)),bv=Math.hypot(...(same?b.axisV:b.axisU));
 return (p,n,order)=>{
  const local=sub(a.center,p),other=sub(b.center,p),x=dot(local,A),y=dot(local,B),h=dot(local,N);
  const rect0=[x-au,x+au,y-av,y+av,h],rect1=[x+center[0]-bu,x+center[0]+bu,y+center[1]-bv,y+center[1]+bv,dot(other,N)];
  const moment=r=>rectangleMoment(...r,A,B,N,n,order);
  const L=moment(rect0),R=moment(rect1);
  if(!coplanar&&Math.sign(rect0[4])===Math.sign(rect1[4])&&rect0[4]!==0){
   const near=Math.abs(rect0[4])<=Math.abs(rect1[4])?rect0:rect1,far=near===rect0?rect1:rect0,s=near[4]/far[4];
   const overlap=moment([Math.max(near[0],s*far[0]),Math.min(near[1],s*far[1]),Math.max(near[2],s*far[2]),Math.min(near[3],s*far[3]),near[4]]);
   for(let k=0;k<overlap.length;k++){
    if(far===rect0||s===1)L[k]-=overlap[k];
    if(far===rect1||s===1)R[k]-=overlap[k];
   }
  }
  const full=[1,...(order?n.map(v=>2*v/3):[]),...(order===2?hemiSecond(n):[])];
  return [L,R,full.map((z,k)=>z-L[k]-R[k])];
 };
}
