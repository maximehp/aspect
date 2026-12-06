import {quadraticArc,hemiSecond} from './angular-quadratic.mjs';
// The Lambertian mass of a finite donor through a moving rectangular screen.
// Intersect the horizon, the screen edge planes through the current eye and
// the half-space beyond the screen. The geodesic edge sum is finite and also
// gives the first directional moment for affine angular radiance.
import {dot,sub,cross,unit} from '../../../../src/cpu-geometry.js';
import {linearMoments} from './spherical-linear.mjs';
export const corners=f=>[[-1,-1],[1,-1],[1,1],[-1,1]].map(([a,b])=>f.center.map((v,k)=>v+a*f.axisU[k]+b*f.axisV[k]));
export function clip(poly,normal,offset=0){
 if(!poly.length)return poly;
 const values=poly.map(a=>dot(a,normal)-offset);
 if(values.every(v=>v>=0))return poly;
 if(values.every(v=>v<=0))return [];
 const out=[];
 for(const [j,a]of poly.entries()){
  const i=(j+1)%poly.length,b=poly[i],u=values[j],v=values[i];
  if(u>=0)out.push(a);
  if(u*v<0)out.push(a.map((x,k)=>x+(b[k]-x)*u/(u-v)));
 }return out;
}
export function moments(poly,n,first){
 if(poly.length<3)return Array(first===2?10:4).fill(0);
 const directions=poly.map(unit),m=first?linearMoments(n):null,Q=first===2?quadraticArc(n):null;
 let z=0;for(const [i,u]of directions.entries()){
  const v=directions[(i+1)%directions.length],axis=cross(u,v),r=Math.hypot(...axis);
  if(!r)continue;const a=Math.atan2(r,dot(u,v));z+=dot(axis,n)*a/r;
  if(m){const normal=axis.map(x=>x/r);m.geodesic(u,v,normal,a);Q?.edge(u,normal,a); }
 }
 const sign=Math.sign(z),mass=Math.abs(z)/(2*Math.PI);
 return [mass,...(m?m.finish().first.map(v=>sign*v):[0,0,0]),...(Q?Q.finish().map(v=>sign*v):[])];
}
export function screenedDonor(polygons,screen,p,n,first=false){
 const toward=sub(screen.center,p),height=dot(toward,screen.normal),side=height>=0?1:-1;
 const sc=screen.points.map(q=>sub(q,p)),planes=sc.map((q,j)=>{
  const a=cross(q,sc[(j+1)%sc.length]);return dot(a,toward)>=0?a:a.map(x=>-x);
 });
 const sum=Array(first===2?10:4).fill(0),obscured=sum.slice();
 for(const poly of polygons){
  const forward=clip(poly.map(q=>sub(q,p)),n),all=moments(forward,n,first);
  let blocked=height?clip(forward,screen.normal.map(v=>side*v),side*height):[];
  for(const a of planes)blocked=clip(blocked,a);
  const b=moments(blocked,n,first);for(let k=0;k<sum.length;k++){sum[k]+=all[k]-b[k];obscured[k]+=b[k];}
 }return {visible:sum,blocked:obscured};
}
export function screenFrame(f){return {center:f.center,normal:f.normal,points:corners(f)};}
export function partitionMass(screen,donor,p,n,first=false){
 const mass=(f,b)=>dot(sub(f.center,p),f.normal)===0?Array(first===2?10:4).fill(0):screenedDonor([f.points],b,p,n,first).visible;
 const a=mass(screen,donor),b=mass(donor,screen),full=[1,...n.map(x=>x*2/3),...(first===2?hemiSecond(n):[])];
 return [a,b,full.map((v,k)=>v-a[k]-b[k])];
}
