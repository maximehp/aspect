// First angular variation of radiance integrated against the Lambertian kernel.
// Delta_S(uu^T) = 2I - 6uu^T turns the second moment into boundary integrals.
import {cross,dot} from '../../../../src/cpu-geometry.js';
export function linearMoments(n){
 let solidAngle=0;const flux=[0,0,0],add=(v,a)=>{for(let i=0;i<3;i++)flux[i]+=a*v[i];};
 function sym(v,u,k){add(v,k*dot(n,u));add(u,k*dot(n,v));}
 function geodesic(u,v,axis,theta,weight=1){
  const a=dot(n,u),b=dot(n,v),sum=u.map((x,i)=>x+v[i]),q=dot(u,v);
  solidAngle+=weight*2*Math.atan2(dot(n,cross(u,v)),1+a+b+q);
  // Integral of the direction on the arc, including nearly antipodal ends.
  const t=cross(axis,u),I=u.map((x,k)=>x*Math.sin(theta)+t[k]*(1-Math.cos(theta)));
  sym(axis,I,weight);
 }
 function small(v,a,b,c,s,l,r){
  const nv=dot(n,v),A=1+c*nv,B=s*dot(n,a),C=s*dot(n,b),L=Math.hypot(B,C),k=c+nv,phase=Math.atan2(C,B),width=r-l;
  const angle=t=>Math.atan2(Math.abs(k)*Math.sin((t-phase)/2),(A+L)*Math.cos((t-phase)/2));
  const delta=angle(r)-angle(l);solidAngle+=-c*width+(Math.abs(k)>1e-14?2*Math.sign(k)*(delta< -1e-13?delta+2*Math.PI:delta):0);
  const co=Math.sin(r)-Math.sin(l),si=Math.cos(l)-Math.cos(r),e=a.map((v,i)=>co*v+si*b[i]);
  sym(v,v,c*s*s*width);sym(v,e,s*(s*s-c*c));
  const cs=(Math.cos(2*l)-Math.cos(2*r))/4,dc=(Math.sin(2*r)-Math.sin(2*l))/4;
  sym(a,a,-s*s*c*(width/2+dc));sym(b,b,-s*s*c*(width/2-dc));sym(a,b,-2*s*s*c*cs);
 }
 return {geodesic,small,finish(){return {solidAngle,first:flux.map((v,k)=>(n[k]*solidAngle/3+v/6)/Math.PI)};}};
}
