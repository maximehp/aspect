// Continuous coupled perturbation modes in sphere/sheet tangent geometry.
// The same functions describe both partners and their participation downstream.
import {dot,sub} from '../../../../src/cpu-geometry.js';
const clamp=(v,a,b)=>Math.max(a,Math.min(v,b));
export const conicOrders=[2,4,8];
export function conicFeatures(az,height,phase,order){
 // Bounded cardinal coordinate in the square root of the relative separation.
 const v=Math.sqrt(Math.max(0,height)),s=v/(.11+v),B=[(1-s)**2,2*s*(1-s),s*s],a=[1];
 for(let j=1;j<=order;j++)a.push(Math.cos(j*az),Math.sin(j*az));
 a.push(phase,phase*phase,phase*(1-phase*phase),Math.cos(az)*phase,Math.sin(az)*phase);
 return B.flatMap(b=>a.map(t=>b*t));
}
export function conicFrame(w,q,id,p,n){
 const sphere=w.shapes[q.sphere],face=w.faces[q.sheet],R=sphere.radius,d=sub(p,sphere.center),z=dot(d,face.normal);
 const radial=d.map((v,k)=>v-z*face.normal[k]),s=Math.hypot(...radial),ring=R*Math.sqrt(1-q.mu*q.mu),on=id===q.sphere;
 if(!s)return null;const h=on?Math.abs(z-R*q.mu):s-ring;
 if(h<0||h>=.4*R)return null;
 const e=radial.map(v=>v/s),sign=on?(z>R*q.mu?1:-1):(dot(n,face.normal)>0?1:-1);
 const az=(Math.atan2(dot(e,q.frame[1]),dot(e,q.frame[0]))+2*Math.PI)%(2*Math.PI);
 const N=face.normal.map((v,k)=>q.mu*v+(ring/R)*e[k]),Q=sphere.center.map((v,k)=>v+R*N[k]),v=sub(Q,face.center);
 const clearance=Math.min(...[face.dualU,face.dualV].map(a=>(1-Math.abs(dot(a,v)))/Math.hypot(...a)));
 if(clearance<=0)return null;
 const taper=clamp(clearance/Math.max(1e-15*R,2*h),0,1),distance=h/R;
 const gate=(1-(distance/.4)**2)**3*taper*taper*(3-2*taper);
 const L=sub(w.room.lightPosition,Q),mu=dot(N,L)/Math.max(1e-20,Math.hypot(...L));
 return {az,height:distance,gate,phase:mu/Math.hypot(mu,Math.sqrt(Math.max(1e-16,distance))),side:2*Number(on)+Number(sign>0)};
}
export function bindPairedConic(P,w,position){
 const models=P.pairedConics;if(!models?.length)return null;
 const by=new Map();for(const q of models)for(const id of [q.sheet,q.sphere]){if(!by.has(id))by.set(id,[]);by.get(id).push(q);}
 return (c,u,v)=>{
  const sides=by.get(c.owner);if(!sides)return null;const [p,n]=position(w,c,u,v),out=[0,0,0];
  for(const q of sides){const z=conicFrame(w,q,c.owner,p,n);if(!z)continue;
   const law=q.laws[z.side%2];if(!law)continue;
   const A=conicFeatures(z.az,z.height,z.phase,law.order),co=law.coeff[z.side>=2?0:1];
   for(let j=0;j<A.length;j++)for(let k=0;k<3;k++)out[k]+=law.gain*z.gate*A[j]*co[j][k];
  }return out;
 };
}
