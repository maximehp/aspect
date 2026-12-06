// Relative to the touching tangent planes, the integral of a directional
// affine radiance changes only through the zeroth and first cosine moments.
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';import {linearMoments} from './spherical-linear.mjs';import {planarCone} from './finite-planar-cone.mjs';import {roundedCone} from './finite-rounded-angle.mjs';
const tau=2*Math.PI;
export function tangentSector(n,g){
 const d=Math.max(-1,Math.min(1,dot(n,g))),axis=cross(n,g),s=Math.hypot(...axis),mass=(1+d)/2;
 if(s<1e-12)return {mass,first:n.map(v=>2*v*mass/3)};
 const v=axis.map(x=>x/s),last=v.map(x=>-x),mom=linearMoments(n);
 for(const [a,b,A]of [[last,v,n],[v,last,g]]){
  const mid=cross(A,a);mom.geodesic(a,mid,A,Math.PI/2);mom.geodesic(mid,b,A,Math.PI/2);
 }return {mass,first:mom.finish().first};
}
export const numSectorTerms=24;
export function curvedSectorParts(pairs,w){
 const by=new Map();for(const [j,q]of pairs.entries())for(const id of [q.sphere,q.sheet]){
  if(!by.has(id))by.set(id,[]);by.get(id).push([j,q]);
 }
 return (id,p,n)=>{
  const out=[];for(const [j,q]of by.get(id)??[]){
   const sphere=w.shapes[q.sphere],f=w.faces[q.sheet],on=id===q.sphere,d=sub(p,sphere.center),R=sphere.radius,z=dot(d,f.normal),radial=d.map((v,k)=>v-z*f.normal[k]),s=Math.hypot(...radial),circle=R*Math.sqrt(1-q.mu*q.mu);
   if(s<1e-14)continue;const h=on?Math.abs(z-R*q.mu):s-circle;
   if(h<1e-12*R||h>.38*R)continue;
   const sign=on?(z>R*q.mu?1:-1):(dot(n,f.normal)>0?1:-1),e=radial.map(v=>v/s),t=cross(f.normal,e),B=f.normal.map(v=>sign*v),N=f.normal.map((v,k)=>q.mu*v+(circle/R)*e[k]),Q=sphere.center.map((v,k)=>v+R*N[k]);
   const coord=sub(Q,f.center),dist=Math.min(...[f.dualU,f.dualV].map(a=>(1-Math.abs(dot(coord,a)))/Math.hypot(...a)));
   const gate=.5*(1+dist/Math.hypot(dist,2*h))*(1-(h/(.38*R))**2)**3;if(gate<1e-9)continue;
   const n0=on?N:B,g=(on?B:N).map(v=>-v),a=tangentSector(n0,g),b=on?planarCone(f,p,n):roundedCone(sphere,p,n,true),dD=sub(b.first,a.first),dN=sub(n,n0),X=dot(e,q.U),Y=dot(e,q.V);
   const L=sub(w.room.lightPosition,Q),sine=dot(N,unit(L)),phase=sine/Math.hypot(sine,Math.sqrt(h/R));
   const optical=[b.mass-a.mass,dot(dD,e),dot(dD,t),dot(dD,B),2*dot(dN,e)/3,2*dot(dN,B)/3];
   const v=[];for(const az of [1,X,Y,phase])for(const m of optical)v.push(gate*m*az);
   const side=2*Number(on)+Number(sign>0);out.push({block:4*j+side,v,side,h,sign});
  }return out;
 };
}
export function bindCurvedSectors(P,w,position){
 if(!P.curvedSectors?.length)return null;const parts=curvedSectorParts(P.curvedSectors,w),owners=new Set(P.curvedSectors.flatMap(q=>[q.sphere,q.sheet]));
 return (c,u,v)=>{if(!owners.has(c.owner))return null;const z=[0,0,0];for(const {block,v:V,side}of parts(c.owner,...position(w,c,u,v))){const C=P.curvedSectors[block>>2].coeff[side];for(let j=0;j<V.length;j++)for(let k=0;k<3;k++)z[k]+=C[j][k]*V[j];}return z;};
}
