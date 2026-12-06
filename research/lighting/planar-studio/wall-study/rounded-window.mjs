// Intersect the native rounded silhouette with a finite planar angular window.
// Great circles and small circles stay analytic throughout the construction.
import {cross,dot,unit,sub} from '../../../../src/cpu-geometry.js';
import {roundedCone} from './finite-rounded-angle.mjs';
import {linearMoments} from './spherical-linear.mjs';
const tau=2*Math.PI,length=x=>Math.hypot(...x),clamp=x=>Math.min(1,Math.max(-1,x));
export const greatArc=(a,v,r)=>({v,a,b:cross(v,a),c:0,s:1,l:0,r});
export const arcAt=(g,t)=>g.v.map((v,k)=>g.c*v+g.s*(g.a[k]*Math.cos(t)+g.b[k]*Math.sin(t)));
export function silhouetteBoundary(s,p){
 if(dot(cross(s.axes[0],s.axes[1]),s.axes[2])<0)s={...s,axes:[s.axes[0].map(x=>-x),s.axes[1],s.axes[2]]};
 const core=s.halfSize.map(v=>v-s.radius),d=sub(p,s.center),foot=s.axes.map((a,j)=>Math.max(-core[j],Math.min(core[j],dot(a,d))));
 const aim=s.center.map((x,k)=>x-p[k]+s.axes.reduce((v,a,j)=>v+foot[j]*a[k],0));
 if(length(aim)<=s.radius*(1+2e-14))return null;
 const arcs=[];roundedCone(s,p,unit(aim),false,{small(v,a,b,c,s,l,r){arcs.push({v,a,b,c,s,l,r});},geodesic(a,v,r){arcs.push(greatArc(a,v,r));}});
 return arcs;
}
export function clipArcs(arcs,h){
 const out=[],rim=[];let removed=false;
 for(const g of arcs){
  const A=g.s*dot(h,g.a),B=g.s*dot(h,g.b),C=g.c*dot(h,g.v),norm=Math.hypot(A,B),angles=[g.l,g.r];
  if(norm>4e-15&&Math.abs(C)<=norm+2e-15){
   const phase=Math.atan2(B,A),offset=Math.acos(clamp(-C/norm));
   for(const root of [phase-offset,phase+offset])for(const turn of [-1,0,1,2]){
    const t=root+turn*tau;if(t>=g.l-2e-13&&t<=g.r+2e-13){const z=Math.max(g.l,Math.min(g.r,t));angles.push(z);rim.push(arcAt(g,z));}
   }
  }
  angles.sort((a,b)=>a-b);
  for(let j=1;j<angles.length;j++){
   const l=angles[j-1],r=angles[j],t=(l+r)/2;if(r-l<2e-14)continue;
   if(A*Math.cos(t)+B*Math.sin(t)+C>=-2e-15)out.push({...g,l,r});else removed=true;
  }
 }
 if(!out.length||!removed)return out;
 let max=0,ends;
 for(const a of rim)for(const b of rim){
  const cp=cross(a,b),ang=Math.atan2(length(cp),dot(a,b));if(ang>max){max=ang;ends=dot(cp,h)>=0?[a,b]:[b,a];}
 }
 if(max>1e-13)out.push(greatArc(ends[0],h,max));
 return out;
}
export function angularWindow(poly,n){
 const vv=poly.map(unit),axis=vv.reduce((q,p)=>q.map((x,k)=>x+p[k]),[0,0,0]),out=[n];
 for(const [j,u]of vv.entries()){
  const c=cross(u,vv[(j+1)%vv.length]);if(length(c)<1e-14)continue;
  const h=unit(c);out.push(dot(axis,h)>=0?h:h.map(x=>-x));
 }return out;
}
export function curvedWindowMoments(arcs,window,n){
 if(arcs===null)throw Error('An exterior point is required to construct a silhouette');
 for(const h of window){arcs=clipArcs(arcs,h);if(!arcs.length)break;}
 return arcMoments(arcs,n);
}
export function arcMoments(arcs,n){
 const area=[0,0,0],M=linearMoments(n);
 for(const g of arcs){
  const {v,a,b,c,s,l,r}=g,d=r-l,X=Math.sin(r)-Math.sin(l),Y=Math.cos(l)-Math.cos(r);
  for(let k=0;k<3;k++)area[k]+=.5*(v[k]*s*s*d-s*c*(a[k]*X+b[k]*Y));
  if(c===0)M.geodesic(arcAt(g,l),arcAt(g,r),v,d);else M.small(v,a,b,c,s,l,r);
 }
 const {first,solidAngle}=M.finish();return {mass:dot(n,area)/Math.PI,area,first,solidAngle,arcs:arcs.length};
}
