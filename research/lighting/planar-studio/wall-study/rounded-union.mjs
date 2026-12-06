// Exact boundary decomposition of a finite angular polygon minus the union
// of known foreground rounded solids. Interior tests classify arrangement
// cells only. No cosine directions are sampled to evaluate the integral.
import {dot,cross,unit,sub} from '../../../../src/cpu-geometry.js';
import {hitRoundedBox} from '../../../../src/rounded-intersection.js';
import {arcAt,arcMoments,greatArc,angularWindow,silhouetteBoundary} from './rounded-window.mjs';
const len=a=>Math.hypot(...a),tau=2*Math.PI;
function pieces(g,cuts,keep){
 const t=[g.l,g.r];
 for(const [n,height]of cuts){
  const A=g.s*dot(n,g.a),B=g.s*dot(n,g.b),C=g.c*dot(n,g.v)-height,L=Math.hypot(A,B);
  if(L<2e-15||Math.abs(C)>L+2e-15)continue;
  const m=Math.atan2(B,A),r=Math.acos(Math.max(-1,Math.min(1,-C/L)));
  for(const z of [m-r,m+r])for(const k of [0,1,2,-1]){const a=z+k*tau;if(a>g.l+1e-13&&a<g.r-1e-13)t.push(a);}
 }
 t.sort((a,b)=>a-b);const out=[];
 for(let j=1;j<t.length;j++){const l=t[j-1],r=t[j];if(r-l>1e-13&&keep(arcAt(g,(l+r)/2)))out.push({...g,l,r});}
 return out;
}
export function angularSolid(s,p){
 const H=s.halfSize.map(x=>x-s.radius),delta=sub(s.center,p),extent=s.radius+Math.hypot(...H),dist=len(delta),arcs=silhouetteBoundary(s,p);
 return {s,p,arcs,axis:dist?unit(delta):[0,0,1],angle:dist>extent?Math.asin(extent/dist):Math.PI,contains:w=>!!hitRoundedBox(s,p,w,1e-12,Infinity)};
}
export function openAngularWindow(poly,n,solids){
 const dirs=poly.map(unit),axis=unit(dirs.reduce((x,a)=>x.map((v,k)=>v+a[k]),[0,0,0])),ang=Math.max(...dirs.map(a=>Math.acos(Math.min(1,dot(a,axis)))));
 const bound=angularWindow(poly,n),A=[],B=[],edges=[];
 for(const [i,a]of dirs.entries()){
  const b=dirs[(i+1)%dirs.length],z=cross(a,b),length=len(z);if(length<2e-15)continue;
  const normal=unit(z),theta=Math.atan2(length,dot(a,b));edges.push(dot(axis,normal)>=0?greatArc(a,normal,theta):greatArc(b,normal.map(x=>-x),theta));
 }
 const shapes=solids.filter(s=>ang>Math.PI/2||s.angle+ang>=Math.PI||dot(s.axis,axis)>=Math.cos(s.angle+ang)-4e-15);
 if(shapes.some(s=>!s.arcs))return {mass:0,first:[0,0,0],area:[0,0,0],solidAngle:0,arcs:0};
 const planes=shapes.map(s=>s.arcs.map(g=>[g.v,g.c])),cuts=planes.flat();
 for(const g of edges)A.push(...pieces(g,cuts,w=>shapes.every(s=>!s.contains(w))));
 for(const [i,s] of shapes.entries()){
  const limits=[...bound.map(h=>[h,0]),...planes.flatMap((p,j)=>j===i?[]:p)];
  for(const g of s.arcs)B.push(...pieces(g,limits,w=>bound.every(h=>dot(h,w)>=0)&&shapes.every((s,j)=>j===i||!s.contains(w))));
 }
 const a=arcMoments(A,n),b=arcMoments(B,n);
 return {mass:a.mass-b.mass,first:a.first.map((v,k)=>v-b.first[k]),area:a.area.map((v,k)=>v-b.area[k]),solidAngle:a.solidAngle-b.solidAngle,arcs:A.length+B.length};
}
export {pieces as splitCircleArc};
