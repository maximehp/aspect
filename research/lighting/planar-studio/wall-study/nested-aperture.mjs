// Intersect a fixed, already visible angular domain with many concentric
// source levels. Only intersections with its surviving oriented boundary are
// needed for a new level. The physical blockers can overlap or form holes.
import {cross,unit,dot,sub} from '../../../../src/cpu-geometry.js';
import {projectedOpening,curvePoint,curveSpans,curveIntersections,curveFlux} from './projected-shadow.mjs';
import {angularWindow,arcAt} from './rounded-window.mjs';
const tau=2*Math.PI;
export function nestedAperture(poly,n,shadows,edgeFlux=curveFlux){
 const edges=[],base=projectedOpening(poly,n,shadows,(P,l,r,sign)=>edges.push({P,l,r,sign}),edgeFlux),full=base.mass;
 if(full<2e-15)return {full:0,cap:()=>0};
 const planes=angularWindow(poly,n),inside=w=>planes.every(k=>dot(k,w)>=-1e-14)&&!shadows.some(g=>g.containsLocal(unit(g.projection.inv(w))));
 function cap(disk){
  const g=disk.arcs[0],proj=disk.projection,angles=[0,tau];let sum=0;
  for(const {P,l,r,sign}of edges){
   const cuts=[l,r];
   // Coincident boundaries require a one-sided classification.
   if([l,(l+r)/2,r].every(t=>Math.abs(dot(g.v,unit(proj.inv(curvePoint(P,t))))-g.c)<3e-13))return Math.max(0,full-projectedOpening(poly,n,[...shadows,disk],null,edgeFlux).mass);
   for(const t of curveIntersections(P,proj,g)){
    if(t<l-4e-13||t>r+4e-13)continue;
    const w=proj.inv(curvePoint(P,t)),a=Math.atan2(dot(w,g.b),dot(w,g.a));
    angles.push(a<0?a+tau:a);if(t>l&&t<r)cuts.push(t);
   }
   cuts.sort((a,b)=>a-b);
   for(let j=1;j<cuts.length;j++){const L=cuts[j-1],R=cuts[j];if(R-L<2e-14)continue;
    if(disk.containsLocal(unit(proj.inv(curvePoint(P,(L+R)/2)))))sum+=sign*edgeFlux(P,L,R,n)[0];
   }
  }
  angles.sort((a,b)=>a-b);
  for(let i=1;i<angles.length;i++){
   const l=angles[i-1],r=angles[i];if(r-l<2e-13||!inside(unit(proj.map(arcAt(g,(r+l)/2)))))continue;
   for(const P of curveSpans({...g,l,r},proj))sum+=edgeFlux(P,-1,1,n)[0];
  }
  return Math.max(0,Math.min(full,sum/tau));
 }
 return {full,cap,clear:base.clear===true};
}
