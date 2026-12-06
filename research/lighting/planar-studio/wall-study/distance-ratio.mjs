// Exact stationary candidates of a quotient of two squared distances on a
// finite convex planar domain. The interior extrema lie on the line between
// the two normal projections. Each edge contributes at most two more roots.
import {dot,cross,sub} from '../../../../src/cpu-geometry.js';
function roots(a,b,c){
 if(a===0)return b===0?[]:[-c/b];
 const det=b*b-4*a*c;if(det<0)return [];
 const q=-.5*(b+(b<0?-1:1)*Math.sqrt(det));
 return q?[q/a,c/q]:[-b/(2*a)];
}
export function distanceRatio(P,d,n){
 let lo=Infinity,hi=0;
 function include(p){const v=sub(p,d),r=dot(p,p)/dot(v,v);lo=Math.min(lo,r);hi=Math.max(hi,r);}
 for(let i=0;i<P.length;i++){
  const p=P[i],e=sub(P[(i+1)%P.length],p),q=sub(p,d),a=dot(e,e),b=2*dot(p,e),c=dot(p,p),f=2*dot(q,e),g=dot(q,q);include(p);
  for(const t of roots(a*(f-b),2*a*(g-c),b*g-f*c))if(t>0&&t<1)include(p.map((v,k)=>v+t*e[k]));
 }
 const h=dot(P[0],n),s=dot(d,n),O=n.map(x=>x*h),e=d.map((x,k)=>x-s*n[k]),dist=Math.hypot(...e);
 const candidates=dist?roots(-dist,dist*dist+(s-h)**2-h*h,dist*h*h).map(t=>O.map((v,k)=>v+t*e[k]/dist)):[O];
 for(const p of candidates){
  let positive=false,negative=false;
  for(let j=0;j<P.length;j++){
   const w=dot(n,cross(sub(P[(j+1)%P.length],P[j]),sub(p,P[j])));
   positive||=w>0;negative||=w<0;
  }
  if(!(positive&&negative))include(p);
 }
 return [lo,hi];
}

