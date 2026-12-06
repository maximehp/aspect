// Finite first-hit angular domains of a virtual collection of planar donors.
// Split a polygon by an entire intervening shadow cone and its depth plane.
// Exterior pieces are disjoint except at boundaries of zero solid angle.
import {dot,cross,sub} from '../../../../src/cpu-geometry.js';
import {clip,moments} from './screened-donor.mjs';
export function visiblePlanarDomains(frames,p,n,skip){
 const skipId=i=>frames[i].owner===undefined?i===skip:frames[i].owner===skip;
 const relative=frames.map(f=>{
  const v=sub(f.center,p),distance=dot(v,f.normal);
  // Authored neighbors can lie on precisely the same mathematical plane.
  // Their projected cones have zero solid angle at a receiver on that plane.
  const roundoff=24*Number.EPSILON*f.normal.reduce((a,x,k)=>a+Math.abs(x)*(Math.abs(f.center[k])+Math.abs(p[k])),0);
  const h=Math.abs(distance)<=roundoff?0:distance,pts=f.points.map(x=>sub(x,p)),sign=Math.sign(h);
  const sides=pts.map((a,i)=>{const dir=cross(a,pts[(i+1)%pts.length]);return dot(dir,v)>=0?dir:dir.map(x=>-x);});
  return {pts,h,front:clip(pts,n),planes:[[f.normal.map(x=>sign*x),Math.abs(h)],...sides.map(s=>[s,0])]};
 });
 function outside(piece,planes){
  // A separating plane excludes the entire convex polygon. This avoids
  // fragmenting disjoint supports when many independent blockers are present.
  if(planes.some(([v,b])=>piece.every(s=>dot(s,v)<=b)))return [piece];
  let left=piece;const parts=[];
  for(const [v,b]of planes){
   const vals=left.map(s=>dot(s,v)-b);
   if(vals.every(x=>x<=0))return [...parts,left];
   if(vals.every(x=>x>=0))continue;
   const o=clip(left,v.map(x=>-x),-b);if(o.length>=3)parts.push(o);
   left=clip(left,v,b);if(left.length<3)return parts;
  }return parts;
 }
 return (i,initial)=>{
  const q=relative[i];if(skipId(i)||!q.h||q.front.length<3)return [];let parts=initial?initial.map(poly=>clip(poly,n)).filter(a=>a.length>=3):[q.front];
  for(const [j,b]of relative.entries())if(j!==i&&!skipId(j)&&b.h&&b.front.length>=3)parts=parts.flatMap(a=>outside(a,b.planes));
  return parts;
 };
}
export function firstHitPieces(frames,p,n,selected){
 const view=visiblePlanarDomains(frames,p,n);return frames.map((_,i)=>selected===undefined||i===selected?view(i):[]);
}
export function firstHitMass(frames,p,n){
 const mass=firstHitPieces(frames,p,n).map(parts=>parts.reduce((sum,a)=>sum+moments(a,n,false)[0],0));
 const rest=1-mass.reduce((s,t)=>s+t,0);if(rest< -2e-7)throw Error('Overlapping first-hit masses '+rest);return [...mass,Math.max(0,rest)];
}
