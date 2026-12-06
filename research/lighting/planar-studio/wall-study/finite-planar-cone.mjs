// Cosine mass and first directional moment of a finite parallelogram above an
// arbitrary receiver horizon. Clip the planar vertices before normalizing them.
import {dot,cross,sub,unit} from '../../../../src/cpu-geometry.js';import {linearMoments} from './spherical-linear.mjs';
export function planarCone(face,p,n){
 const d=sub(face.center,p),winding=dot(cross(face.axisU,face.axisV),d);
 if(!winding)return {mass:0,first:[0,0,0],solidAngle:0};
 const shape=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([u,v])=>d.map((z,k)=>z+u*face.axisU[k]+v*face.axisV[k]));
 if(winding<0)shape.reverse();const poly=[];
 for(const [i,u]of shape.entries()){
  const v=shape[(i+1)%shape.length],a=dot(n,u),b=dot(n,v);if(a>=0)poly.push(u);
  if(a*b<0)poly.push(u.map((z,k)=>z+(v[k]-z)*a/(a-b)));
 }
 if(poly.length<3)return {mass:0,first:[0,0,0],solidAngle:0};
 const V=poly.map(unit),m=linearMoments(n);let mass=0;
 for(const [i,u]of V.entries()){
  const v=V[(i+1)%V.length],axis=cross(u,v),s=Math.hypot(...axis);
  if(s===0)continue;const theta=Math.atan2(s,dot(u,v)),normal=axis.map(z=>z/s);
  mass+=theta*dot(n,normal);m.geodesic(u,v,normal,theta);
 }
 return {mass:mass/(2*Math.PI),...m.finish()};
}
