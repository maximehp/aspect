// Integrate the strongest participating sheet in each incident direction.
// In tangent slopes every finite sheet is a true polygon. Subtract nearer
// (higher weight) domains before integrating. All shared internal edges cancel.
import {linearMoments} from './spherical-linear.mjs';
const det=(a,b)=>a[0]*b[1]-a[1]*b[0],sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const unit=a=>{const s=Math.hypot(...a);return a.map(x=>x/s);};
function subtract(poly,mask){
 let inside=poly;const pieces=[];
 for(let j=0;j<mask.length;j++){
  const a=mask[j],b=mask[(j+1)%mask.length],d=sub(b,a);
  const height=inside.map(p=>{const q=sub(p,a),s=det(d,q),eps=32*Number.EPSILON*(Math.abs(d[0]*q[1])+Math.abs(d[1]*q[0])+1);return Math.abs(s)<=eps?0:s;});
  if(height.every(v=>v>=0))continue;
  if(height.every(v=>v<=0))return [poly];
  const keep=[],outside=[];
  for(let k=0;k<inside.length;k++){
   const p=inside[k],i=(k+1)%inside.length,H=height[k],K=height[i];
   if(H>=0)keep.push(p);if(H<=0)outside.push(p);
   if(H*K<0){const f=H/(H-K),s=p.map((x,l)=>x+f*(inside[i][l]-x));keep.push(s);outside.push(s);}
  }
  if(outside.length>=3)pieces.push(outside);inside=keep;
 }return pieces;
}
export function sheetAperture(model,u,v,first=false){
 const p=model.xAxis.map((a,k)=>a*u+model.yAxis[k]*v),groups=model.polys.map(f=>({weight:f.weight,P:f.points.map(q=>[(q[0]-p[0])/f.h,(q[1]-p[1])/f.h])})).sort((a,b)=>b.weight-a.weight);
 const mom=first?linearMoments([0,0,1]):null;let mass=0;
 for(const [i,{P,weight}]of groups.entries()){
  let polys=[P];for(let j=0;j<i&&polys.length;j++)polys=polys.flatMap(s=>subtract(s,groups[j].P));
  for(const poly of polys){
   // Closing edges can be tiny after subtracting a coincident footprint.
   const dirs=poly.map(q=>unit([q[0],q[1],1]));
   for(let j=0;j<dirs.length;j++){
    const a=dirs[j],b=dirs[(j+1)%dirs.length],g=[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],s=Math.hypot(...g);
    if(!s)continue;const theta=Math.atan2(s,a[0]*b[0]+a[1]*b[1]+a[2]*b[2]);mass+=weight*g[2]*theta/s;
    if(mom)mom.geodesic(a,b,g.map(x=>x/s),theta,weight);
   }
  }
 }
 const m=Math.min(1,Math.max(0,mass/(2*Math.PI)));return first?{mass:m,first:mom.finish().first}:m;
}
