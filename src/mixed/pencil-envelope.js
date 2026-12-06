import {cross,dot,sub as minus} from '../cpu-geometry.js';
const times=(v,s)=>[v[0]*s,v[1]*s,v[2]*s];
export function pencilEnvelope(points){
  const planes=[],seen=new Set();
  for(let i=0;i<points.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
    let n=cross(minus(points[j],points[i]),minus(points[k],points[i]));
    const len=Math.hypot(...n);if(len<1e-9)continue;n=times(n,1/len);
    const d=points.map(p=>dot(n,minus(p,points[i]))),lo=Math.min(...d),hi=Math.max(...d);
    if(lo< -1e-7 && hi>1e-7)continue;
    if(hi>1e-7)n=times(n,-1);
    const h=Math.max(...points.map(p=>dot(n,p)))+2e-5;
    const key=[...n,h].map(x=>Math.round(x*1e6)).join('/');
    if(!seen.has(key)){seen.add(key);planes.push([...n,h]);}
  }
  return planes;
}
export function outsideEnvelope(shape,hull){
  if(shape.r>0){
    // The minimum of a plane over a ball is attained along its normal.
    // Its bounding-box corner can enter a cone the sphere entirely misses.
    for(const [x,y,z,h] of hull)
      if(x*shape.c[0]+y*shape.c[1]+z*shape.c[2]-shape.r*Math.hypot(x,y,z)>h)return true;
    return false;
  }
  for(const [x,y,z,h] of hull)
    if(x*(x>=0?shape.lo[0]:shape.hi[0])+y*(y>=0?shape.lo[1]:shape.hi[1])+z*(z>=0?shape.lo[2]:shape.hi[2])>h)return true;
  return false;
}
