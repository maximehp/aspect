// Pull a target edge into the virtual space behind a finite mirror. The
// supporting planes contain a mirror edge and touch the observer sphere.
// A continuation from anywhere on the sphere through the mirror remains
// inside every half-space beyond the mirror.
import {along,cross,dot,minus,plus,reflect,times,unit} from './region-geometry.js';
export function reflectedApertureCone(ball,mirror,work){
  const planes=[],eye=minus(ball.c,mirror.c),normal=unit(mirror.n),side=dot(eye,normal);
  if(Math.abs(side)>ball.r)planes.push([times(normal,-Math.sign(side)),mirror.c]);
  for(let i=0;i<mirror.v.length;i++){
    const a=mirror.v[i],b=mirror.v[(i+1)%mirror.v.length],u=unit(minus(b,a)),q=minus(ball.c,a);
    const radial=along(q,u,-dot(u,q)),distance=Math.hypot(...radial);if(distance<=ball.r)continue;
    const v=times(radial,1/distance),w=cross(u,v),cos=-ball.r/distance;
    for(const sign of [-1,1]){
      const n=along(times(v,cos),w,sign*Math.sqrt(1-cos*cos));
      if(mirror.v.every(p=>dot(n,minus(p,a))>=-1e-7))planes.push([n,a]);
    }
  }
  const fold=p=>plus(mirror.c,reflect(minus(p,mirror.c),normal));
  return (p,q)=>{
    work.glassPathReconstructions+=2;
    work.virtualMirrorVertices=(work.virtualMirrorVertices??0)+2;
    const a=fold(p),d=minus(fold(q),a);let lo=0,hi=1;
    for(const [n,c] of planes){
      const h=dot(n,minus(a,c))+2e-6,slope=dot(n,d);
      if(h<0 && h+slope<0)return;
      if(slope>0)lo=Math.max(lo,-h/slope);
      if(slope<0)hi=Math.min(hi,-h/slope);
      if(lo>=hi)return;
    }
    return [along(a,d,lo),along(a,d,hi)];
  };
}
