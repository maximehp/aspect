// Across this receiver segment the meridional plane changes which two
// edges of a tetrahedron face it crosses. Trim it to directions that can
// actually travel from the sphere through the finite vertex to the target.
import {along,cross,dot,minus,times} from './region-geometry.js';

export function meridianVertexSections(axis,ball,target,points,work){
  const cuts=[],seen=new Set();
  for(const point of points){
    const radial=minus(point,ball.c),length=Math.hypot(...radial);
    if(length<ball.r-1e-7)continue;
    const normal=cross(axis,radial),n=Math.hypot(...normal);if(n<1e-10)continue;
    const outward=times(radial,1/length),meridian=times(normal,1/n),lateral=cross(meridian,outward);
    const hs=target.v.map(p=>dot(meridian,minus(p,ball.c))),slice=[];
    for(let i=0;i<target.v.length;i++){
      const j=(i+1)%target.v.length;
      if(Math.abs(hs[i])<1e-10)slice.push(target.v[i]);
      if(hs[i]*hs[j]<0)slice.push(along(target.v[i],minus(target.v[j],target.v[i]),hs[i]/(hs[i]-hs[j])));
    }
    if(slice.length!==2)continue;
    let [a,b]=slice,lo=0,hi=1;
    const sine=Math.min(1,ball.r/length),cosine=Math.sqrt(1-sine*sine);
    const faces=[outward,along(times(outward,sine),lateral,cosine),along(times(outward,sine),lateral,-cosine)];
    for(const v of faces){
      const h=dot(v,minus(a,point)),k=dot(v,minus(b,point));
      if(Math.max(h,k)<0){hi=-1;break;}
      if(h<0)lo=Math.max(lo,h/(h-k));else if(k<0)hi=Math.min(hi,h/(h-k));
    }
    if(hi<=lo)continue;
    const d=minus(b,a),seg=[along(a,d,lo),along(a,d,hi)];
    const key=seg.map(q=>q.map(v=>Math.round(v*1e7)).join('/')).sort().join(':');
    if(!seen.has(key)){seen.add(key);cuts.push(seg);}
  }
  work.dustPathReconstructions+=points.length;
  work.meridianVertexSections=(work.meridianVertexSections??0)+cuts.length;
  return cuts;
}
