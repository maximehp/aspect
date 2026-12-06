// Coplanar glazing and an opaque reveal can share a finite edge. A curved
// view of the edge is particularly sensitive to float32 projection. On both
// sides prepare the pane continuation and the opaque material. The original
// material-side predicate selects the drawing at the projected point.
import {dot,minus,along,unit} from './region-geometry.js';

export function glazingRims(shapes){
  const pairs=new Map();
  for(const pane of shapes.filter(s=>s.kind===4 && !s.r && !s.contactLinks.length)){
    for(const wall of shapes){
      if(wall.r || wall.kind!==0 || wall.nd!==1 || wall.emissive || wall.contactLinks.length)continue;
      if(!wall.n.every((x,i)=>x===pane.n[i]) || !wall.n.every((x,k)=>x===0 || wall.c[k]===pane.c[k]))continue;
      for(let j=0;j<pane.v.length;j++)for(let i=0;i<wall.v.length;i++){
        const u=pane.sides[j],v=wall.sides[i];
        if(dot(u,v)>-1+1e-7)continue;
        const a=pane.v[j],b=pane.v[(j+1)%pane.v.length],c=wall.v[i],d=wall.v[(i+1)%wall.v.length];
        if(dot(u,minus(c,a))!==0 || dot(u,minus(d,a))!==0)continue;
        const axis=unit(minus(b,a)),length=dot(minus(b,a),axis);
        const h=dot(minus(c,a),axis),k=dot(minus(d,a),axis);
        const lo=Math.max(0,Math.min(h,k)),hi=Math.min(length,Math.max(h,k));
        if(hi-lo<1e-7)continue;
        const band=Math.min(hi-lo,...[pane,wall].map(s=>Math.max(...s.v.map(p=>Math.abs(dot(u,minus(p,a)))))))/32;
        const pair={pane,wall,a,axis,lo,hi,band,u,edge:pane.i<wall.i?j:i};
        for(const s of [pane,wall]){
          if(!pairs.has(s))pairs.set(s,[]);
          pairs.get(s).push(pair);
        }
      }
    }
  }
  return (s,p,d,t,owner)=>{
    if(!pairs.has(s) || owner<0)return;
    const q=along(p,d,t);
    let best,distance=Infinity;
    for(const pair of pairs.get(s)){
      if(pair.wall.i===owner || pair.pane.i===owner)continue;
      const v=minus(q,pair.a),h=Math.abs(dot(pair.u,v)),x=dot(pair.axis,v);
      if(h>=distance || h>pair.band || x<=pair.lo+pair.band || x>=pair.hi-pair.band)continue;
      best=pair;distance=h;
    }
    return best;
  };
}
