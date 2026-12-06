import {along,dot,minus} from './region-geometry.js';
import {outsideEnvelope,pencilEnvelope} from './pencil-envelope.js';

// If a ray goes from A to B, reflects, then reaches C, unfolding A in B
// makes B intersect the convex hull of the image of A and the finite C.
// Discard only paths for which a separating plane proves this impossible.
export function planarReflectors(shapes,continuations,box,previous,work){
  if(!box || !continuations.size)return;
  const surfaces=[...continuations.keys()].map(id=>shapes[id]);
  const key=JSON.stringify([box.lo,box.hi,surfaces.map(s=>[s.i,s.v,s.c,s.n])]);
  if(previous?.key===key){if(work)work.reusedPlanarGraphs=(work.reusedPlanarGraphs??0)+1;return previous;}
  const edges=new Map(),pairs=[];
  for(const a of surfaces)for(const b of surfaces){
    if(a===b)continue;
    const inv=1/dot(b.n,b.n),image=a.v.map(p=>along(p,b.n,-2*inv*dot(b.n,minus(p,b.c))));
    const next=[];
    for(const c of surfaces)if(c!==b){
      if(work)work.planarPathEnvelopeTests=(work.planarPathEnvelopeTests??0)+1;
      if(!outsideEnvelope(b,pencilEnvelope([...image,...c.v])))next.push(b.i+'/'+c.i);
    }
    const pair=a.i+'/'+b.i;edges.set(pair,next);pairs.push({a:a.i,b:b.i,next});
  }
  const visiting=new Set(),depths=new Map();
  function depth(key){
    if(visiting.has(key))return Infinity;
    if(depths.has(key))return depths.get(key);
    visiting.add(key);let result=1;
    for(const next of edges.get(key))result=Math.max(result,1+depth(next));
    visiting.delete(key);depths.set(key,result);return result;
  }
  const order=1+Math.max(0,...[...edges.keys()].map(depth));
  return {key,pairs,order,lo:box.lo,hi:box.hi};
}

// Supremum-norm bound for the linear sphere -> planar reflections -> sphere
// operator alone. The refracted branch of an exterior gate has its own input.
// Unfolding a single reflection joins two radius-r balls 2h apart. Every
// returning direction lies within asin(r/h) of the reflector normal.
export function planarBallReturn(ball,shapes,continuations){
  const rows=[],panes=[...continuations.keys()].filter(i=>shapes[i].kind===4);
  for(const id of continuations.keys()){
    const s=shapes[id];
    let bound;
    if(s.kind===1)bound=s.mat.slice(0,3);
    else if(panes.length===1 && s.kind===4){
      const h=Math.abs(dot(s.n,minus(ball.c,s.c)))/Math.hypot(...s.n);
      if(h<=ball.r || s.mat[3]<1)return;
      const c=Math.sqrt(1-(ball.r/h)**2),eta=1/s.mat[3],ct=Math.sqrt(1-eta*eta*(1-c*c));
      // TE bounds both polarizations at every angle in the return cone.
      const rte=((eta*c-ct)/(eta*c+ct))**2;
      bound=Array(3).fill(2*rte/(1+rte));
    }else return;
    if(bound.some(x=>x<0 || x>1 || !Number.isFinite(x)))return;
    rows.push({id,bound});
  }
  // Every chain containing a mirror pays at least its reflectance. A chain
  // with only one pane reflects there once. All other factors are <= 1,
  // including the sum of the sphere's passive external branch weights.
  return {rows,gain:[0,1,2].map(k=>Math.max(0,...rows.map(r=>r.bound[k])))};
}
