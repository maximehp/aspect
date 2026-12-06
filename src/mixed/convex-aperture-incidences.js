// A face of a convex projected mask changes where an authored corner lies
// on the plane through another projected edge and the receiver. Include
// extensions of the edges, since a clipping history can change there before
// the final finite contour does. Restrict each section again at its material
// cell, which already names the participating obstruction.
import {dot,cross,minus,along,times} from './region-geometry.js';
import {filmBounds,segmentLookup} from './film-segments.js';

export function convexApertureIncidences(receiver,blocker,lamp,gate,work,facesOnly=false){
  const k=receiver.n.map(Math.abs).indexOf(Math.max(...receiver.n.map(Math.abs))),x=(k+1)%3,y=(k+2)%3;
  const segments=[],seen=new Set();
  function section(origin,normal){
    work.pairReceiverClips=(work.pairReceiverClips??0)+1;
    const h=receiver.v.map(q=>dot(normal,minus(q,origin)));
    if(Math.min(...h)>=0 || Math.max(...h)<=0)return;
    const ends=[];
    for(let i=0;i<h.length;i++){
      const j=(i+1)%h.length;
      if(h[i]===0)ends.push(receiver.v[i]);
      if(h[i]*h[j]<0)ends.push(along(receiver.v[i],minus(receiver.v[j],receiver.v[i]),h[i]/(h[i]-h[j])));
    }
    if(ends.length!==2)return;
    const key=ends.map(p=>[p[x],p[y]].map(v=>Math.round(v*1e8)).join(',')).sort().join('/');
    if(seen.has(key))return;seen.add(key);
    segments.push({ends,box:filmBounds(ends.map(p=>[p[x],p[y]]))});
  }
  function boundary(s){
    if(!s.r)return {points:s.v,edges:s.v.map((a,i)=>[a,s.v[(i+1)%s.v.length]])};
    const flags=s.faces.map(f=>receiver.v.map(p=>dot(f.slice(0,3),p)>f[3]+1e-7));
    const edges=s.edges.filter(e=>flags[e.left].some(a=>flags[e.right].some(b=>a!==b))).map(e=>[e.a,e.b]);
    return {edges,points:[...new Map(edges.flat().map(q=>[q.join(','),q])).values()]};
  }
  if(blocker.r<=0){
    if(!facesOnly){
      const body=boundary(blocker),apertures=[boundary(lamp)];
      if(gate)apertures.push(boundary(gate));
      for(const other of apertures)for(const [a,b] of [[body,other],[other,body]]){
        for(const q of a.points)for(const [v,w] of b.edges)section(q,cross(minus(v,q),minus(w,q)));
      }
    }
    if(blocker.r<0)for(const f of blocker.faces){
      const n=f.slice(0,3);section(times(n,(f[3]+1e-7)/dot(n,n)),n);
    }
  }
  const lookup=segmentLookup(segments);
  return bounds=>lookup(bounds).map(s=>s.ends);
}
