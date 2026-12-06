// Pull a change of visible surface behind a finite pane back through an
// incident optical pencil. Both sides name complete drawings in continuous
// film coordinates. The finite, straight transmission and planar reflection
// have different exit directions but meet the same authored aperture.
import {along,dot,minus,nearestSurface,plus,reflect,times} from './region-geometry.js';

export function paneContinuationEdges(poly, midpoint, gate, incident, shapes, work, sharedTransmission) {
  const rays=new WeakMap();
  function crossing(uv) {
    if(rays.has(uv))return rays.get(uv);
    const r=incident(uv);
    let result=null;
    if(r){
      const t=dot(gate.n,minus(gate.c,r.p))/dot(gate.n,r.d);
      if(t>2e-6 && Number.isFinite(t)){
        const q=along(r.p,r.d,t);
        if(gate.sides.every((n,k)=>dot(n,minus(q,gate.v[k]))>=-2e-7)){
          work.glassPathReconstructions++;
          result={p:q,d:r.d};
        }
      }
    }
    rays.set(uv,result);return result;
  }
  // The aperture rim has its own projected visibility edges.
  if(!crossing(midpoint))return;
  const inner=poly.map(p=>along(p,minus(midpoint,p),1e-5));
  for(const folded of [false,true]){
    if(!folded && sharedTransmission?.())continue;
    const labels=new WeakMap();
    function label(p){
      if(labels.has(p))return labels.get(p);
      const r=crossing(p);
      if(!r)return -2;
      if(folded)work.glassPathReconstructions++;
      const id=receiverLabel(nearestSurface(shapes,r.p,folded?reflect(r.d,gate.n):r.d,gate.i,work),shapes);
      labels.set(p,id);return id;
    }
    const edge=continuationBoundary(poly,midpoint,inner,label);
    if(edge)return edge;
  }
}

// Include the specific supporting face of a rounded receiver. Reaching the
// same owner can still change a plane, a cylinder or a spherical cap.
export function receiverLabel(hit,shapes){
  if(hit.id<0)return -1;
  return hit.id+shapes.length*(1+Math.max(-1,hit.face));
}

// Locate a transition between prepared receiver expressions in this pencil.
// Near a curved image the finite segment is local to the current film cell.
export function continuationBoundary(poly,midpoint,inner,label){
  const ids=inner.map(label),own=label(midpoint);
  if(ids.every(id=>id===own || id===-2))return;
  const pairs=new Map();
  function boundary(a,b,ia,ib) {
    if(ia===ib || ia===-2 || ib===-2)return;
    for(let i=0;i<16;i++){
      const m=times(plus(a,b),.5),id=label(m);
      if(id===-2)return;
      if(id===ia)a=m;
      else{b=m;ib=id;}
    }
    const key=ia<ib?ia+'/'+ib:ib+'/'+ia;
    if(!pairs.has(key))pairs.set(key,[]);
    pairs.get(key).push(times(plus(a,b),.5));
  }
  for(let j=0;j<inner.length;j++){
    const k=(j+1)%inner.length;boundary(inner[j],inner[k],ids[j],ids[k]);
  }
  if(![...pairs.values()].some(p=>p.length>=2))
    for(let j=0;j<inner.length;j++)boundary(midpoint,inner[j],own,ids[j]);
  let best=0,line;
  for(const list of pairs.values())for(let i=1;i<list.length;i++)for(let j=0;j<i;j++){
    const a=list[j],b=list[i],x=a[1]-b[1],y=b[0]-a[0],length=Math.hypot(x,y);
    if(length<=best)continue;
    const h=poly.map(p=>(x*(p[0]-a[0])+y*(p[1]-a[1]))/length);
    if(Math.min(Math.max(...h),-Math.min(...h))<=3e-7)continue;
    best=length;line=[a,b];
  }
  return line;
}
