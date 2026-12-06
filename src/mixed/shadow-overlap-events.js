// Two silhouettes can change their visible union when a vertex of one
// projects onto the finite edge of the other. In world space the receiver
// then lies in their common plane. Restrict the incidence segment to the
// receiving surface, the finite source, the gate, and both hull silhouettes.
import {dot,cross,minus,along} from './region-geometry.js';
const front=(f,p)=>f[0]*p[0]+f[1]*p[1]+f[2]*p[2]>f[3]+1e-7;
function silhouette(body,receiver){
  if(!body.r){
    const edges=body.v.map((a,k)=>({a,b:body.v[(k+1)%body.v.length]}));
    return {body,edges,points:body.v.map((q,k)=>({q,incident:[edges[k],edges[(k+edges.length-1)%edges.length]]}))};
  }
  const flags=body.faces.map(f=>{
    const v=receiver.v.map(p=>front(f,p));return v.every(Boolean)?1:v.some(Boolean)?2:0;
  });
  const edges=body.edges.filter(e=>flags[e.left]===2 || flags[e.right]===2 || flags[e.left]!==flags[e.right]);
  const points=new Map();
  for(const e of edges)for(const q of [e.a,e.b]){
    const key=q.join('/');if(!points.has(key))points.set(key,{q,incident:[]});points.get(key).incident.push(e);
  }
  return {body,edges,points:[...points.values()]};
}
const active=(body,e,p)=>!body.r || front(body.faces[e.left],p)!==front(body.faces[e.right],p);
const adjacent=(body,e)=>body.r?[body.faces[e.left],body.faces[e.right]]:[];
function section(poly,q,n){
  const h=poly.map(p=>dot(n,minus(p,q)));
  if(Math.min(...h)>=-1e-11 || Math.max(...h)<=1e-11)return null;
  const out=[];
  for(let i=0;i<poly.length;i++){
    const j=(i+1)%poly.length;
    if(h[i]===0)out.push(poly[i]);
    if(h[i]*h[j]<0)out.push(along(poly[i],minus(poly[j],poly[i]),h[i]/(h[i]-h[j])));
  }
  return out.length===2?out:null;
}
function inside(sheet,q){
  return sheet.sides.every((n,i)=>dot(n,minus(q,sheet.v[i]))>=-1e-7);
}
// An emitting face can also occlude another finite emitter. The topology
// of their projected quadrilaterals changes on these vertex/edge planes.
// Include the extensions of the edges: intermediate vertices of the
// source's clipping expression can change even when its final area agrees.
export function sourceSheetEvents(receiver,lamp,sheets,work){
  const segments=[],seen=new Set();
  for(const s of sheets){
    if(s===lamp || s===receiver || s.r || !s.emissive)continue;
    for(const [vertices,edges] of [[s.v,lamp.v],[lamp.v,s.v]]){
      for(const q of vertices)for(let j=0;j<edges.length;j++){
        work.pairReceiverClips=(work.pairReceiverClips??0)+1;
        const n=cross(minus(edges[j],q),minus(edges[(j+1)%edges.length],q));
        const ends=section(receiver.v,q,n);if(!ends)continue;
        const key=ends.map(p=>p.map(x=>Math.round(x*1e8)).join()).sort().join('/');
        if(!seen.has(key)){seen.add(key);segments.push([...ends,1]);}
      }
    }
  }
  return segments;
}
export function shadowOverlapEvents(receiver,shapes,gate,lamp,work){
  const receiverSide=gate?Math.sign(dot(gate.n,minus(receiver.c,gate.c))):1;
  if(!receiverSide)return [];
  const bodies=shapes.filter(s=>s.r<0 && (!gate||s.vertices.some(v=>receiverSide*dot(gate.n,minus(v,gate.c))<0)))
    .map(s=>silhouette(s,receiver));
  const lightHull=silhouette(lamp,receiver),apertures=[lightHull];
  const pairs=bodies.flatMap(a=>bodies.filter(b=>b!==a).map(b=>[a,b,.7]));
  if(gate){
    const gateHull=silhouette(gate,receiver);apertures.push(gateHull);
    pairs.push([lightHull,gateHull,2],[gateHull,lightHull,2]);
  }
  for(const s of shapes){
    if(s===receiver || s===lamp || s===gate || s.r>0)continue;
    if(!s.r && Math.abs(dot(s.n,receiver.n))>.9999999 && Math.abs(dot(s.n,minus(s.c,receiver.c)))<1e-7)continue;
    const b=bodies.find(t=>t.body===s)??silhouette(s,receiver);
    for(const aperture of apertures){
      pairs.push([b,aperture,1],[aperture,b,1]);
    }
  }
  return restrictedEvents(receiver,gate,lamp,pairs,apertures,work);
}

// A body in front of a window can cross a different body's shadow behind
// the glass. The material cell supplies the two actual partial masks.
export function maskPairEvents(receiver,first,second,gate,lamp,work,hullEdge,sheetEdge){
  function local(body,[p,q]){
    const s=silhouette(body,receiver),same=(a,b)=>a.every((v,k)=>Math.fround(v)===b[k]);
    const edge=s.edges.find(e=>(same(e.a,p)&&same(e.b,q)) || (same(e.a,q)&&same(e.b,p)));
    if(!edge)return;
    return {body,edges:[edge],points:s.points.filter(v=>same(v.q,p) || same(v.q,q))};
  }
  const a=hullEdge?local(first,hullEdge):silhouette(first,receiver);
  const b=sheetEdge?local(second,sheetEdge):silhouette(second,receiver);
  if(!a || !b)return [];
  const apertures=[{body:lamp},{body:gate}];
  return restrictedEvents(receiver,gate,lamp,[[a,b,1],[b,a,1]],apertures,work);
}
function restrictedEvents(receiver,gate,lamp,pairs,apertures,work){
  const result=[],seen=new Set();
  for(const [A,B,weight] of pairs){
    work.lightingBlockerSearches++;work.lightingBlockerCandidates++;
    for(const {q,incident} of A.points){
      const gates=apertures.flatMap(({body:s})=>s.v.map((p,i)=>cross(minus(p,q),minus(s.v[(i+1)%s.v.length],q))));
      for(const e of B.edges){
        work.pairReceiverClips=(work.pairReceiverClips??0)+1;
        const edge=minus(e.b,e.a),plane=cross(minus(e.a,q),edge),ends=section(receiver.v,q,plane);
        if(!ends)continue;
        const [start,end]=ends,difference=minus(end,start),breaks=[0,1];
        function event(x,y){if(x*y<0)breaks.push(x/(x-y));}
        const startQ=minus(start,q),endQ=minus(end,q);
        for(const axis of [cross(plane,minus(e.a,q)),cross(plane,minus(e.b,q)),...gates])
          event(dot(axis,startQ),dot(axis,endQ));
        for(const face of new Set([...incident.flatMap(e=>adjacent(A.body,e)),...adjacent(B.body,e)])){
          const height=p=>face[0]*p[0]+face[1]*p[1]+face[2]*p[2]-face[3]-1e-7;
          event(height(start),height(end));
        }
        breaks.sort((a,b)=>a-b);
        for(let i=1;i<breaks.length;i++){
          const lo=breaks[i-1],hi=breaks[i];if(hi-lo<1e-10)continue;
          const p=along(start,difference,(lo+hi)/2),d=minus(q,p);
          if(!active(B.body,e,p)||!incident.some(k=>active(A.body,k,p)))continue;
          const den=dot(cross(d,edge),plane);
          if(Math.abs(den)<1e-16)continue;
          const a=minus(e.a,p),edgeT=dot(cross(a,d),plane)/den,rayT=dot(cross(a,edge),plane)/den;
          if(edgeT < -1e-7 || edgeT>1+1e-7 || rayT<=0)continue;
          const lightT=dot(lamp.n,minus(lamp.c,p))/dot(lamp.n,d);
          if(lightT+1e-7<Math.max(1,rayT)||!inside(lamp,along(p,d,lightT)))continue;
          if(gate){
            const gateT=dot(gate.n,minus(gate.c,p))/dot(gate.n,d);
            if(gateT<0||gateT>lightT+1e-7||!inside(gate,along(p,d,gateT)))continue;
          }
          const a0=along(start,difference,lo),a1=along(start,difference,hi);
          const key=[a0.map(v=>Math.round(v*1e7)).join(),a1.map(v=>Math.round(v*1e7)).join()].sort().join('/');
          if(!seen.has(key)){seen.add(key);result.push([a0,a1,weight]);}
        }
      }
    }
  }
  work.pairIncidenceSegments=(work.pairIncidenceSegments??0)+result.length;
  return result;
}
