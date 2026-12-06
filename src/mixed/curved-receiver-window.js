import {strictConvexSheet,convexSourceWindow} from './convex-source-window.js';
import {pencilEnvelope,outsideEnvelope} from './pencil-envelope.js';
import {along,cross,dot,minus,times} from './region-geometry.js';

// Every exterior point on a convex receiver sees other bodies through the
// same geometric edge operands. Its varying material normal supplies one
// additional clipping plane on the source. Interior half-directions have
// zero direct diffuse supply.
export function receiverBounds(s){
  return Array.from({length:8},(_,i)=>s.lo.map((v,k)=>(i>>k)&1?s.hi[k]:v));
}
export function curvedReceiverWindow(s,side,lamp,gate,shapes,work){
  const R=receiverBounds(s),empty={receiver:s,anchor:lamp,lamp,gate,n:[0,0,0],edges:[],lines:[],blockers:[]};
  if(side)return empty;
  const h=R.map(p=>dot(lamp.n,minus(p,lamp.c)));
  if(Math.max(...h)<=0)return empty;
  if(Math.min(...h)<=0)return;
  if(gate){
    const a=R.map(p=>dot(gate.n,minus(p,gate.c))),b=lamp.v.map(p=>dot(gate.n,minus(p,gate.c)));
    if(Math.min(...a,...b)>1e-6 || Math.max(...a,...b)< -1e-6)return empty;
    return;
  }
  const cone=pencilEnvelope([...R,...lamp.v]),sense=Math.sign(dot(cross(minus(lamp.v[1],lamp.v[0]),minus(lamp.v[3],lamp.v[0])),minus(lamp.c,s.c)));
  const fixed=[[1,0,0],[-1,0,1],[0,1,0],[0,-1,1]];
  const lines=fixed.map(c=>({c:[c,[0,0,0],[0,0,0]]}));lines.push({horizon:true});
  const groups=[{id:-1,ids:[0,1,2,3,4]}];
  for(const b of shapes){
    if(b===s || b===lamp || outsideEnvelope(b,cone))continue;
    // Handle only blockers fully in front of the emitter. An intersecting
    // sheet can be clipped once in world space.
    let vertices=b.v;
    const z=b.vertices.map(q=>dot(lamp.n,minus(q,lamp.c)));
    if(Math.max(...z)<=0)continue;
    if(Math.min(...z)<0){
      if(b.r)return;
      vertices=[];
      for(const [i,p] of b.v.entries()){
        const j=(i+1)%b.v.length;
        if(z[i]>=0)vertices.push(p);
        if((z[i]<0)!==(z[j]<0))vertices.push(along(p,minus(b.v[j],p),z[i]/(z[i]-z[j])));
      }
      if(vertices.length<3)continue;
    }
    const ids=[];
    function edge(a,b,sign,guards=[]){
      ids.push(lines.length);lines.push({worldEdge:{a,e:minus(b,a),sign,guards}});
    }
    if(b.r>0){
      for(let arc=0;arc<24;arc++){ids.push(lines.length);lines.push({ball:b,arc});}
    }else if(b.r===0){
      const d=R.map(p=>dot(b.n,minus(p,b.c))),lo=Math.min(...d),hi=Math.max(...d);
      // Coplanar launch has no positive-distance intersection. A receiver
      // spanning the backing plane needs two distinct shadow groups.
      for(const sign of [-1,1]){
        if(sign>0?hi<=0:lo>=0)continue;
        const keys=[];
        for(const [j,p] of vertices.entries()){edge(p,vertices[(j+1)%vertices.length],-sign);keys.push(ids.pop());}
        if(sign>0?lo<=0:hi>=0){
          const normal=times(b.n,sign);keys.push(lines.length);
          lines.push({sheetGuard:[...normal,-dot(normal,b.c)]});
        }
        groups.push({id:b.i,ids:keys,cyclic:vertices===b.v && strictConvexSheet(b) && keys.length===b.v.length && (lo>1e-6 || hi< -1e-6)});
      }
      continue;
    }else{
      const faces=b.faces.map(f=>{
        const normal=f.slice(0,3),d=R.map(p=>dot(normal,p)-f[3]);
        return {law:[...normal,-f[3]],lo:Math.min(...d),hi:Math.max(...d)};
      });
      for(const e of b.edges)for(const sign of [1,-1]){
        const inner=faces[sign>0?e.right:e.left],outer=faces[sign>0?e.left:e.right];
        if(inner.hi<=0 || outer.lo>0)continue;
        const guards=[];
        if(inner.lo<=0)guards.push(inner.law);
        if(outer.hi>0)guards.push(outer.law.map(x=>-x));
        edge(e.a,e.b,sign,guards);
      }
      if(!ids.length)return;
    }
    groups.push({id:b.i,ids,cyclic:b.r>0});
  }
  const w=convexSourceWindow(lines,groups,s,[0,0,0],lamp,null,lamp,sense,work);
  if(w)w.curved=true;
  return w;
}
