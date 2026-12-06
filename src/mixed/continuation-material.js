// Construct the map from a continuous view patch, through its named
// interfaces, into a receiving material plane. A boundary in that plane
// pulls back to an optical incidence curve on the film.
import {dot,minus,times,plus,along,cross,unit,reflect,nearestSurface} from './region-geometry.js';
const rayAt=(basis,uv)=>unit(plus(along(basis.d,basis.r,uv[0]),times(basis.v,uv[1])));
function continuation(s,n,d,side){
  const reflected=reflect(d,n);
  if(s.kind===1)return [[0,reflected,Math.max(...s.mat.slice(0,3))]];
  n=times(n,1-2*side);const eta=s.kind===4||!side?1/s.mat[3]:s.mat[3];
  const cos=Math.max(0,Math.min(1,-dot(n,d))),sin2=eta*eta*(1-cos*cos);
  if(sin2>=1)return side && s.r>0?[]:[[0,reflected,1]];
  const ct=Math.sqrt(1-sin2),rs=(eta*cos-ct)/(eta*cos+ct),rp=(cos-eta*ct)/(cos+eta*ct);
  let R=.5*(rs*rs+rp*rp);
  if(s.kind===4){R=2*R/(1+R);return [[0,reflected,R],[1,d,(1-R)*Math.max(...s.mat.slice(0,3))]];}
  return [[0,reflected,R],[1,along(times(d,eta),n,eta*cos-ct),eta*eta*(1-R)]];
}
export function materialPaths(shapes,basis,uv,work){
  const result=[];
  function visit(p,d,owner,steps,weight,bent){
    const h=nearestSurface(shapes,p,d,owner,work),s=shapes[h.id];if(!s)return;
    const q=along(p,d,h.t);
    if(![1,3,4].includes(s.kind)){
      if(bent && !s.r && [0,2].includes(s.kind))result.push({s,p:q,d,side:h.side,steps,weight});
      return;
    }
    work.glassPathReconstructions++;
    for(const [branch,ray,power] of continuation(s,h.n,d,h.side)){
      if(weight*power<.04)continue;
      const loop=steps.some(v=>v.s===s && v.branch===branch && dot(v.d,d)>.999999999 && Math.hypot(...minus(v.p,p))<1e-7);
      if(loop)continue;
      visit(q,ray,h.id,[...steps,{s,p,d,branch,side:h.side,face:h.face}],weight*power,bent||s.kind===3||steps.length>0);
    }
  }
  visit(basis.p,rayAt(basis,uv),-1,[],1,false);return result;
}
export function materialPoint(path,basis,uv,work){
  let p=basis.p,d=rayAt(basis,uv);
  for(const step of path.steps){
    const s=step.s;let t,n=s.n;
    work.glassPathReconstructions++;work.materialCurveProjections=(work.materialCurveProjections??0)+1;
    if(s.r>0){
      const q=minus(p,s.c),v=cross(q,d),disc=s.r*s.r-dot(v,v);if(disc<0)return null;
      t=step.face===-4?-2*dot(q,d):-dot(q,d)+(step.face===-2?-1:1)*Math.sqrt(disc);
      n=unit(along(q,d,t));
    }else if(!s.r)t=dot(n,minus(s.c,p))/dot(n,d);
    else return null;
    if(!Number.isFinite(t) || t < -1e-6)return null;
    const branch=continuation(s,n,d,step.side).find(b=>b[0]===step.branch);if(!branch)return null;
    p=along(p,d,t);d=branch[1];
  }
  const t=dot(path.s.n,minus(path.s.c,p))/dot(path.s.n,d);
  return !Number.isFinite(t)||t<0?null:along(p,d,t);
}

// Retain only the actual segment inside the receiving surface. The camera
// may see the same segment through several different dielectric branches.
export function materialCurveOverlay(basis,shapes,events,material,work,fieldCache={}){
  const bySurface=fieldCache.materialEdges??=new Map();
  function geometry(s){
    if(bySurface.has(s.i))return bySurface.get(s.i);
    const omit=s.n.map(Math.abs).indexOf(Math.max(...s.n.map(Math.abs))),u=(omit+1)%3,v=(omit+2)%3,list=[];
    for(const [a,b,priority] of [...events(s),...material.segments(s)]){
      let lo=0,hi=1;
      for(let i=0;i<s.v.length && hi>lo;i++){
        const n=s.sides[i],ha=dot(n,minus(a,s.v[i])),hb=dot(n,minus(b,s.v[i]));
        if(ha<0&&hb<0){hi=-1;break;}
        if(ha*hb<0){const t=ha/(ha-hb);if(ha<0)lo=Math.max(lo,t);else hi=Math.min(hi,t);}
      }
      if(hi<=lo)continue;
      const d=minus(b,a),A=along(a,d,lo),B=along(a,d,hi),dx=B[u]-A[u],dy=B[v]-A[v],len=Math.hypot(dx,dy);
      if(len<1e-7)continue;
      list.push({a:A,b:B,u,v,x:-dy/len,y:dx/len,priority,
        lo:[Math.min(A[u],B[u]),Math.min(A[v],B[v])],hi:[Math.max(A[u],B[u]),Math.max(A[v],B[v])]});
    }
    function tree(edges){
      if(!edges.length)return null;
      const lo=[Infinity,Infinity],hi=[-Infinity,-Infinity];
      for(const e of edges)for(let k=0;k<2;k++){lo[k]=Math.min(lo[k],e.lo[k]);hi[k]=Math.max(hi[k],e.hi[k]);}
      if(edges.length<=16)return {lo,hi,edges};
      const k=Number(hi[1]-lo[1]>hi[0]-lo[0]),m=edges.length>>1;
      edges.sort((a,b)=>a.lo[k]+a.hi[k]-b.lo[k]-b.hi[k]);
      return {lo,hi,left:tree(edges.slice(0,m)),right:tree(edges.slice(m))};
    }
    const t={tree:tree(list),u,v};bySurface.set(s.i,t);return t;
  }
  const evalEdge=(p,e)=>e.x*(p[e.u]-e.a[e.u])+e.y*(p[e.v]-e.a[e.v]);
  function cut(poly,line){
    const a=[],b=[];
    for(let i=0;i<poly.length;i++){
      const p=poly[i],q=poly[(i+1)%poly.length],u=line(p),v=line(q);
      if(u>=0)a.push(p);if(u<=0)b.push(p);
      if(u*v<0){const m=along(p,minus(q,p),u/(u-v));a.push(m);b.push(m);}
    }
    return [a,b];
  }
  const result=[];
  function split(cell,level){
    const poly=cell.poly,c=times(poly.reduce(plus,[0,0]),1/poly.length);
    if(!cell.curved || level>=3){result.push(cell);return;}
    const paths=materialPaths(shapes,basis,c,work);
    let best=null,score=0;
    for(const path of paths){
      const g=geometry(path.s);if(!g.tree)continue;
      const vertices=poly.map(p=>materialPoint(path,basis,along(p,minus(c,p),.00001),work));
      if(vertices.some(p=>p===null))continue;
      const lo=[g.u,g.v].map(k=>Math.min(...vertices.map(p=>p[k]))),hi=[g.u,g.v].map(k=>Math.max(...vertices.map(p=>p[k])));
      const meets=o=>!(o.hi[0]<lo[0]||o.hi[1]<lo[1]||o.lo[0]>hi[0]||o.lo[1]>hi[1]);
      function visit(node){
        if(!meets(node))return;
        if(!node.edges){visit(node.left);visit(node.right);return;}
        for(const e of node.edges){
          if(!meets(e))continue;
          const z=vertices.map(p=>evalEdge(p,e)),w=Math.min(-Math.min(...z),Math.max(...z))*e.priority*path.weight;
          if(w<=Math.max(score,.00015))continue;
          const pairs=[];
          for(let i=0;i<poly.length;i++){
            const j=(i+1)%z.length;if(z[i]*z[j]<0)pairs.push([i,j]);
          }
          if(pairs.length!==2)continue;
          // Reject the infinite line if its crossing of this patch lies
          // beyond both ends of the finite material edge.
          const dim=e.hi[0]-e.lo[0]>e.hi[1]-e.lo[1]?0:1,k=dim===0?g.u:g.v;
          const hits=pairs.map(([i,j])=>vertices[i][k]+z[i]/(z[i]-z[j])*(vertices[j][k]-vertices[i][k]));
          if(Math.max(...hits)<e.lo[dim]||Math.min(...hits)>e.hi[dim])continue;
          score=w;best={e,pairs,z,path};
        }
      }
      work.materialBoundaryQueries=(work.materialBoundaryQueries??0)+1;visit(g.tree);
    }
    if(!best){result.push(cell);return;}
    const {e,pairs,z,path}=best;
    const hits=pairs.map(([i,j])=>{
      let a=poly[i],b=poly[j],x=z[i],y=z[j];
      for(let n=0;n<6;n++){
        const mid=along(a,minus(b,a),Math.max(.08,Math.min(.92,x/(x-y))));
        const p=materialPoint(path,basis,mid,work);if(!p)break;
        const t=evalEdge(p,e);if(Math.abs(t)<1e-8)return mid;
        if(x*t>0){a=mid;x=t;}else{b=mid;y=t;}
      }
      return along(a,minus(b,a),x/(x-y));
    });
    const [a,b]=hits,dx=b[0]-a[0],dy=b[1]-a[1];if(Math.hypot(dx,dy)<1e-7){result.push(cell);return;}
    const polygons=cut(poly,p=>dx*(p[1]-a[1])-dy*(p[0]-a[0])).filter(p=>p.length>=3);
    if(polygons.length<2){result.push(cell);return;}
    work.materialCurveSplits=(work.materialCurveSplits??0)+1;
    for(const p of polygons)split({...cell,poly:p},level+1);
  }
  return rows=>{for(const r of rows)split(r,0);return result;};
}
