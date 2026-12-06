import {preparedDonorGeometry} from './donor-receiver-sections.js';
// In a straight viewing pencil the active faces of a convex volume change
// across projected edges. Truncate each tetrahedron at the receiving plane
// first. Edges introduced by this truncation also change which donor ends at
// the receiver. This independent layer avoids multiplying every shadow region
// by every volume region.
import {exteriorFaceEdges} from './spherical-donor-boundary.js';
import {straightDustPencil} from './straight-dust-pencils.js';
import {dustViewChart,interiorDustChart,interiorDustDomain,visibleDustCharts} from './dust-view-chart.js';
import {dot,cross,minus,plus,times,along,unit,nearestSurface} from './region-geometry.js';
const centroid=p=>times(p.reduce(plus,[0,0]),1/p.length);
import {filmBounds as limits,intersectsBounds as meets,segmentLookup} from './film-segments.js';
function clip(poly,dist){
  const out=[];
  for(let i=0;i<poly.length;i++){
    const a=poly[i],b=poly[(i+1)%poly.length],u=dist(a),v=dist(b);
    if(u>=0)out.push(a);if(u*v<0)out.push(along(a,minus(b,a),u/(u-v)));
  }
  return out;
}
const value=(l,p)=>l[0]*p[0]+l[1]*p[1]+l[2];
export function projectedDustRegions(bank,layout,basis,shapes,initial,overlays,volume,store,work,curvedRows,fieldCache={}){
  const donors=preparedDonorGeometry(bank,layout,fieldCache),meshes=[[],[],[],[]],routes=new Map();
  work.dustProjectionClips=0;work.dustProjectionSplits=0;work.dustEventEdges=0;work.dustProjectionLeaves=0;
  if(!donors.length)return Object.assign(meshes.map(()=>new Float32Array()),{routes});
  function insidePencil(points,group){
    const end=group.s,origin=group.chart.origin??group.chart.exit??group.chart.gate;
    for(let k=0;k<3;k++){
      const lo=Math.min(end.lo[k],origin?origin.lo[k]:group.chart.view.p[k]);
      const hi=Math.max(end.hi[k],origin?origin.hi[k]:group.chart.view.p[k]);
      if(points.every(p=>p[k]<lo-1e-5)||points.every(p=>p[k]>hi+1e-5))return false;
    }
    return true;
  }
  function events(group){
    const {n,c,originSide,chart}=group,{depth,film}=chart;
    const shared=new Map(),worldEdges=new Set(),before=p=>originSide*dot(n,minus(p,c));
    for(const points of donors){
      if(!insidePencil(points,group) || points.every(q=>depth(q)<.0001)||points.every(q=>before(q)<-1e-8)||(chart.gate && points.every(q=>chart.after(q)<-1e-8)))continue;
      for(let i=0;i<4;i++){
        let face=points.filter((_,k)=>k!==i);
        if(chart.gate && !chart.gate.r){face=clip(face,chart.after);work.dustProjectionClips++;}
        face=clip(face,before);face=clip(face,p=>depth(p)-.0001);work.dustProjectionClips+=2;
        if(face.length<2)continue;
        function edge(A,B,a,b,level){
          if(!a.every(Number.isFinite)||!b.every(Number.isFinite))return;
          const box=limits([a,b]);
          const dx=b[0]-a[0],dy=b[1]-a[1],len=Math.hypot(dx,dy);if(len<1e-10)return;
          if(chart.bent && level<8){
            const mid=times(plus(A,B),.5),m=film(mid);
            const bend=Math.abs(dx*(m[1]-a[1])-dy*(m[0]-a[0]))/len;
            if(bend>3e-5){edge(A,mid,a,m,level+1);edge(mid,B,m,b,level+1);return;}
          }
          if(!meets(box,[[-1,1],[-1,1]]))return;
          const line=[-dy/len,dx/len,(dy*a[0]-dx*a[1])/len];
          const id=[...a,...b].map(n=>Math.round(n*1e5)),u=id.slice(0,2).join(),v=id.slice(2).join();
          const k=u<v?u+'/'+v:v+'/'+u;if(!shared.has(k))shared.set(k,{a,b,box,line});
        }
        function projectEdge(a,b){
          if(chart.bent){
            const x=a.join(','),y=b.join(','),key=x<y?x+'/'+y:y+'/'+x;
            if(worldEdges.has(key)){
              work.sharedDustWorldEdges=(work.sharedDustWorldEdges??0)+1;return;
            }
            worldEdges.add(key);
          }
          edge(a,b,film(a),film(b),0);
        }
        if(chart.gate?.r>0)exteriorFaceEdges(face,chart.gate,projectEdge);
        else for(let j=0;j<face.length;j++)projectEdge(face[j],face[(j+1)%face.length]);
      }
    }
    const result=[...shared.values()];work.dustEventEdges+=result.length;
    return result;
  }
  function compileGroup(group,field=false){
    const {chart,n,c,s,curved,polys}=group,ed=segmentLookup(events(group)),mesh=meshes[chart.mode];
    const segment=volume.visibleSegment(chart.origin??chart.exit??chart.gate,chart.view.p,s);
    const minSplit=chart.gate?.r>0?.0002*chart.gate.r/Math.hypot(...minus(chart.gate.c,basis.p))/
      Math.min(Math.hypot(...basis.r),Math.hypot(...basis.v)):3e-7;
    function prepare(poly,list){
      const box=limits(poly),candidates=[];let best,weight=0;
      for(const edge of list){
        if(!meets(edge.box,box))continue;
        const ds=poly.map(p=>value(edge.line,p));
        const w=Math.min(Math.max(...ds),-Math.min(...ds));
        if(w<=minSplit)continue;
        // An edge's bounding box may intersect the region after its finite
        // segment has left it. Reject that case using the polygon halfspaces.
        let inside=true;
        for(let i=0;i<poly.length;i++){
          const a=poly[i],b=poly[(i+1)%poly.length],dx=b[0]-a[0],dy=b[1]-a[1];
          if(dx*(edge.a[1]-a[1])-dy*(edge.a[0]-a[0]) < -1e-10 &&
             dx*(edge.b[1]-a[1])-dy*(edge.b[0]-a[0]) < -1e-10){inside=false;break;}
        }
        if(!inside)continue;
        candidates.push(edge);if(w>weight){weight=w;best=edge;}
      }
      if(best){
        work.dustProjectionSplits++;
        const children=[];
        for(const side of [-1,1]){
          const p=clip(poly,q=>side*value(best.line,q));children.push(p.length>=3?prepare(p,candidates):-1);
        }
        if(field){
          if(children[0]===children[1])return children[0];
          return store.intern([[...best.line,0],[...children,0,0]]);
        }
        return;
      }
      const ray=chart.ray(centroid(poly));if(!ray)return -1;
      const {p,d}=ray;let end=dot(n,minus(c,p))/dot(n,d);
      if(curved){
        const h=nearestSurface(shapes,p,d,chart.exit?.i??chart.gate?.i??-1,work);
        if(h.id!==s.i)return;end=h.t;
      }
      if(end<0 || !Number.isFinite(end))return -1;
      const span=segment(p,d,end);
      work.dustProjectionLeaves++;
      if(field)return -2-span;
      const program=store.intern([[span,s.i,chart.gate?.i??-1,chart.route??-1]]);
      for(let j=1;j+1<poly.length;j++)for(const q of [poly[0],poly[j],poly[j+1]])mesh.push(q[0],q[1],program,0);
    }
    for(let poly of polys){
      const area=poly.reduce((a,p,j)=>{const q=poly[(j+1)%poly.length];return a+p[0]*q[1]-p[1]*q[0];},0);
      if(Math.abs(area)>1e-17){
        const tree=prepare(area>0?poly:poly.slice().reverse(),ed(limits(poly)));
        if(field)return tree;
      }
    }
    return -1;
  }
  for(const group of visibleDustCharts(initial,overlays,shapes,basis,work,routes,curvedRows)){
    const g=group.chart.gate,t=group.s;
    if(!t.r && !t.emissive && (!g || (!g.r && group.chart.mode<3 && (g.kind===4 || g.kind===1))))continue;
    if(group.chart.mode===2 && g?.kind===3 && !g.r && !t.r && t.kind===3 && g.mediumIndex===t.mediumIndex &&
        g.v.every(p=>dot(minus(p,basis.p),basis.d)>1e-6))continue;
    compileGroup(group);
  }
  const direct=new Map(),trees=new Map(),pathCache=new Map(),straight=new Map();
  function buildField(route,target){
    if(route===null || !target || target.r || target.emissive)return;
    const key=route+'/'+target.i;
    if(trees.has(key))return trees.get(key);
    if(!straight.has(route)){
      const steps=route?route.split('/').map(pair=>{const [i,b]=pair.split(':').map(Number);return [shapes[i],b];}):[];
      straight.set(route,straightDustPencil(basis,steps,work));
    }
    const pencil=straight.get(route);
    if(!pencil)return interior(route,target);
    const poly=pencil.domain(target);if(poly.length<3)return;
    const chart=pencil.chart,origin=chart.gate?.c??basis.p;
    if(!route){
      // Central projection maps the convex film footprint to a convex
      // receiver polygon while all denominators stay strictly one-sided.
      const endpoints=poly.map(uv=>{const {p,d}=chart.ray(uv),t=dot(target.n,minus(target.c,p))/dot(target.n,d);
        return Number.isFinite(t) && t>0?along(p,d,t):null;});
      if(endpoints.every(Boolean)){
        const span=volume.boundedChord([origin,...endpoints]);
        if(span!==undefined){
          work.worldChordReads=(work.worldChordReads??0)+1;
          const leaf=-2-span,root=store.intern([[0,0,0,0],[leaf,leaf,0,0]]);
          trees.set(key,root);return root;
        }
      }
    }
    const root=compileGroup({chart,n:target.n,c:target.c,s:target,curved:false,polys:[poly],
      originSide:Math.sign(dot(target.n,minus(origin,target.c)))},true);
    work.straightDustFields=(work.straightDustFields??0)+1;
    const address=root<0?store.intern([[0,0,0,0],[root,root,0,0]]):root;
    trees.set(key,address);return address;
  }
  function interior(route,target){
    if(!route || !target || target.kind!==3 || target.r)return;
    if(!pathCache.has(route)){
      const steps=route.split('/').map(pair=>pair.split(':').map(Number)),first=shapes[steps[0][0]];
      const good=first.kind===3 && !first.r && steps[0][1]===1 && steps.slice(1).every(([i,b])=>
        b===0 && shapes[i].kind===3 && !shapes[i].r && shapes[i].mediumIndex===first.mediumIndex);
      pathCache.set(route,good?{first,mirrors:steps.slice(1).map(([i])=>shapes[i])}:null);
    }
    const path=pathCache.get(route);if(!path || path.first.mediumIndex!==target.mediumIndex)return;
    const key=route+'/'+target.i;
    if(trees.has(key))return trees.get(key);
    const {first,mirrors}=path;
    if(!direct.has(first))direct.set(first,dustViewChart(basis,first,2,work));
    const chart=interiorDustChart(direct.get(first),mirrors,target,work),origin=chart.origin??first;
    if(Math.abs(dot(target.n,minus(origin.c,target.c)))<1e-8)return;
    let poly=first.v.map(p=>{
      const q=minus(p,basis.p),z=dot(q,basis.d);
      if(z<=1e-6)return null;
      return [dot(q,basis.r)/dot(basis.r,basis.r)/z,dot(q,basis.v)/dot(basis.v,basis.v)/z];
    });
    if(poly.includes(null))return;
    for(const k of [0,1])for(const sign of [-1,1])poly=clip(poly,q=>1+sign*q[k]);
    poly=interiorDustDomain(poly,basis,first,mirrors,target,work);
    if(poly.length<3)return;
    const root=compileGroup({chart,n:target.n,c:target.c,s:target,curved:false,polys:[poly],
      originSide:Math.sign(dot(target.n,minus(origin.c,target.c)))},true);
    work.interiorDustFields=(work.interiorDustFields??0)+1;
    const address=root<0?store.intern([[0,0,0,0],[root,root,0,0]]):root;
    trees.set(key,address);return address;
  }
  function field(route,target){
    if(route===null || !target || target.r || target.emissive)return;
    const key=route+'/'+target.i;
    if(!trees.has(key))trees.set(key,buildField(route,target));
    return trees.get(key);
  }
  return Object.assign(meshes.map(mesh=>Float32Array.from(mesh)),{routes,field});
}
