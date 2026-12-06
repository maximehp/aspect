// On a flat sheet reached from a sphere, the incident direction depends
// on the sheet position. Unfold each subsequent donor edge in that sheet
// and intersect its sphere images with the sheet. The installed chart
// describes the exterior segment starting at the sheet.
import {meridianEdgeSupport} from './meridian-edge-support.js';
import {along,dot,minus,plus,reflect,times} from './region-geometry.js';
import {sphericalPointImages} from './spherical-source-images.js';
import {uniqueLensEntry} from './refracted-donor-section.js';
import {pencilEnvelope} from './pencil-envelope.js';
import {partitionReceiver} from './receiver-partition.js';
import {refineSourceRegion} from './source-region-refinement.js';
import {signedDonorBranches} from './lens-donor-edges.js';

// Bound every line from a launch point P in the ball through a donor
// edge Q. At its intersection with the sheet, coordinate k minus b is
// ((Qk-b) n·(Q-P) - (Qk-Pk) n·(Q-sheet)) / n·(Q-P).
// With fixed denominator sign the numerator is affine in either endpoint
// separately. Its extrema over a sphere are its centre value ±r|gradient|.
// Both ends of the donor edge must miss the same side of the finite patch.
function sheetEdgeSupport(ball,center,entry,axes,low,high,work){
  const n=entry.n,norm=Math.hypot(...n),cache=new WeakMap();
  const scale=1+ball.r+Math.max(...center.map(Math.abs),...entry.c.map(Math.abs),...low.map(Math.abs),...high.map(Math.abs));
  const pad=8e-6*scale,r=ball.r+pad;
  function outside(q){
    if(cache.has(q))return cache.get(q);
    work.sheetEdgeEndpointBounds=(work.sheetEdgeEndpointBounds??0)+1;
    const delta=minus(q,center),den=dot(n,delta),h=dot(n,minus(q,entry.c));
    let mask=0;
    if(Math.abs(den)>r*norm+pad && Math.abs(h)>pad){
      work.sheetEdgeCoordinateBounds=(work.sheetEdgeCoordinateBounds??0)+4;
      const sign=Math.sign(den),guard=pad*(1+Math.abs(den)+Math.abs(h)+Math.hypot(...delta));
      for(const [i,k] of axes.entries()){
        for(let side=0;side<2;side++){
          const b=side?high[i]+pad:low[i]-pad,u=q[k]-b;
          const mid=u*den-delta[k]*h;
          const gradient=n.map((v,j)=>(j===k?h:0)-u*v);
          if((side?1:-1)*sign*mid>r*Math.hypot(...gradient)+guard)mask|=1<<(2*i+side);
        }
      }
      // Keep the denominator sign and the packet's near-sheet zero
      // convention fixed over this entire edge, including its midpoint.
      mask<<=4*(Number(den<0)+2*Number(h<0));
    }
    cache.set(q,mask);return mask;
  }
  return (a,b)=>(outside(a)&outside(b))!==0;
}

export function sheetLensDonors(basis,pencil,target,volume,store,work,incidence){
  const {entry,ball,order,reflected}=pencil;
  if(!uniqueLensEntry(basis,ball,order,entry) || entry===target)return;
  const drop=entry.n.map(Math.abs).indexOf(Math.max(...entry.n.map(Math.abs))),x=(drop+1)%3,y=(drop+2)%3;
  const span=Math.hypot(...minus(entry.hi,entry.lo));
  const key=q=>q.join('/'),cache=pencil.sheetEdgeImages??=new Map();
  const fold=q=>reflected?plus(entry.c,reflect(minus(q,entry.c),entry.n)):q;
  // Every mirror crossing lies between the physical lens and a point of
  // the virtual terminal. Slice that convex envelope with the finite
  // sheet before preparing any donor incidences.
  const corners=Array.from({length:8},(_,i)=>ball.c.map((v,k)=>v+((i>>k)&1?1:-1)*ball.r));
  let patch=entry.v;
  for(const plane of pencilEnvelope([...corners,...target.v.map(fold)])){
    const heights=patch.map(p=>plane[3]-(plane[0]*p[0]+plane[1]*p[1]+plane[2]*p[2]));
    if(heights.every(h=>h>=0))continue;
    const clipped=[];
    for(let i=0;i<patch.length;i++){
      const j=(i+1)%patch.length,h=heights[i],z=heights[j];
      if(h>=0)clipped.push(patch[i]);
      if(h*z<0)clipped.push(along(patch[i],minus(patch[j],patch[i]),h/(h-z)));
    }
    work.sheetLensEnvelopeCuts=(work.sheetLensEnvelopeCuts??0)+1;
    patch=clipped;if(patch.length<3)return;
  }
  const low=[x,y].map(k=>Math.min(...patch.map(p=>p[k]))),high=[x,y].map(k=>Math.max(...patch.map(p=>p[k])));
  let outside;
  if(!reflected || Math.abs(dot(entry.n,entry.n)-1)<1e-12){
    if(!pencil.unfoldedBall){
      pencil.unfoldedBall=fold(ball.c);
      if(reflected){work.glassPathReconstructions++;work.virtualMirrorVertices=(work.virtualMirrorVertices??0)+1;}
    }
    outside=sheetEdgeSupport(ball,pencil.unfoldedBall,entry,[x,y],low,high,work);
  }
  // Use the same affine unfolding as image(), including authored normals
  // which are unit length only to packet precision. The root receives the
  // exact same rounded virtual point. Retain only cached edge endpoints.
  const virtualEndpoints=pencil.virtualDonorEndpoints??=new WeakMap();
  function virtual(q,remember){
    if(!reflected)return q;
    if(virtualEndpoints.has(q))return virtualEndpoints.get(q);
    work.glassPathReconstructions++;work.virtualMirrorVertices=(work.virtualMirrorVertices??0)+1;
    const v=fold(q);if(remember)virtualEndpoints.set(q,v);return v;
  }
  const meridian=meridianEdgeSupport(basis.p,ball,entry,[x,y],low,high,work,q=>virtual(q,true));
  function image(q){
    const id=key(q);if(cache.has(id))return cache.get(id);
    work.dustPathReconstructions++;
    const v=virtual(q,false),hits=new Map();
    const height=dot(entry.n,minus(v,entry.c));
    for(const [branch,root] of sphericalPointImages(ball,basis,v,work,0,order,true)){
      const d=root.direction,t=Math.abs(height)<2e-8?0:height/dot(entry.n,d);
      if(t>=0 && Number.isFinite(t))hits.set(branch,along(v,d,-t));
    }
    cache.set(id,hits);return hits;
  }
  const edges=volume.receiverSections(entry).slice(),used=new Set();
  function addEdge(a,b,support){
    const id=[key(a),key(b)].sort().join(':');if(used.has(id))return;
    used.add(id);
    if(outside?.(a,b)){
      work.excludedSheetEdgeFamilies=(work.excludedSheetEdgeFamilies??0)+1;
      return;
    }
    if(meridian?.(a,b)){
      work.excludedMeridianSheetEdges=(work.excludedMeridianSheetEdges??0)+1;
      return;
    }
    work.dustPathReconstructions++;
    function trace(a,b,pa,pb,level){
      if(level && outside?.(a,b)){
        work.excludedSheetSubedges=(work.excludedSheetSubedges??0)+1;
        return;
      }
      const m=times(plus(a,b),.5),pm=image(m),branches=new Set([...pa.keys(),...pb.keys(),...pm.keys()]);
      let split=!branches.size && level<2;
      for(const k of branches){
        const l=pa.get(k),r=pb.get(k),c=pm.get(k);
        if(!l || !r || !c || Math.hypot(...minus(c,times(plus(l,r),.5)))>span*.0004){split=true;break;}
      }
      if(split && level<8){trace(a,m,pa,pm,level+1);trace(m,b,pm,pb,level+1);return;}
      for(const [k,l] of pa){
        const r=pb.get(k);if(!r || !pm.has(k))continue;
        if([x,y].some((k,i)=>Math.min(l[k],r[k])>high[i] || Math.max(l[k],r[k])<low[i]))continue;
        edges.push([l,r,support]);
      }
    }
    trace(a,b,image(a),image(b),0);
  }
  const hull=pencilEnvelope([...patch,...target.v]);
  for(const tet of volume.worldDonors()){
    if(hull.some(([x,y,z,h])=>tet.every(q=>x*q[0]+y*q[1]+z*q[2]>h)))continue;
    for(let i=0;i<3;i++)for(let j=i+1;j<4;j++){
      const faces=[0,1,2,3].filter(k=>k!==i && k!==j);addEdge(tet[i],tet[j],[tet.offset,...faces]);
    }
  }
  for(const [a,b] of volume.receiverSections(target))addEdge(a,b);
  for(let i=0;i<target.v.length;i++)addEdge(target.v[i],target.v[(i+1)%target.v.length]);
  const rays=new WeakMap(),compile=volume.visibleSegment(entry,basis.p,target);
  function rayAt(uv){
    if(rays.has(uv))return rays.get(uv);
    const p=[...entry.c];p[x]=uv[0];p[y]=uv[1];
    p[drop]-=(entry.n[x]*(p[x]-entry.c[x])+entry.n[y]*(p[y]-entry.c[y]))/entry.n[drop];
    const image=sphericalPointImages(ball,basis,p,work,0,order,true).get(order+'/0/0');
    let path=null;
    if(image){
      work.glassPathReconstructions++;
      const d=reflected?reflect(image.direction,entry.n):image.direction;
      const t=dot(target.n,minus(target.c,p))/dot(target.n,d);
      if(t>0 && Number.isFinite(t))path={ray:{p,d},end:t};
    }
    rays.set(uv,path);return path;
  }
  const sample=q=>{
    const path=rayAt(q);if(!path)return {signature:-1,program:-1};
    const at=compile(path.ray.p,path.ray.d,path.end);return {...path,signature:at,program:-2-at};
  };
  const branch=(e,a,b)=>store.intern([[e.u,e.v,e.c,18+x+4*y],[a,b,0,0]]);
  const root=partitionReceiver(entry,edges,patch.map(p=>[p[x],p[y]]),'sheetLensDonorSplits',true).prepare(work,(sites,poly)=>{
    return refineSourceRegion(poly,q=>q,sample,sample([sites[0][x],sites[0][y]]),branch,span,work,
      {depth:4,steps:7,classify:incidence.classify,cut:incidence.cut,rayAt,
        splits:'sheetLensContactSplits',unresolved:'unresolvedSheetLensContacts'});
  },signedDonorBranches(rayAt,incidence,store,work,branch,span));
  work.sheetLensDonorFields=(work.sheetLensDonorFields??0)+1;
  return root<0?store.intern([[0,0,0,0],[root,root,0,0]]):root;
}
