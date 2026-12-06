// Inside a faceted dielectric seen through a sphere, parameterize the
// incident pencil on its physical entry face. The projected simplex edges
// and terminal face sections separate the donor expressions on that face.
import {along,dot,minus,plus,times} from './region-geometry.js';
import {sphericalPointImages} from './spherical-source-images.js';
import {partitionReceiver} from './receiver-partition.js';
import {refineSourceRegion} from './source-region-refinement.js';
import {filmBounds,segmentLookup} from './film-segments.js';

export function uniqueLensEntry(basis,ball,order,entry){
  const distance=Math.hypot(...minus(basis.p,ball.c)),separation=Math.abs(dot(entry.n,minus(entry.c,ball.c)));
  return distance>ball.r && separation>ball.r && (order<0 ||
    ball.r/distance+ball.r/separation+2*(order+1)/ball.mat[3]<2);
}

export function refractedDonorSection(basis,pencil,target,volume,store,work,incidence){
  const {entry,ball,order}=pencil;
  if(target.mediumIndex!==entry.mediumIndex || target.kind!==3 || target===entry ||
    !uniqueLensEntry(basis,ball,order,entry))return;
  const drop=entry.n.map(Math.abs).indexOf(Math.max(...entry.n.map(Math.abs))),x=(drop+1)%3,y=(drop+2)%3;
  const xy=q=>[q[x],q[y]],xyz=uv=>{
    const q=[...entry.c];[q[x],q[y]]=uv;
    q[drop]-=(entry.n[x]*(q[x]-entry.c[x])+entry.n[y]*(q[y]-entry.c[y]))/entry.n[drop];return q;
  };
  const span=Math.hypot(...minus(entry.hi,entry.lo)),eta=1/entry.mat[3];
  const incident=pencil.entryDirections??=new Map();
  function direction(q){
    const key=q.join('/');
    if(incident.has(key))return incident.get(key);
    const first=sphericalPointImages(ball,basis,q,work,0,order,true).get(order+'/0/0')?.direction;
    let d;
    if(first){
      const c=-dot(entry.n,first),k=1-eta*eta*(1-c*c);
      if(c>0 && k>=0){work.glassPathReconstructions++;d=along(times(first,eta),entry.n,eta*c-Math.sqrt(k));}
    }
    incident.set(key,d);return d;
  }
  // Invert Snell's tangential displacement to an interior vertex once on
  // the entry face. All possible terminal faces share that inverse image.
  const roots=pencil.entryImages??=new Map();
  function image(q){
    const key=q.join('/');if(roots.has(key))return roots.get(key);
    const h=dot(entry.n,minus(q,entry.c));
    if(h>1e-6*span){roots.set(key,null);return null;}
    const foot=along(q,entry.n,-h);
    if(Math.abs(h)<1e-9){roots.set(key,foot);return foot;}
    let uv=xy(foot),result=null;
    const residual=at=>{
      const p=xyz(at),d=direction(p);if(!d)return;
      const t=h/dot(entry.n,d);
      return [p[x]+t*d[x]-q[x],p[y]+t*d[y]-q[y]];
    };
    for(let i=0;i<12;i++){
      const v=residual(uv);if(!v)break;
      if(Math.hypot(...v)<1e-8*span){result=xyz(uv);break;}
      const e=1e-5*span,a=residual([uv[0]+e,uv[1]]),b=residual([uv[0],uv[1]+e]);if(!a||!b)break;
      const ax=(a[0]-v[0])/e,ay=(a[1]-v[1])/e,bx=(b[0]-v[0])/e,by=(b[1]-v[1])/e;
      const det=ax*by-ay*bx;if(Math.abs(det)<1e-8)break;
      uv=[uv[0]-(by*v[0]-bx*v[1])/det,uv[1]-(ax*v[1]-ay*v[0])/det];
    }
    roots.set(key,result);
    if(!result)work.unresolvedRefractedDonorImages=(work.unresolvedRefractedDonorImages??0)+1;
    return result;
  }
  function projected(edges){
    const result=[];
    function trace(a,b,pa,pb,level){
      const mid=times(plus(a,b),.5),pm=image(mid);
      if(!pa && !pm && !pb)return;
      if(level<7 && (!pa || !pb || !pm ||
        Math.hypot(...minus(pm,times(plus(pa,pb),.5)))>span*.0003)){
        trace(a,mid,pa,pm,level+1);trace(mid,b,pm,pb,level+1);return;
      }
      if(pa && pb && pm)result.push([pa,pb]);
    }
    for(const [a,b] of edges)trace(a,b,image(a),image(b),0);
    return result;
  }
  if(!pencil.interiorEdges){
    const edges=new Map();
    for(const tet of volume.interiorDonors(entry.mediumIndex)){
      const ids=tet.map(p=>p.map(v=>Math.round(v*1e7)).join('/'));
      for(let i=0;i<3;i++)for(let j=i+1;j<4;j++){
        const key=[ids[i],ids[j]].sort().join(':');if(!edges.has(key))edges.set(key,[tet[i],tet[j]]);
      }
    }
    const paths=projected(edges.values());
    pencil.interiorEdges=segmentLookup(paths.map((edge,i)=>({i,edge,box:filmBounds(edge.map(xy))})));
    work.refractedDonorEdges=(work.refractedDonorEdges??0)+paths.length;
    // Finite differences for the inverse do not participate in evaluation
    // of the installed pencil. Release them before compiling the leaves.
    incident.clear();
  }
  const pathAt=new WeakMap();
  function rayAt(uv){
    if(pathAt.has(uv))return pathAt.get(uv);
    const p=xyz(uv),d=direction(p);if(!d)return null;
    const t=dot(target.n,minus(target.c,p))/dot(target.n,d);
    const ray=t>0 && Number.isFinite(t)?{ray:{p,d},end:t}:null;pathAt.set(uv,ray);return ray;
  }
  function sample(uv){
    const path=rayAt(uv);if(!path)return {signature:-1,program:-1};
    const at=volume(path.ray.p,path.ray.d,path.end,true);
    return {...path,signature:at,program:-2-at};
  }
  const branch=(e,a,b)=>store.intern([[e.u,e.v,e.c,18+x+4*y],[a,b,0,0]]);
  const join=(e,_x,_y,a,b)=>branch(e,a,b);
  const rim=target.v.map((p,i)=>[p,target.v[(i+1)%target.v.length]]);
  const sections=partitionReceiver(entry,projected([...rim,...volume.receiverSections(target)]),undefined,'refractedEndpointSplits');
  const root=sections.prepare(work,(_sites,poly)=>{
    const edges=pencil.interiorEdges(filmBounds(poly)).sort((a,b)=>a.i-b.i).map(e=>e.edge);
    return partitionReceiver(entry,edges,poly,'refractedSimplexSplits').prepare(work,(sites,part)=>{
      return refineSourceRegion(part,q=>q,sample,sample(xy(sites[0])),branch,span,work,{
        depth:4,steps:7,classify:incidence.classify,cut:incidence.cut,rayAt,
        splits:'refractedDonorSplits',unresolved:'unresolvedRefractedDonorSections'});
    },join);
  },join);
  incident.clear();
  work.refractedDonorFields=(work.refractedDonorFields??0)+1;
  return root<0?store.intern([[0,0,0,0],[root,root,0,0]]):root;
}
