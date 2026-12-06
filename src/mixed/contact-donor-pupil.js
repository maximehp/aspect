// A plane close to a solid sphere can receive several transmitted paths at
// the same point. Use the incident pupil for this contact. In that chart
// each direction has one outgoing ray, including on the far side of a fold.
import {along,dot,minus} from './region-geometry.js';
import {lensDonorEdges,signedDonorBranches} from './lens-donor-edges.js';
import {partitionReceiver} from './receiver-partition.js';
import {refineSourceRegion} from './source-region-refinement.js';

export function contactDonorPupil(basis,pencil,target,volume,store,work,incidence){
  const domain=pencil.domain,rim=target.v.map((a,i)=>[a,target.v[(i+1)%target.v.length]]);
  const edges=lensDonorEdges(basis,pencil,target,volume.visibleDonors(pencil.ball,target),work,domain,
    [...rim,...volume.receiverSections(target)]);
  const plate={n:[0,0,1],c:[0,0,0],v:domain.square.map(p=>[...p,0])};
  const rays=new WeakMap(),scale=Math.max(...domain.square.map(q=>Math.hypot(...minus(q,domain.center))));
  function rayAt(uv){
    if(rays.has(uv))return rays.get(uv);
    const ray=pencil.ray(domain.limit(uv));if(!ray)return null;
    const depth=dot(target.n,minus(target.c,ray.p))/dot(target.n,ray.d);
    const path={ray,end:depth>0 && Number.isFinite(depth)?depth:pencil.far};
    rays.set(uv,path);return path;
  }
  function sample(uv){
    const path=rayAt(uv);if(!path)return {program:-1,signature:-1};
    const at=volume.outgoing(pencil.ball,path.ray.p,path.ray.d,path.end,target);
    return {...path,program:-2-at,signature:at};
  }
  const branch=(e,a,b)=>store.intern([[e.u,e.v,e.c,0],[a,b,0,0]]);
  const donorBoundary=signedDonorBranches(rayAt,incidence,store,work,branch,scale);
  const root=partitionReceiver(plate,edges,undefined,'contactPupilSplits',true).prepare(work,(sites,poly)=>{
    const center=sites[0].slice(0,2),path=rayAt(center);
    // The projected rim partitions the finite receiver image. Only its
    // interior needs donors. Check inset corners too, where a curved rim
    // may bend away from a chord of its projected support.
    const inside=q=>{
      if(!q)return false;
      const p=along(q.ray.p,q.ray.d,q.end);
      return p.every((v,k)=>v>=target.lo[k]-1e-5 && v<=target.hi[k]+1e-5);
    };
    if(!inside(path) && sites.slice(1).every(p=>!inside(rayAt(p.slice(0,2)))))return -1;
    return refineSourceRegion(poly,p=>p,sample,sample(center),branch,scale,work,
      {depth:8,steps:8,classify:incidence.classify,cut:incidence.cut,rayAt,
       splits:'contactPupilDonorSplits',unresolved:'unresolvedContactPupilSections'});
  },donorBoundary);
  work.contactDonorPupils=(work.contactDonorPupils??0)+1;
  return root<0?store.intern([[0,0,0,0],[root,root,0,0]]):root;
}
