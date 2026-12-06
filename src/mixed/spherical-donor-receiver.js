import {along,cross,dot,minus,plus,times,unit} from './region-geometry.js';
import {sphericalPointImages} from './spherical-source-images.js';
import {refineSourceRegion} from './source-region-refinement.js';
import {segmentLookup,filmBounds} from './film-segments.js';
import {contactDonorPupil} from './contact-donor-pupil.js';
import {lensDonorEdges,signedDonorBranches} from './lens-donor-edges.js';
import {partitionReceiver} from './receiver-partition.js';

// A finite receiver is often a much smaller chart than the entire exit
// hemisphere. Parameterize its dust response by the material landing point.
// For reflection the angular map is monotone. For direct transmission its
// largest derivative is at zero impact. Bound that derivative on the whole
// receiver before using a single inverse branch.
export function sphericalDonorReceiver(basis,pencil,target,volume,store,work,incidence){
  const ball=pencil.ball,offset=minus(ball.c,basis.p),distance=Math.hypot(...offset),axis=unit(offset);
  const separation=Math.abs(dot(target.n,minus(target.c,ball.c)))/Math.hypot(...target.n);
  const a=ball.r/distance,ior=ball.mat[3];
  if(distance<=ball.r || ior<1)return;
  // In a nearly edge-on receiver chart a small turn can sweep across
  // many simplices. Use the incident pupil when the axial normal advance
  // over a separation is smaller than the extent of the outgoing origin.
  const grazing=pencil.order===0 && Math.abs(dot(axis,target.n))*separation<=ball.r;
  if(grazing || separation<=ball.r*(1+1e-6) || (pencil.order===0 && a+ball.r/separation+2/ior>=2)){
    return contactDonorPupil(basis,pencil,target,volume,store,work,incidence);
  }
  const drop=target.n.map(Math.abs).indexOf(Math.max(...target.n.map(Math.abs))),x=(drop+1)%3,y=(drop+2)%3;
  const film=d=>{
    const z=dot(d,basis.d);return [dot(d,basis.r)/dot(basis.r,basis.r)/z,dot(d,basis.v)/dot(basis.v,basis.v)/z];
  };
  const pos=p=>[p[x],p[y]],world=uv=>{
    const q=[...target.c];[q[x],q[y]]=uv;
    q[drop]-=(target.n[x]*(q[x]-target.c[x])+target.n[y]*(q[y]-target.c[y]))/target.n[drop];
    return q;
  };
  const pathCache=new WeakMap();
  function rayAt(uv){
    if(pathCache.has(uv))return pathCache.get(uv);
    const q=world(uv),images=sphericalPointImages(ball,basis,q,work,0,pencil.order,true);
    let image=images.get(pencil.order+'/0/0');
    if(image){
      const v=minus(q,ball.c),d=image.direction,b=cross(v,d),impact=dot(b,b);
      const end=Math.sqrt(Math.max(0,dot(v,v)-impact))-Math.sqrt(Math.max(0,ball.r*ball.r-impact));
      const path={ray:{p:along(q,d,-end),d},end};
      work.glassPathReconstructions++;pathCache.set(uv,path);return path;
    }
    if(!image){
      // Outside the optical image, extend the donor coordinate from its
      // limiting point on the sphere to Q. This keeps tetrahedral sections
      // finite on the unused side of the visibility boundary.
      const v=minus(q,ball.c),radial=unit(along(v,axis,-dot(v,axis)));
      const sine=(pencil.order<0?1:-1)*a*(1-1e-8);
      image=film(along(times(axis,Math.sqrt(1-sine*sine)),radial,sine));
    }
    const exit=pencil.ray(image);if(!exit)return null;
    const delta=minus(q,exit.p),end=Math.hypot(...delta);
    const path={ray:{p:exit.p,d:times(delta,1/end)},end};
    pathCache.set(uv,path);return path;
  }
  function sample(uv){
    const path=rayAt(uv);if(!path)return {program:-1,signature:-1};
    const {ray:r,end}=path,at=volume.outgoing(ball,r.p,r.d,end,target);
    return {...path,program:-2-at,signature:at};
  }
  const scale=Math.max(...[x,y].map(k=>target.hi[k]-target.lo[k]));
  const branch=(line,a,b)=>store.intern([[line.u,line.v,line.c,2+x+4*y],[a,b,0,0]]);
  const partition=partitionReceiver(target,volume.receiverSections(target),undefined,'donorEndpointSplits');
  const edges=lensDonorEdges(basis,pencil,target,volume.visibleDonors(ball,target),work);
  const fan=segmentLookup(edges.map((edge,i)=>({edge,i,box:filmBounds([pos(edge[0]),pos(edge[1])])})));
  const join=(e,_x,_y,a,b)=>branch(e,a,b);
  function prepare(sites,poly){
    return refineSourceRegion(poly,p=>p,sample,sample(pos(sites[0])),branch,scale,work,
      {depth:4,steps:7,classify:incidence.classify,cut:incidence.cut,rayAt,
        splits:'receiverDonorSplits',unresolved:'unresolvedReceiverDonorSections'});
  }
  const fanBranch=signedDonorBranches(rayAt,incidence,store,work,branch,scale);
  const root=partition.prepare(work,(_sites,poly)=>{
    const active=fan(filmBounds(poly)).sort((a,b)=>a.i-b.i).map(row=>row.edge);
    return partitionReceiver(target,active,poly,'donorFanSplits',true).prepare(work,prepare,fanBranch);
  },join);
  work.sphericalDonorReceivers=(work.sphericalDonorReceivers??0)+1;
  return root<0?store.intern([[0,0,0,0],[root,root,0,0]]):root;
}
