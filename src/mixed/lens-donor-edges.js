// An edge from the common vertex of a fan of tetrahedra can appear entirely
// inside a receiver section. Project those scene edges through the lens to
// supply interior sections before selecting the signed incidence programs.
import {meridianEdgeSupport} from './meridian-edge-support.js';
import {exteriorFaceEdges} from './spherical-donor-boundary.js';
import {lensEdgeSupport} from './donor-receiver-sections.js';
import {along,dot,minus,plus,reflect,times,unit} from './region-geometry.js';
import {sphericalPointImages} from './spherical-source-images.js';

export function lensDonorEdges(basis,pencil,receiver,donors,work,pupil,terminal=[]){
  const {ball,order}=pencil,groups=pencil.fansByDonors??=new WeakMap();
  if(!groups.has(donors))groups.set(donors,{edges:new Map()});
  const group=groups.get(donors),edges=group.edges,id=p=>p.map(v=>Math.round(v*1e6)).join('/');
  if(!edges.size){
    for(const tetra of donors){
      const ids=tetra.map(id);
      for(let i=0;i<3;i++)for(let j=i+1;j<4;j++){
        const key=[ids[i],ids[j]].sort().join(':');
        if(!edges.has(key))edges.set(key,{a:tetra[i],b:tetra[j],
          support:[tetra.offset,...[0,1,2,3].filter(k=>k!==i && k!==j)]});
      }
    }
  }
  const roots=pencil.edgeImages??=new Map(),n=receiver.n,extent=Math.hypot(...minus(receiver.hi,receiver.lo));
  const lo=receiver.lo.map((v,k)=>Math.min(v,ball.c[k]-ball.r)),hi=receiver.hi.map((v,k)=>Math.max(v,ball.c[k]+ball.r));
  const pupilWidth=pupil?Math.max(...pupil.square.map(v=>Math.hypot(...minus(v,pupil.center)))):0;
  const segments=[],drop=n.map(Math.abs).indexOf(Math.max(...n.map(Math.abs))),x=(drop+1)%3,y=(drop+2)%3;
  function image(v,surface=false){
    const key=(surface?'s/':'')+v.join('/');
    if(!roots.has(key)){
      if(surface && order<0){
        // A primary reflection leaves from the same surface point the
        // incident ray reaches. Reject the hidden hemisphere of the lens.
        const d=unit(minus(v,basis.p)),normal=unit(minus(v,ball.c)),z=dot(d,basis.d),images=new Map();
        if(dot(normal,d)<0 && z>0){
          const uv=[dot(d,basis.r)/dot(basis.r,basis.r)/z,dot(d,basis.v)/dot(basis.v,basis.v)/z];
          uv.direction=reflect(d,normal);images.set('surface/0/0',uv);
        }
        work.glassPathReconstructions++;roots.set(key,images);
      }else roots.set(key,sphericalPointImages(ball,basis,v,work,0,order,true));
    }
    const result=new Map();
    for(const [branch,uv] of roots.get(key)){
      // The terminal may have a single inverse while a donor in front of
      // it has three. Follow each monotone arc through the intermediate fold.
      const d=uv.direction,t=dot(n,minus(receiver.c,v))/dot(n,d);
      if(t>=-1e-7 && Number.isFinite(t))result.set([uv.branchSign,uv.branchSlope,branch.split('/')[2]].join('/'),
        pupil?[uv[0],uv[1],0]:along(v,d,t));
    }
    return result;
  }
  function trace(a,b,pa,pb,depth,support,circle){
    const mid=circle?(a+b)*.5:times(plus(a,b),.5),pm=circle?image(circle(mid),true):image(mid);
    const keys=new Set([...pa.keys(),...pb.keys(),...pm.keys()]);
    if(!keys.size && depth>=2)return;
    if(depth<(pupil?9:6)){
      let divide=!keys.size;
      for(const key of keys){
        const p=pa.get(key),q=pb.get(key),m=pm.get(key);
        if(!p || !q || !m){divide=true;break;}
        const u=pupil?0:x,v=pupil?1:y,dx=q[u]-p[u],dy=q[v]-p[v],det=dx*(m[v]-p[v])-dy*(m[u]-p[u]);
        if(Math.abs(det)>(pupil ? .00015*pupilWidth : .001*extent)*Math.hypot(dx,dy)){divide=true;break;}
      }
      if(divide){trace(a,mid,pa,pm,depth+1,support,circle);trace(mid,b,pm,pb,depth+1,support,circle);return;}
    }
    for(const [key,p] of pa){
      const q=pb.get(key);if(!q || !pm.has(key))continue;
      if(!pupil && [x,y].some(k=>Math.min(p[k],q[k])>receiver.hi[k] || Math.max(p[k],q[k])<receiver.lo[k]))continue;
      segments.push([p,q,support]);
    }
  }
  const excluded=lensEdgeSupport(ball,receiver,pupil);
  const meridian=pupil?null:meridianEdgeSupport(basis.p,ball,receiver,[x,y],[receiver.lo[x],receiver.lo[y]],[receiver.hi[x],receiver.hi[y]],work);
  for(const {a,b,support} of edges.values()){
    if(a.some((v,k)=>Math.min(v,b[k])>hi[k] || Math.max(v,b[k])<lo[k]))continue;
    work.lensEdgeSupportTests=(work.lensEdgeSupportTests??0)+1;
    if(excluded(a,b)){
      work.excludedLensEdgeFamilies=(work.excludedLensEdgeFamilies??0)+1;
      continue;
    }
    if(meridian?.(a,b)){
      work.excludedMeridianLensEdges=(work.excludedMeridianLensEdges??0)+1;
      continue;
    }
    trace(a,b,image(a),image(b),0,support);
  }
  // At departure the first occupied tetrahedron changes on a face of
  // the medium intersecting the sphere. Those boundaries can lie wholly
  // inside all projected tetrahedral edge loops.
  if(!group.donorContactArcs){
    const arcs=[],faces=new Set();
    for(const tet of donors){
      if(ball.c.some((v,k)=>tet.every(p=>p[k]>v+ball.r) || tet.every(p=>p[k]<v-ball.r)))continue;
      for(let i=0;i<4;i++){
        const face=tet.filter((_,k)=>k!==i),key=face.map(id).sort().join(':');
        if(faces.has(key))continue;
        faces.add(key);work.dustPathReconstructions++;
        exteriorFaceEdges(face,ball,null,(circle,lo,hi)=>arcs.push({circle,lo,hi,support:[tet.offset,i,4]}));
      }
    }
    group.donorContactArcs=arcs;
  }
  for(const {circle,lo,hi,support} of group.donorContactArcs){
    // A full small circle has coincident endpoints. Start with arcs on
    // which the circular parameter is single valued in a half-plane.
    const parts=Math.ceil((hi-lo)/(Math.PI/4));
    for(let i=0;i<parts;i++){
      const a=lo+(hi-lo)*i/parts,b=lo+(hi-lo)*(i+1)/parts;
      trace(a,b,image(circle(a),true),image(circle(b),true),0,support,circle);
    }
  }
  work.lensDonorContactArcs=(work.lensDonorContactArcs??0)+group.donorContactArcs.length;
  if(pupil)for(const [a,b] of terminal)trace(a,b,image(a),image(b),0,null);
  work.lensDonorEdgeSections=(work.lensDonorEdgeSections??0)+segments.length;
  return segments;
}

export function signedDonorBranches(rayAt,incidence,store,work,branch,scale){
  return function fanBranch(edge,_x,_y,a,b,interior){
    const endpoint=incidence.terminalBoundary(a,b);
    if(endpoint!==undefined)return endpoint;
    const test=edge.event[2];if(!test)return branch(edge,a,b);
    const mid=times(plus(edge.a,edge.b),.5);
    const h=q=>{
      const path=rayAt(q);return path?incidence.side(...test,path.ray.p,path.ray.d,path.end):NaN;
    };
    const epsilon=Math.max(1e-7*scale,.002*Math.hypot(...minus(edge.a,edge.b)));
    const delta=[epsilon*edge.u,epsilon*edge.v],left=h(minus(mid,delta)),right=h(plus(mid,delta));
    if(left*right<0 && left*h(interior[0])>0 && right*h(interior[1])>0){
      work.signedDonorFanSections=(work.signedDonorFanSections??0)+1;
      let root=store.intern([[...test,1],left<0?[a,b,0,0]:[b,a,0,0]]);
      // A simplex edge incidence can have several optical images. This
      // particular projected arc corrects the chord only in its finite
      // neighbourhood. Elsewhere a zero on another branch must not move
      // the already separated children of the receiver partition.
      const band=.002*scale,len=Math.hypot(...minus(edge.a,edge.b));
      const tangent={u:edge.v,v:-edge.u,c:-edge.v*edge.a[0]+edge.u*edge.a[1]};
      let straight;
      if(interior.tangent[0]<-band || interior.tangent[1]>len+band)straight=branch(edge,a,b);
      if(interior.tangent[0]<-band)root=branch({...tangent,c:tangent.c+band},straight,root);
      if(interior.tangent[1]>len+band)root=branch({...tangent,c:tangent.c-len-band},root,straight);
      if(interior.normal[0]<-band)root=branch({...edge,c:edge.c+band},a,root);
      if(interior.normal[1]>band)root=branch({...edge,c:edge.c-band},root,b);
      return root;
    }
    return branch(edge,a,b);
  };
}
