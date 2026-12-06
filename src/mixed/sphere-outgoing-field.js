// A directional interval names surfaces a ray leaving this entire ball can
// reach. Store two sorted sets of interval ends per cube face. The AND of
// their masks is conservative for all departure positions on the sphere.
// These are candidate sets, never radiance values or camera polygons.
import {along,cross,dot,minus,times,unit} from './region-geometry.js';
import {planarReflectors,planarBallReturn} from './sphere-planar-response.js';
import {planeHit} from './exterior-source-field.js';
const count=(work,key,n=1)=>{if(work)work[key]=(work[key]??0)+n;};
function directionMasks(ball,candidates,words,work){
  const directory=[],faces=[],guard=1e-4;
  for(let axis=0;axis<3;axis++)for(const sign of [-1,1]){
    const u=(axis+1)%3,v=(axis+2)%3,rows=[];
    for(const s of candidates){
      count(work,'outgoingShapeBounds');
      const lo=s.lo.map((x,k)=>x-ball.hi[k]-guard),hi=s.hi.map((x,k)=>x-ball.lo[k]+guard);
      const near=Math.max(0,sign>0?lo[axis]:-hi[axis]),far=sign>0?hi[axis]:-lo[axis];
      if(far<=0)continue;
      const range=[u,v].map(k=>[
        lo[k]<0?(near?lo[k]/near:-Infinity):lo[k]/far,
        hi[k]>0?(near?hi[k]/near:Infinity):hi[k]/far
      ]);
      if(range.every(([l,h])=>l<=1 && h>=-1))rows.push({s,range});
    }
    const offsets=[];
    for(let k=0;k<2;k++){
      const cuts=[...new Set(rows.flatMap(r=>r.range[k]).filter(x=>x>-1 && x<1).map(Math.fround))].sort((a,b)=>a-b);
      const at=directory.length;offsets.push(at);
      directory.push(cuts.length,...cuts);
      count(work,'outgoingIntervalEnds',cuts.length);
      count(work,'outgoingMaskMembershipTests',rows.length*(cuts.length+1));
      for(let i=0;i<=cuts.length;i++){
        const mask=new Uint32Array(words),lo=cuts[i-1]??-1,hi=cuts[i]??1;
        for(const {s,range} of rows)if(range[k][0]<=hi+2e-6 && range[k][1]>=lo-2e-6)mask[s.i>>5]|=1<<(s.i%32);
        directory.push(...mask);
      }
    }
    faces.push(...offsets);
  }
  // Preserve all 32 mask bits on upload; cut values have their own f32 lanes.
  const packed=new Uint32Array(directory.length+faces.length),f32=new Float32Array(packed.buffer);
  packed.set(faces.map(i=>i+faces.length));
  for(const addr of faces){
    const at=addr+faces.length,n=directory[addr];packed[at]=n;
    for(let i=0;i<n;i++)f32[at+1+i]=directory[addr+1+i];
    for(let i=0;i<words*(n+1);i++)packed[at+1+n+i]=directory[addr+1+n+i];
  }
  count(work,'outgoingDirectories');count(work,'outgoingDirectoryBytes',packed.byteLength);
  return packed;
}
function firstReceiver(origin,packed,shapes,words){
  const f32=new Float32Array(packed.buffer);
  function masks(at,x,w){
    const n=packed[at];let lo=0,hi=n;
    while(lo<hi){
      count(w,'outgoingCutComparisons');const mid=(lo+hi)>>1;
      if(f32[at+1+mid]<=x)lo=mid+1;else hi=mid;
    }
    return at+1+n+words*lo;
  }
  function first(p,d,w){
    // Public reads accept outward unit lines at this named interface. Keep
    // the renderer’s zero-distance contact semantics on its physical locus.
    let best;
    for(const l of origin.contactLinks){
      const den=dot(l.direction,d);
      if(den<=0)continue;
      const s=shapes[l.target];
      if(origin.r>0 && !s.r){
        // The registered plane is tangent. Rationalize r - axial distance
        // so a thin air gap survives world-coordinate float rounding.
        const axial=dot(minus(p,origin.c),l.direction);
        if(axial>0){
          const radial=cross(minus(p,l.q),l.direction);
          const t=dot(radial,radial)/((origin.r+axial)*den),q=along(p,d,t);
          count(w,'outgoingTangentDepths');
          if(s.sides.every((n,i)=>{count(w,'outgoingFiniteEdgeTests');return dot(n,minus(q,s.v[i]))>=-2e-7;})){
            const h={id:s.i,t,n:s.n,side:Number(dot(s.n,d)>0),face:-5};
            if(t===0){count(w,'outgoingContactReads');return h;}
            if(!best || t<best.t)best=h;
          }
        }
      }else if(Math.hypot(...minus(l.q,p))<4e-7){
        count(w,'outgoingContactReads');return {id:s.i,t:0,n:s.n,side:Number(dot(s.n,d)>0),face:-5};
      }
    }
    const tangentOwner=best?.id;
    let axis=Math.abs(d[0])>=Math.abs(d[1])?0:1;
    if(Math.abs(d[2])>Math.abs(d[axis]))axis=2;
    const face=4*axis+2*Number(d[axis]>0),den=Math.abs(d[axis]);
    const a=masks(packed[face],d[(axis+1)%3]/den,w),b=masks(packed[face+1],d[(axis+2)%3]/den,w);
    count(w,'outgoingReads');
    for(let j=0;j<words;j++){
      let mask=packed[a+j]&packed[b+j];
      while(mask){
        const bit=31-Math.clz32(mask&-mask);mask&=mask-1;
        const s=shapes[32*j+bit];let h;
        if(s.i===tangentOwner)continue;
        if(s.r>0){
          count(w,'onwardSphereCandidates');
          const off=minus(p,s.c),v=cross(off,d),disc=s.r*s.r-dot(v,v);
          if(disc<=0)continue;
          count(w,'onwardSphereRoots');
          const root=Math.sqrt(disc),mid=-dot(off,d),near=mid-root,t=near>2e-6?near:mid+root;
          if(t<=2e-6)continue;
          const n=unit(along(off,d,t));h={id:s.i,t,n,side:Number(dot(d,n)>0),face:-4};
        }else{
          count(w,'outgoingPlaneCandidates');h=planeHit(s,p,d,w);
        }
        if(h && (!best || h.t<best.t))best=h;
      }
    }
    if(best){
      for(const l of shapes[best.id].contactLinks){
        if(best.face===-5 || dot(l.direction,d)>=0 || Math.hypot(...minus(along(p,d,best.t),l.q))>=4e-7)continue;
        const s=shapes[l.target],n=s.r>0?unit(minus(l.q,s.c)):s.n;
        return {...best,id:s.i,n,side:Number(dot(n,d)>0),depthOwner:best.id,depthFace:best.face};
      }
      return best;
    }
    return {id:-1,t:1e25,n:[0,0,0],side:0,face:-1};
  }
  return first;
}
export function sphereOutgoingField(ball,shapes,boxes,glass,exteriors,chord,work,previous,media=[]){
  const box=boxes.find(({lo,hi})=>lo.every((v,k)=>ball.lo[k]>v+1e-4 && ball.hi[k]<hi[k]-1e-4));
  const candidates=shapes.filter(s=>s!==ball && !box?.lo.some((x,k)=>s.hi[k]<x-1e-4 || s.lo[k]>box.hi[k]+1e-4));
  // Other curved bodies inside this enclosure need their own positive root.
  // Do not advertise completeness for such a scene.
  if(candidates.some(s=>s.r) || !candidates.length)return;
  const words=Math.ceil(shapes.length/32);
  // These masks describe only displacement ranges. An edit to material,
  // a slat outside the enclosure or a distant source leaves them valid.
  const boundsKey=JSON.stringify([words,ball.lo,ball.hi,candidates.map(s=>[s.i,s.lo,s.hi])]);
  const reused=previous?.boundsKey===boundsKey;
  const packed=reused?previous.packed:directionMasks(ball,candidates,words,work);
  if(reused)count(work,'reusedOutgoingDirectories');
  const interiorClear=candidates.every(s=>s.lo.some((x,k)=>x>ball.hi[k] || s.hi[k]<ball.lo[k]) ||
    Math.abs(dot(s.n,minus(ball.c,s.c)))>=ball.r*Math.hypot(...s.n));
  const gateFields=new Map(exteriors.map(f=>[f.region.gate.i,f]));
  const first=firstReceiver(ball,packed,shapes,words);
  const continuations=new Map();
  function prepareReflection(s){
    if(!box || s.contactLinks.length || !s.v.every(q=>q.every((v,k)=>v>=box.lo[k] && v<=box.hi[k])))return;
    const retained=reused && previous.continuations.get(s.i);
    const packed=retained?retained.packed:directionMasks(s,[...candidates.filter(b=>b!==s),ball],words,work);
    if(retained)count(work,'reusedReflectionDirectories');
    const receive=firstReceiver(s,packed,shapes,words);
    function read(p,d,w){
      // A boundary origin may only use the indoor directory going inwards.
      for(let k=0;k<3;k++)if(p[k]<=box.lo[k]+1e-6 && d[k]<0 || p[k]>=box.hi[k]-1e-6 && d[k]>0)return;
      return receive(p,d,w);
    }
    continuations.set(s.i,{read,packed});
  }
  for(const s of candidates)if(s.kind===1 || gateFields.has(s.i))prepareReflection(s);
  const planar=planarReflectors(shapes,continuations,box,previous?.planar,work);
  const planarFeedback=planarBallReturn(ball,shapes,continuations);
  // Any outward ray reflected from a face of a closed convex medium misses
  // that entire medium. All its faces can share one exterior direction table.
  const solidReflections=new Map();
  for(const [i,m] of media.entries()){
    if(!box || !m.faces)continue;
    const faces=shapes.filter(s=>s.mediumIndex===i);
    if(faces.length!==m.faces || faces.some(s=>s.kind!==3 || s.r || s.emissive || s.contactLinks.length ||
      !s.v.every(q=>q.every((v,k)=>v>box.lo[k] && v<box.hi[k]))))continue;
    const lo=m.c.map((v,k)=>v-m.half[k]),hi=m.c.map((v,k)=>v+m.half[k]);
    const ids=faces.map(s=>s.i),key=JSON.stringify([boundsKey,lo,hi,ids]);
    const old=previous?.solidReflections?.get(faces[0].i);
    const packed=old?.key===key?old.packed:directionMasks({lo,hi},[...candidates.filter(s=>s.mediumIndex!==i),ball],words,work);
    if(old?.packed===packed)count(work,'reusedSolidReflectionDirectories');
    const solid={key,packed,ids};
    for(const s of faces)solidReflections.set(s.i,solid);
  }
  // A terminal names the material at its true position and direction. At a
  // transmitting opening the two continuations are physically distinct.
  function outgoing(p,d,w){
    const hit=first(p,d,w),q=along(p,d,hit.t),gate=gateFields.get(hit.id);
    const leg={p,d,hit,q},receiver=shapes[hit.id];
    function reflection(s,n,weight){
      const reflected=along(d,n,-2*dot(d,n));
      return {weight,p:q,d:reflected,next:work=>continuations.get(s.i)?.read(q,reflected,work)};
    }
    if(receiver?.kind===1)leg.reflection=reflection(receiver,unit(receiver.n),receiver.mat.slice(0,3));
    // first() already resolved finite coverage and coplanar ties at this
    // endpoint. Testing the rounded point against the rim again can drop a
    // valid hit. Only the propagation hemisphere remains to be decided.
    if(!gate || dot(gate.region.n,d)<=1e-8)return leg;
    const s=gate.region.gate,n=unit(s.n),eta=1/s.mat[3],c=Math.min(1,Math.abs(dot(n,d)));
    const ct=Math.sqrt(Math.max(0,1-eta*eta*(1-c*c)));
    const R=.5*(((eta*c-ct)/(eta*c+ct))**2+((c-eta*ct)/(c+eta*ct))**2),T=(1-R)/(1+R);
    count(w,'outgoingPaneLaws');
    const exterior=gate.region.read(q,d,w);
    return {...leg,transmission:{weight:times(s.mat.slice(0,3),T),hit:exterior,p:q,d},
      reflection:reflection(s,n,1-T),sigma:gate.externalSigma};
  }
  // Bind a complete incident field, or inspect its leaves. Every accepted
  // internal return follows the renderer's throughput threshold. A contact
  // which interrupts a chord is delegated explicitly, with its current gain.
  function surface(p,view,read,interrupted,w){
    const d=times(unit(view),-1),n=unit(minus(p,ball.c));
    if(dot(d,n)>0 || Math.abs(Math.hypot(...minus(p,ball.c))-ball.r)>1e-6)return;
    const inc=glass.incidence(p,d,w,n),sum=[0,0,0];
    function term(p,d,weight,order){
      if(Math.max(...weight)<1e-5)return true;
      count(w,'outgoingBranches');const value=read(outgoing(p,d,w),order,weight);
      if(!value)return false;
      for(let k=0;k<3;k++)sum[k]+=weight[k]*value[k];
      return true;
    }
    if(!term(p,inc.reflected,[inc.R,inc.R,inc.R],-1))return;
    if(!inc.inside)return sum;
    let gain=[1,1,1].map(()=> (1-inc.R)/glass.ior**2),pos=p,inside=inc.inside;
    for(let order=0;Math.max(...gain)>=1e-5;order++){
      if(!interiorClear && !chord(pos,inside,w)){
        count(w,'interruptedSphereResponses');const rgb=interrupted?.(pos,inside,gain);
        if(!rgb)return;
        return sum.map((v,k)=>v+gain[k]*rgb[k]);
      }
      const exit=glass.exit(inc,pos,inside,w);gain=gain.map((v,k)=>v*inc.loss[k]);
      if(!term(exit.point,exit.d,times(gain,(1-inc.R)*glass.ior**2),order))return;
      pos=exit.point;inside=exit.internal;gain=times(gain,inc.R);
    }
    return sum;
  }
  function dependencies(drawings){
    const materials=[],missing=[],interfaces=[];
    for(const s of candidates){
      if(s.kind!==0 && s.kind!==2){interfaces.push(s.i);continue;}
      if(s.emissionOnly)continue;
      const signed=dot(s.n,minus(ball.c,s.c)),r=ball.r*Math.hypot(...s.n);
      for(const side of [0,1]){
        if(side===0?signed+r<0:signed-r>0)continue;
        const key=2*s.i+side;materials.push(key);
        if(!drawings?.has(key))missing.push(key);
      }
    }
    return {materials,missing,interfaces,contacts:ball.contactLinks.length,directionalBytes:packed.byteLength};
  }
  function materialDirectory(drawings,partial){
    const headers=new Float32Array(8*shapes.length);
    for(const entries of [partial,drawings])for(const [side,header] of entries??[])headers.set(header,side*4);
    return headers;
  }
  function insideFace(id,p,d,margin=-2e-6){
    const s=shapes[id];
    return dot(s.n,d)<0 && Math.abs(dot(s.n,minus(p,s.c)))<2e-6 &&
      s.sides.every((n,k)=>dot(n,minus(p,s.v[k]))>=margin);
  }
  return {ball,glass,boundsKey,continuations,solidReflections,insideFace,planar,planarFeedback,dependencies,materialDirectory,packed,words,interiorClear,planes:candidates.map(s=>s.i),gateFields,first,outgoing,surface};
}
