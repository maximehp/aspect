// A convex homogeneous dielectric driven by its exterior boundary radiance.
// Reflection is an isometry. In the unfolded solid every reflected chord is
// part of the original straight line. A finite-face clearance therefore proves
// the same named exit for a whole position/direction neighbourhood.
import {roundedBeamHit,roundedTubeMiss} from './solid-rounded-beam.js';
import {convexExitSwitch} from './convex-exit-switch.js';
import {terminalBeam} from './terminal-beam.js';
import {sphereBeamHit,sphereReturnTerms} from './solid-sphere-return.js';
import {dielectric,paneTransmission} from '../optical-operations.js';
import {along,cross,dot,minus,reflect,roundedHit,times,unit} from './region-geometry.js';

const magnitude=v=>Math.hypot(...v);
const pad=2e-12;
function inside(face,p,radius){
  return face.sides.every((n,i)=>dot(n,minus(p,face.v[i]))>(radius+pad)*magnitude(n));
}

// Upper endpoint of unpolarized Fresnel reflectance on a cosine interval.
// Bound each absolute amplitude ratio by its two opposite-corner values.
function reflectanceBound(ior,cos,spread){
  const a=Math.max(0,cos-spread),b=Math.min(1,cos+spread);
  const lower=1-ior*ior*(1-a*a),upper=1-ior*ior*(1-b*b);
  if(upper<=0)return {R:1,tir:true};
  if(lower<=0)return {R:1,tir:false};
  const u=Math.sqrt(lower),v=Math.sqrt(upper);
  function bound(x,y,z,w){
    return Math.max(Math.abs((x-w)/(x+w)),Math.abs((y-z)/(y+z)))**2;
  }
  return {R:Math.min(1,(bound(ior*a,ior*b,u,v)+bound(a,b,ior*u,ior*v))/2+pad),tir:false};
}

// Prepare the polynomial intervals on a straight segment of a ray tube. At
// distance t, each barycentric coordinate differs from its nominal value by at
// most |grad|*(pointRadius+t*directionRadius). Intersect those inflated
// half-lines with the segment to exclude cells throughout the domain.
export function preparePolynomialChord(bank,medium,p,d,length,pointRadius,directionRadius,stats){
  const {base,sigma}=medium,alb=bank.subarray(4*(base+3),4*(base+3)+3);
  const [nodes,tree]=bank.subarray(4*(base+4),4*(base+4)+2);
  const pieces=[];
  for(let j=0;j<nodes;){
    const at=4*(tree+2*j),row=bank[at+7],end=bank[at+3];
    const r=pointRadius+length*directionRadius+pad;let lo=0,hi=length;
    for(let k=0;k<3;k++){
      const a=bank[at+k]-r,b=bank[at+4+k]+r;
      if(!d[k]){if(p[k]<a || p[k]>b)hi=-1;}
      else{
        const t=(a-p[k])/d[k],u=(b-p[k])/d[k];
        lo=Math.max(lo,Math.min(t,u));hi=Math.min(hi,Math.max(t,u));
      }
    }
    stats.cellBoxTests++;
    if(hi<lo){j=end;continue;}j++;if(row<0)continue;
    const cells=medium.chordCells??=new Map();
    let cell=cells.get(row);
    if(!cell){
      const addr=4*row,o=bank.subarray(addr,addr+3),curved=bank[addr+3]>0;
      const planes=[],values=[],pairs=[];
      for(let i=0;i<4;i++){
        const k=addr+4+4*i,val=4*bank[k+3];planes.push(bank.subarray(k,k+3));
        values.push([0,1,2].map(c=>bank[val+c]+(curved?bank[addr+4*(5+i)+c]:0)));
      }
      if(curved)for(let k=0;k<6;k++)pairs.push(bank.slice(addr+4*(9+k),addr+4*(9+k)+3));
      cell={o,planes,values,pairs};cells.set(row,cell);stats.decodedCells=(stats.decodedCells??0)+1;
    }
    const {planes,o}=cell,rel=minus(p,o);
    for(const [i,n] of planes.entries()){
      const scale=magnitude(n),z=dot(rel,n)+Number(!i)+(pointRadius+pad)*scale,g=dot(d,n)+(directionRadius+pad)*scale;
      if(g>0)lo=Math.max(lo,-z/g);else if(g<0)hi=Math.min(hi,-z/g);else if(z<0)hi=-1;
    }
    if(hi<lo)continue;
    // The largest entering root and smallest leaving root remain named
    // where their intervals separate over the entire beam. An ambiguous
    // cell keeps its four affine supports and is charged at evaluation.
    const enter=[],leave=[];let singular=false;
    for(const [i,n] of planes.entries()){
      const scale=magnitude(n),f=dot(rel,n)+Number(!i),s=dot(d,n);
      const dz=scale*(pointRadius+pad),dg=scale*(directionRadius+pad);
      if(f-dz+Math.min(0,s-dg)*length>0)continue;
      if(Math.abs(s)<=dg){singular=true;continue;}
      const roots=[-(f-dz)/(s-dg),-(f+dz)/(s-dg),-(f-dz)/(s+dg),-(f+dz)/(s+dg)];
      (s>0?enter:leave).push({i,lo:Math.min(...roots)-pad,hi:Math.max(...roots)+pad});
    }
    function winner(list,lower){
      if(!list.length)return -1;
      return list.find(x=>list.every(y=>x===y || (lower?x.lo>y.hi:x.hi<y.lo)))?.i;
    }
    const a=winner(enter,true),b=winner(leave,false),named=!singular && a!==undefined && b!==undefined;
    if(named)stats.namedCells=(stats.namedCells??0)+1;
    pieces.push({cell,named,a,b});stats.cellTerms++;
  }
  const ambiguous=pieces.reduce((sum,p)=>sum+Number(!p.named),0);
  return {pieces:pieces.length,evaluate(start,dir,len,work,reverse=false){
    if(work){work.cellTerms+=pieces.length;work.ambiguousCells+=ambiguous;}
    const rgb=[0,0,0];let active=0;
    for(const piece of pieces){
      const {cell,named}=piece,lower=reverse?piece.b:piece.a,upper=reverse?piece.a:piece.b;
      const {o,planes,values,pairs}=cell;
      const delta=minus(start,o),z=[],g=[];
      let a=0,b=len;
      for(let i=0;i<4;i++){
        const n=planes[i],f=dot(n,delta)+Number(!i),s=dot(n,dir);
        z.push(f);g.push(s);
        if(named)continue;
        if(s>0)a=Math.max(a,-f/s);else if(s<0)b=Math.min(b,-f/s);
        else if(f<0 || (f===0 && n.find(v=>v!==0)<0))b=-1;
      }
      if(named){
        if(lower>=0)a=Math.max(a,-z[lower]/g[lower]);
        if(upper>=0)b=Math.min(b,-z[upper]/g[upper]);
      }
      if(b<=a)continue;
      active++;const h=b-a;
      const startZ=z.map((v,i)=>v+g[i]*a),diff=g.map(v=>v*h);
      for(let k=0;k<3;k++){
        const x=sigma[k]*h,A=-Math.expm1(-x),T=Math.exp(-x);
        const B=x<.001?x*(.5+x*(-1/3+x/8)):A/x-T;
        const C=x<.02?x*(1/3+x*(-.25+x*.1)):2*B/x-T;
        let value=0;
        for(let i=0;i<4;i++)value+=values[i][k]*(A*startZ[i]+B*diff[i]);
        let pi=0;
        if(pairs.length)for(let i=0;i<3;i++)for(let j=i+1;j<4;j++)
          value+=pairs[pi++][k]*(A*startZ[i]*startZ[j]+B*(startZ[i]*diff[j]+startZ[j]*diff[i])+C*diff[i]*diff[j]);
        rgb[k]+=value*Math.exp(-sigma[k]*a)*alb[k];
      }
    }
    return {rgb,active};
  }};
}

// A declined exterior can invalidate a large interior tree. Keep its tube
// constraints until the complete response passes, then compile the surviving
// polynomial operands together before returning the field to any reader.
export function chordPreparation(){
  const pending=[];
  return {pending,add(...args){
    const handle={};
    pending.push(()=>Object.assign(handle,preparePolynomialChord(...args)));
    return handle;
  },commit(){for(const compile of pending)compile();pending.length=0;}};
}

// supplyBound bounds the complete interior radiance, including re-entry and
// volume supply. Exterior fields are inputs to this operator. A partial or
// unresolved exterior binding must remain explicit to its caller.
export function prepareSolidReturn(faces,medium,bank,domain,{supplyBound,tolerance,limit=256,chords}){
  const {surface,point,direction,pointRadius,directionRadius}=domain;
  const entry=faces.find(s=>s.i===surface);
  const stats={faceTests:0,cellBoxTests:0,cellTerms:0};
  const fail=reason=>({reason,stats});
  if(!entry || !(supplyBound>0 && Number.isFinite(supplyBound) && tolerance>0 && tolerance<supplyBound) ||
    !(pointRadius>=0 && directionRadius>=0 && directionRadius<1) || Math.abs(magnitude(direction)-1)>1e-6 ||
    (!domain.clippedToEntry && !inside(entry,point,pointRadius)) || Math.abs(dot(unit(entry.n),minus(point,entry.c)))>2e-6 ||
    dot(unit(entry.n),direction)+directionRadius>=0)return fail('entry domain');
  const staged=chords??chordPreparation(),mark=staged.pending.length;
  function finish(result){
    if(!result.evaluate)staged.pending.length=mark;
    else if(!chords)staged.commit();
    return result;
  }
  function branched(){
    staged.pending.length=mark;
    return finish(convexExitSwitch(faces,medium,bank,domain,{supplyBound,tolerance,limit},entry,stats,staged.add,reflectanceBound));
  }
  if(domain.clippedToEntry)return branched();
  const ior=entry.mat[3],legs=[];
  let p=point,d=unit(direction),previous=entry,travel=0,pRadius=pointRadius,gain=1;
  while(gain*supplyBound>tolerance){
    if(legs.length>=limit)return fail('preparation budget');
    let exit,len=Infinity;
    for(const f of faces){
      if(f===previous)continue;
      stats.faceTests++;const den=dot(d,f.n);if(den<=0)continue;
      const t=dot(minus(f.c,p),f.n)/den;if(t<len){len=t;exit=f;}
    }
    if(!exit || !(len>0))return fail('no convex exit');
    const n=unit(exit.n),cos=dot(n,d),den=cos-directionRadius-pad;
    if(den<=0)return fail('grazing exit');
    travel+=len;
    const deviation=pointRadius+travel*directionRadius+pad*(1+travel)*(legs.length+1);
    const qRadius=deviation*(1+1/den),q=along(p,d,len);
    if(!inside(exit,q,qRadius) || len<=qRadius+pRadius)return branched();
    const bound=reflectanceBound(ior,cos,directionRadius+pad);
    const scatter=staged.add(bank,medium,p,d,len+qRadius+pRadius,pRadius,directionRadius,stats);
    const exteriorGain=gain*Math.exp(-Math.min(...medium.sigma)*(len-qRadius-pRadius))*ior**2;
    legs.push({exit,n,scatter,exteriorGain,tir:bound.tir,nominalPoint:q,nominalIncident:d,pointRadius:qRadius,incomingBound:gain*supplyBound});
    gain*=bound.R*Math.exp(-Math.min(...medium.sigma)*(len-qRadius-pRadius));
    d=dielectric(d,n,1,ior).reflected;p=q;pRadius=qRadius;previous=exit;
  }
  function evaluate(p,d,exterior,work){
    d=unit(d);
    if(magnitude(minus(p,point))>pointRadius+pad || magnitude(minus(d,unit(direction)))>directionRadius+pad ||
       Math.abs(dot(unit(entry.n),minus(p,entry.c)))>2e-6)return;
    const rgb=[0,0,0],w=[1,1,1];let exteriorReads=0,activeIntervals=0;
    for(const {exit,n,scatter,tir} of legs){
      if(work)work.solidInterfaces++;
      const len=dot(n,minus(exit.c,p))/dot(n,d),q=along(p,d,len),s=scatter.evaluate(p,d,len,work);
      activeIntervals+=s.active;
      for(let k=0;k<3;k++){rgb[k]+=w[k]*s.rgb[k];w[k]*=Math.exp(-medium.sigma[k]*len);}
      const law=dielectric(d,n,1,ior);
      if(!tir && law.transmitted){
        const gain=w.map(v=>v*ior*ior*law.T);
        const L=exterior(exit.i,q,law.transmitted,exteriorReads++,gain);
        if(!L)return;
        for(let k=0;k<3;k++)rgb[k]+=gain[k]*L[k];
      }
      for(let k=0;k<3;k++)w[k]*=law.R;
      p=q;d=law.reflected;
    }
    return {rgb,exteriorReads,activeIntervals};
  }
  return finish({legs,stats,tolerance,remainder:gain*supplyBound,remainingGain:gain,evaluate});
}

// An inflated line segment intersects a convex candidate only if every
// defining halfspace admits a common parameter. Bounding boxes suffice
// for curved candidates when separated. An inconclusive overlap declines.
function possibleOwner(s,p,d,len,r){
  let lo=0,hi=len;
  function plane(h,g){
    if(g>0)lo=Math.max(lo,-h/g);else if(g<0)hi=Math.min(hi,-h/g);else if(h<0)hi=-1;
  }
  for(let k=0;k<3;k++){
    plane(p[k]-s.lo[k]+r,d[k]);plane(s.hi[k]-p[k]+r,-d[k]);
  }
  if(hi<lo)return false;
  if(s.r>0){
    const t=Math.max(0,Math.min(len,dot(minus(s.c,p),d)/dot(d,d)));
    return magnitude(minus(along(p,d,t),s.c))<=s.r+r;
  }
  if(s.r<0){
    const delta=minus(p,s.c);
    for(let k=0;k<3;k++){
      const n=s.v[k],v=dot(n,delta),g=dot(n,d),radius=s.half[k]+r*magnitude(n);
      plane(radius-v,-g);plane(radius+v,g);
    }
    return hi>=lo && !roundedTubeMiss(s,p,d,len,r);
  }
  const h=dot(s.n,minus(p,s.c)),g=dot(s.n,d),e=r*magnitude(s.n);
  plane(h+e,g);plane(e-h,-g);
  for(const [i,n] of s.sides.entries())plane(dot(n,minus(p,s.v[i]))+r*magnitude(n),dot(n,d));
  return hi>=lo;
}

export function bindSolidRoom(response,faces,shapes,media,displaced,bank,domain,groups=new Map(),boxes=[],staged=chordPreparation(),sphereInteriors=new Map()){
  if(!response?.legs)return response;
  const air=media.filter(m=>m.owner<0 && !m.faces),solid=media[faces[0]?.mediumIndex];
  if(air.length!==1 || solid && !displaced?.get(media.indexOf(air[0]))?.includes(solid.base))return {reason:'ambient topology'};
  const gas=air[0],roots=[],roomLegs=[];
  const stats={sceneCandidates:0,roundedPlanes:0,ownerProofs:0,cellBoxTests:0,cellTerms:0,roomChords:0};
  let failure,remainder=response.remainder;
  const path=[];
  function decline(reason,id,detail){
    failure??={reason,id,detail,path:[...path],at:roots.length,stats,solid:response};
  }
  function room(p,d,pr,dr,excluded,gain,budget){
    const first=roomLegs.length,before=remainder,prior=failure,mark=staged.pending.length;
    const port={};
    const node=prepareRoom(p,d,pr,dr,excluded,gain,budget,port);
    if(node)return node;
    staged.pending.length=mark;
    // A failed geometric certificate may consume unused error allowance.
    // Remove all its partial terms before bounding its entire radiance.
    // The packed tangency law can introduce a zero-distance terminal
    // before a positive-flight beam candidate. Include both supports.
    let bound=response.supplyBound;
    if(port.beam && response.exteriorPortBound){
      const targets=[...new Set([...port.beam.list.map(v=>v.s),...port.beam.contacts.keys()])];
      bound=response.exteriorPortBound(excluded,targets);
      stats.feedbackCandidateReads=(stats.feedbackCandidateReads??0)+targets.length*excluded.length;
      stats.feedbackPortChecks=(stats.feedbackPortChecks??0)+1;
    }
    if(before+gain*bound<=response.tolerance){
      roomLegs.length=first;remainder=before+gain*bound;failure=prior;
      stats.boundedExteriorReturns=(stats.boundedExteriorReturns??0)+1;
      return {omitted:true};
    }
  }
  function restrictOwners(p,d,pr,dr,excluded){
    let far=Infinity;
    for(const box of boxes){
      if(!p.every((v,k)=>v-pr>box.lo[k] && v+pr<box.hi[k]))continue;
      for(let k=0;k<3;k++){
        if(Math.abs(d[k])<=dr+pad)continue;
        const face=d[k]>0?box.hi[k]:box.lo[k];
        far=Math.min(far,(Math.abs(face-p[k])+pr+pad)/(Math.abs(d[k])-dr-pad));
      }
    }
    const origin=excluded.length===1 && excluded[0],contacts=new Map();
    if(origin?.r>0)for(const link of origin.contactLinks){
      const s=shapes[link.target];
      if(s.r || Math.abs(Math.abs(dot(unit(s.n),link.direction))-1)>1e-12)return decline('nonplanar contact',s.i);
      const tangent=along(origin.c,link.direction,origin.r);
      const shift=times(link.direction,dot(minus(tangent,s.c),link.direction));
      const move=v=>along(v,shift,1);
      contacts.set(s,{link,plane:{...s,c:move(s.c),lo:move(s.lo),hi:move(s.hi),v:s.v.map(move)}});
    }
    const beam=terminalBeam(shapes,p,d,pr,dr,excluded,far,stats,contacts);
    const candidates=beam.list.filter(a=>!a.s.r || !Number.isFinite(a.it.hi) || possibleOwner(a.s,p,d,a.it.hi,pr+a.it.hi*dr+pad));
    return {limit:beam.limit,list:candidates,contacts,origin};
  }
  function ambientChord(p,d,length,pr,dr,gain,budget){
    // The settled volume polynomial is bounded in barycentric coordinates.
    // Absorption of the boundary value is still applied exactly. Charge
    // only the removed in-scatter, including the incoming optical gain.
    const bound=gas.chordSourceMax?gain*Math.max(...gas.sigma.map((s,k)=>-Math.expm1(-s*length)*gas.chordSourceMax[k])):Infinity;
    if(bound<=budget/8 && remainder+bound<=response.tolerance){
      stats.boundedAirChords=(stats.boundedAirChords??0)+1;
      remainder+=bound;
      return {pieces:0,evaluate:()=>({rgb:[0,0,0],active:0})};
    }
    return staged.add(bank,gas,p,d,length,pr,dr,stats);
  }
  function switchRoom(beam,p,d,pr,dr,excluded,gain,budget,reason,id){
    stats.roomChords++;
    for(const m of media){
      if(m===gas || m.faces && excluded.length===m.faces && excluded.every(s=>media[s.mediumIndex]===m) ||
         m.owner>=0 && excluded.includes(shapes[m.owner]))continue;
      if(m.c.some((v,k)=>Math.abs(p[k]-v)>m.half[k]+pr+pad))continue;
      if(m.owner>=0 && shapes[m.owner].r>0 && magnitude(minus(p,m.c))>shapes[m.owner].r+pr+pad)continue;
      if(m.faces && shapes.some(s=>media[s.mediumIndex]===m && groups.has(s.i) && dot(unit(s.n),minus(p,s.c))>pr+pad))continue;
      return decline('switch medium at origin',id);
    }
    const {list,contacts,origin,limit}=beam;
    // Between a certified ambient departure and its first hit, radiance is
    // a convex combination of in-scatter and the selected material. A
    // remote, bright emitter only contributes its subtended solid angle
    // on a diffuse terminal. A selectable direct emitter keeps its power.
    const bound=gain*Math.max(...(gas.chordSourceMax??[Infinity]),...list.map(a=>a.s.diffuseRoomMax??Infinity));
    if(bound<=budget && remainder+bound<=response.tolerance){
      remainder+=bound;stats.boundedTerminalUnions=(stats.boundedTerminalUnions??0)+1;
      return {omitted:true};
    }
    const gasEnd=pr+magnitude(gas.c.map((v,k)=>Math.abs(v-p[k])+gas.half[k]))+pad;
    const length=Math.min(limit,gasEnd);
    const nodes=[];
    let materialError=0;
    for(const a of list){
      const target=a.s,n=unit(target.n),side=target.r<0?0:a.side??0,node={target,side,plane:target.r?null:target,edges:a.edges};
      // The ambient-origin test above excludes every unowned solid medium
      // at the start. A convex body's first boundary can only be an entry.
      if(groups.has(target.i) && (dot(n,d)-dr>pad || dot(n,minus(p,target.c))+pr < -pad)){
        stats.backFacesExcluded=(stats.backFacesExcluded??0)+1;continue;
      }
      if(target.r>0){
        const o=minus(p,target.c),transverse=along(o,d,-dot(o,d)),height=magnitude(transverse);
        // The orthogonal-projector difference has norm sin(angle) <= dr.
        const spread=pr+magnitude(o)*dr+pad;
        if(height-spread>target.r || -dot(o,d)+spread<=0)continue;
        if(target.kind!==3 || magnitude(o)<=target.r+pr)return decline('switched sphere origin',target.i);
        const near=sphereBeamHit(target,p,d,pr,dr);
        if(near){
          node.sphere=sphereNode(target,along(p,d,near.len),d,pr+near.len*dr+near.te+pad,dr,gain,budget/list.length,near.cosines);
        }else{
          // On the positive-discriminant branch clip the transverse
          // displacement to the real disk. The square root may reach zero.
          const r=target.r,h=Math.min(height,r),z=Math.sqrt(Math.max(0,r*r-h*h));
          const low=Math.min(r,Math.max(0,height-spread)),high=Math.min(r,height+spread);
          const dz=Math.max(Math.sqrt(Math.max(0,r*r-low*low))-z,z-Math.sqrt(Math.max(0,r*r-high*high)));
          const off=along(times(unit(transverse),h),d,-z),q=along(target.c,off,1);
          const qr=spread+Math.max(0,height-r)+dz+r*dr+pad;
          // Rounding exactly at the silhouette can make a nominal tangent
          // appear to leave the sphere. Its external limiting port is used.
          const cosines=[Math.max(0,Math.sqrt(Math.max(0,1-(high/r)**2))-2e-12),
            Math.min(1,Math.sqrt(Math.max(0,1-(low/r)**2))+2e-12)];
          node.sphere=sphereNode(target,q,d,qr,dr,gain,budget/list.length,cosines);
        }
        if(!node.sphere)return;
        nodes.push(node);continue;
      }
      if(contacts.has(target)){
        if(target.kind!==0 && target.kind!==2)return decline('interacting contact',target.i);
        node.origin=origin;node.contact=contacts.get(target).link;
      }
      if(target.kind===0 || target.kind===2){
        const bound=gain*(target.diffuseRoomMax??Infinity);
        if(bound<=budget/2 && remainder+bound<=response.tolerance){
          // This first-hit choice excludes every other opaque choice on
          // the same leg. Keep the largest transported residual once.
          node.omitMaterial=true;materialError=Math.max(materialError,bound);
          stats.boundedMaterials=(stats.boundedMaterials??0)+1;
        }else{
          node.slot=roomLegs.length;roomLegs.push(node);
          if(a.side===null){node.backSlot=roomLegs.length;roomLegs.push({target,side:1});}
        }
      }else{
        if(target.r || !Number.isFinite(a.it.hi))return decline('unbound switched solid',target.i,{reason,id});
        const lo=target.lo.map((v,k)=>Math.max(v,p[k]+Math.min(a.it.lo*(d[k]-dr),a.it.hi*(d[k]-dr))-pr-pad));
        const hi=target.hi.map((v,k)=>Math.min(v,p[k]+Math.max(a.it.lo*(d[k]+dr),a.it.hi*(d[k]+dr))+pr+pad));
        if(hi.some((v,k)=>v<lo[k]))continue;
        const mid=lo.map((v,k)=>(v+hi[k])/2),q=along(mid,n,dot(n,minus(target.c,mid))),qr=magnitude(minus(hi,lo))/2+pad;
        if(!bindInterface(node,n,q,d,qr,dr,gain,budget/Math.max(1,list.length),true))return;
      }
      nodes.push(node);
    }
    remainder+=materialError;
    const scatter=ambientChord(p,d,length,pr,dr,gain,budget);
    stats.switches=(stats.switches??0)+1;stats.switchCandidates=(stats.switchCandidates??0)+nodes.length;
    stats.maxSwitch=Math.max(stats.maxSwitch??0,nodes.length);
    if(nodes.length===1 && list.length===1 && list[0].covers && !nodes[0].target.r){
      stats.fixedBeamPlanes=(stats.fixedBeamPlanes??0)+1;
      return {...nodes[0],scatter};
    }
    return {alternatives:nodes,scatter,gasEnd};
  }
  function prepareRoom(p,d,pr,dr,excluded,gain,budget,port){
    if(gain*response.supplyBound<=budget){remainder+=gain*response.supplyBound;return {omitted:true};}
    if(stats.roomChords>=256)return decline('exterior preparation budget');
    const beam=restrictOwners(p,d,pr,dr,excluded);
    if(!beam)return;
    port.beam=beam;
    const origin=beam.origin;
    const switchOwners=(reason,id)=>switchRoom(beam,p,d,pr,dr,excluded,gain,budget,reason,id);
    if(origin?.r>0)for(const link of origin.contactLinks){
      if(magnitude(minus(p,link.q))>pr+5e-7)continue;
      const target=shapes[link.target],axis=link.direction;
      if(target.r || (target.kind!==0 && target.kind!==2))return decline('interacting contact',target.i);
      const axial=dot(minus(p,origin.c),axis)-pr,den=dot(axis,d)-dr;
      if(dot(axis,d)+dr<=0)continue;
      if(!(axial>0 && den>0))return switchOwners('contact inclination',target.i);
      const radial=magnitude(cross(minus(p,link.q),axis))+pr;
      const length=radial**2/((origin.r+axial)*den)+pad;
      if(!inside(target,p,pr+length) || shapes.some(s=>{
        if(s===origin || s===target)return false;
        stats.ownerProofs++;return possibleOwner(s,p,d,length,pr+length*dr+pad);
      }))return switchOwners('contact rim or competitor',target.i);
      const scatter=ambientChord(p,d,length,pr,dr,gain,budget);
      const node={target,side:Number(dot(target.n,d)>0),slot:roomLegs.length,contact:link,origin,scatter};
      stats.roomChords++;stats.contactLaws=(stats.contactLaws??0)+1;roomLegs.push(node);
      return node;
    }
    // The compact beam already names all possible terminals. Bind an
    // opaque union directly, before any nominal intersection or curved root.
    if(beam.list.every(({s})=>s.r<=0 && (s.kind===0 || s.kind===2)))return switchOwners('terminal union');
    let target,plane,curved,len=Infinity;
    function consider(s,f){
      const den=dot(f.n,d);if(!den)return;
      const t=dot(f.n,minus(f.c,p))/den;
      if(t>0 && t<len && f.contains(along(p,d,t),0)){len=t;target=s;plane=f;curved=null;}
    }
    for(const {s} of beam.list){
      if(s.r>0){
        stats.sphereProposals=(stats.sphereProposals??0)+1;
        const hit=sphereBeamHit(s,p,d,pr,dr);
        if(hit && hit.len<len){len=hit.len;target=s;plane=null;curved=null;}
        continue;
      }
      stats.sceneCandidates++;
      if(s.r===0){consider(s,{c:s.c,n:s.n,contains:(q,r)=>inside(s,q,r)});continue;}
      // On the flat part of a fillet the primitive's own signed local
      // coordinate is the exact exit equation. Its rounded corners and
      // cylinders remain competing owners unless the clearance proves it.
      for(let k=0;k<3;k++){
        stats.roundedPlanes++;
        const axis=s.v[k],v=dot(axis,minus(p,s.c)),sign=Math.sign(v);
        if(Math.abs(v)<=s.half[k]+pr*magnitude(axis))continue;
        const n=times(axis,sign),c=along(s.c,n,s.half[k]/dot(n,n));
        consider(s,{n,c,contains:(q,r)=>[0,1,2].every(j=>j===k ||
          Math.abs(dot(s.v[j],minus(q,s.c)))+(r+pad)*magnitude(s.v[j])<s.half[j]+s.r)});
      }
      stats.roundedCandidates=(stats.roundedCandidates??0)+1;
      const hit=roundedBeamHit(s,p,d,pr,dr,len);
      if(hit && hit.t<len){len=hit.t;target=s;plane=null;curved=hit;}
    }
    // No polygon owner does not imply darkness: a curved owner or the
    // open continuation may still supply light.
    if(!target)return switchOwners('open exterior');
    const n=plane && unit(plane.n),den=n?Math.abs(dot(n,d))-dr:1;
    if(den<=0)return switchOwners('grazing terminal',target.i);
    const ballHit=target.r>0 && sphereBeamHit(target,p,d,pr,dr);
    const te=n?(pr+len*dr+pad)/den:curved?curved.te:ballHit.te,q=along(p,d,len),qr=pr+len*dr+te+pad;
    if(len<=te || plane && !plane.contains(q,qr))return switchOwners('finite terminal edge',target.i);
    const length=len+te;
    const uncertain=beam.list.find(({s})=>{
      if(s===target || excluded.includes(s))return false;
      stats.ownerProofs++;return possibleOwner(s,p,d,length,pr+length*dr+pad);
    });
    if(uncertain)return switchOwners('competing owner',uncertain.s.i);
    for(const m of media){
      if(m===gas || m.faces && excluded.length===m.faces && excluded.every(s=>media[s.mediumIndex]===m) || m.owner>=0 && excluded.includes(shapes[m.owner]))continue;
      if(!m.c.some((v,k)=>Math.abs(p[k]-v)>m.half[k]+pr+pad))return decline('nested medium',target.i);
    }
    const scatter=ambientChord(p,d,length,pr,dr,gain,budget);
    const side=plane?Number(dot(plane.n,d)>0):0,node={target,plane,curved,side,scatter};stats.roomChords++;
    return bindInterface(node,n,q,d,qr,dr,gain,budget,false,ballHit?.cosines);
  }
  function bindInterface(node,n,q,d,qr,dr,gain,budget,clippedToEntry=false,impactCosines){
    const {target}=node;
    if(target.r>0){
      node.sphere=sphereNode(target,q,d,qr,dr,gain,budget,impactCosines);return node.sphere && node;
    }
    if(target.kind===0 || target.kind===2){node.slot=roomLegs.length;roomLegs.push(node);return node;}
    const body=groups.get(target.i);
    if(body && dot(n,d)+dr<0){
      const ior=target.mat[3],medium=media[target.mediumIndex];
      if(!displaced.get(media.indexOf(gas))?.includes(medium.base))return decline('overlapping solid medium',target.i);
      // Exterior light can return to this very solid. Prepare the inward
      // operator for the refracted tube and carry its error back through
      // the entry gain. Its front reflection is a separate room input.
      const c=-dot(n,d),ratio=1/ior,R=reflectanceBound(ratio,c,dr+pad).R;
      const ct=Math.sqrt(1-ratio**2*(1-(c-dr)**2));
      if(!(ct>0))return decline('critical re-entry',target.i);
      const law=dielectric(d,n,1,ior),innerGain=gain*ratio**2;
      node.front=room(q,law.reflected,qr,dr,body,gain*R,budget/3);if(!node.front)return;
      const inner={surface:target.i,point:q,direction:law.transmitted,pointRadius:qr,clippedToEntry,
        directionRadius:2*Math.asin(Math.min(1,(dr+pad)/2))*ratio*Math.max(1,Math.min(1,c+dr)/ct)+pad};
      const ret=prepareSolidReturn(body,medium,bank,inner,{chords:staged,supplyBound:response.supplyBound,tolerance:Math.min(response.supplyBound/2,budget/(3*innerGain))});
      stats.reentryPreparations=(stats.reentryPreparations??0)+1;
      // Capture geometric work now. Medium counters are populated at commit.
      for(const [key,v] of Object.entries(ret.stats))stats['nested'+key]=(stats['nested'+key]??0)+v;
      if(ret.evaluate)staged.pending.push(()=>{
        for(const key of ['cellBoxTests','cellTerms','namedCells','decodedCells'])stats['nested'+key]=(stats['nested'+key]??0)+(ret.stats[key]??0);
      });
      if(!ret.evaluate)return decline('re-entry '+ret.reason,target.i);
      remainder+=innerGain*ret.remainder;node.interior=ret;node.exterior=[];
      for(const l of ret.legs){
        if(l.tir)continue;
        const child=fromSolid(l,inner,body,innerGain,budget/(3*ret.legs.length));if(!child)return;
        node.exterior.push(child);
      }
      return node;
    }
    if(target.kind!==4 && target.kind!==1)return decline('interacting solid',target.i);
    const omit=[target];
    node.reflected=room(q,reflect(d,n),qr,dr,omit,gain,target.kind===4?budget/2:budget);if(!node.reflected)return;
    if(target.kind===4){
      node.transmitted=room(q,d,qr,dr,omit,gain,budget/2);if(!node.transmitted)return;
    }
    return node;
  }
  function sphereNode(target,q,d,qr,dr,gain,budget,impactCosines){
      if(impactCosines)stats.incidenceConstraints=(stats.incidenceConstraints??0)+1;
      const m=media[target.mediumIndex];
      if(!m || !displaced.get(media.indexOf(gas))?.includes(m.base))return decline('uncertified sphere interior',target.i);
      // Every open interior chord is strictly inside the same ball. Exclude
      // whole bodies and tangent supports once per frozen scene, even when
      // the inflated straight-line bound crosses the support at an end.
      if(!sphereInteriors.has(target)){
        sphereInteriors.set(target,shapes.filter(s=>{
          if(s===target)return false;
          stats.interiorShapeProofs=(stats.interiorShapeProofs??0)+1;
          return !s.lo.some((v,k)=>v>target.hi[k] || s.hi[k]<target.lo[k]) &&
            (s.r || Math.abs(dot(s.n,minus(target.c,s.c)))<target.r*magnitude(s.n));
        }));
      }
      const interior=sphereInteriors.get(target);
      function clearChord(a,b,e,k){
        if(!interior.length)return true;
        const dir=minus(b,a),length=magnitude(dir);
        return interior.every(s=>{
          stats.ownerProofs++;
          if(!possibleOwner(s,a,unit(dir),length,e+pad))return true;
          decline('uncertain interior chord',s.i,{sphere:target.i,k,a,b,e});return false;
        });
      }
      const sphere=sphereReturnTerms(target,m,q,d,qr,dr,gain,budget,response.supplyBound,clearChord,
        (p,d,pr,dr,w,e,k)=>{
          path.push({sphere:target.i,k});const node=room(p,d,pr,dr,[target],w,e);path.pop();return node;
        },(reason,detail)=>decline(reason,target.i,detail),stats,impactCosines,
        // A subordinate entry first consumes its complete room-port bound
        // on decline. Avoid expanding hundreds of individually weak exits
        // that the enclosing physical port can omit as one contribution.
        interior.length || path.length || !response.ball?undefined:response.boundSphereTail);
      if(!sphere)return decline('sphere angular or return domain',target.i);
      remainder+=sphere.tail;return sphere;
    }
  function fromSolid(leg,domain,body,gain,budget){
    const ior=body[0].mat[3];
    const {n,exit,nominalPoint:p,nominalIncident,pointRadius}=leg,law=dielectric(nominalIncident,n,1,ior);
    const lowCos=dot(nominalIncident,n)-domain.directionRadius-pad;
    const minCosT=Math.sqrt(1-ior**2*(1-lowCos**2));
    if(!law.transmitted || !(minCosT>0))return decline('critical refraction',exit.i);
    // In the meridional direction Snell scales angular speed by
    // eta*cos(i)/cos(t); the azimuthal speed scales by eta.
    const arc=2*Math.asin(Math.min(1,(domain.directionRadius+pad)/2));
    const dr=arc*ior*Math.max(1,Math.min(1,dot(nominalIncident,n)+domain.directionRadius)/minCosT)+pad;
    return room(p,law.transmitted,pointRadius,dr,body,gain*leg.exteriorGain,budget);
  }
  for(const leg of response.legs){
    if(leg.tir)continue;
    const root=fromSolid(leg,domain,faces,1,(response.tolerance-response.remainder)/response.legs.length);
    if(!root)return failure;
    roots.push(root);
  }
  let incident;
  if(response.ball){
    const {point,direction,pointRadius,directionRadius}=domain,ball=response.ball;
    if(!(pointRadius>=0 && directionRadius>=0 && response.tolerance>0 && response.tolerance<response.supplyBound) ||
       Math.abs(magnitude(minus(point,ball.c))-ball.r)>2e-6)return {reason:'exterior sphere domain'};
    incident=sphereNode(ball,point,unit(direction),pointRadius,directionRadius,1,response.tolerance);
    if(!incident)return failure;
  }
  if(remainder>response.tolerance){decline('combined transported error');return failure;}
  function contactDepth(node,p,d,work){
    const axis=node.contact.direction,den=dot(axis,d);
    if(den<=0)return Infinity;
    const axial=dot(minus(p,node.origin.c),axis);
    work.contactDepths=(work.contactDepths??0)+1;
    if(axial<=0)return (node.origin.r-axial)/den;
    const radial=cross(minus(p,node.contact.q),axis);
    return dot(radial,radial)/((node.origin.r+axial)*den);
  }
  function evaluate(point,direction,material){
    const work={cellTerms:0,ambiguousCells:0,solidInterfaces:0,roomChords:0,sphereEntries:0,sphereExits:0,curvedRoots:0};
    const terms=[];let airIntervals=0,airPieces=0,nestedIntervals=0;
    function legField(node,p,d,weight,sum){
      if(node.omitted)return true;
      work.roomChords++;
      const {scatter}=node;
      let t,slot=node.slot;
      if(node.alternatives){
        work.ownerSwitches=(work.ownerSwitches??0)+1;
        const program=node;t=Infinity;node=null;
        for(const candidate of program.alternatives){
          work.candidateTests=(work.candidateTests??0)+1;
          const s=candidate.target;
          const den=dot(s.n,d);
          let depth;
          if(s.r>0){
            const o=minus(s.c,p),v=cross(o,d),disc=s.r*s.r-dot(v,v);
            if(disc<=0)continue;
            work.sphereRoots=(work.sphereRoots??0)+1;
            depth=dot(o,d)-Math.sqrt(disc);
            if(depth<=0 || depth>t)continue;
          }else if(s.r<0){const h=roundedHit(s,p,d,t,work);if(!h)continue;depth=h.t;}
          else{
            if(!den)continue;
            depth=candidate.contact?contactDepth(candidate,p,d,work):dot(s.n,minus(s.c,p))/den;
            if(!Number.isFinite(depth) || depth<0 || depth===0 && !candidate.contact || depth>t)continue;
            const q=along(p,d,depth);
            let outside=false;
            for(const edge of candidate.edges){
              work.finiteEdgeTests=(work.finiteEdgeTests??0)+1;
              if(dot(s.sides[edge],minus(q,s.v[edge]))<0){outside=true;break;}
            }
            if(outside)continue;
          }
          if(depth<t || depth===t && s.i<node.target.i){
            node=candidate;t=depth;slot=candidate.backSlot!==undefined && den>0?candidate.backSlot:candidate.slot;
          }
        }
        if(!node)t=program.gasEnd;
      }else if(node.contact){
        t=contactDepth(node,p,d,work);
      }else if(node.plane)t=dot(node.plane.n,minus(node.plane.c,p))/dot(node.plane.n,d);
      else if(node.curved){work.curvedRoots++;t=node.curved.at(p,d);}
      else{
        const o=minus(node.target.c,p),h=cross(o,d);
        work.sphereRoots=(work.sphereRoots??0)+1;
        t=dot(o,d)-Math.sqrt(node.target.r**2-dot(h,h));
      }
      const q=along(p,d,t);
      // Intersect the named finite ambient box. A pane or wall can lie on
      // its boundary, and the next named segment can be wholly outside it.
      let a=0,b=t;
      for(let k=0;k<3;k++){
        const low=gas.c[k]-gas.half[k]-p[k],high=gas.c[k]+gas.half[k]-p[k];
        if(d[k]===0){if(low>0 || high<0)b=-1;continue;}
        const v=low/d[k],w=high/d[k];a=Math.max(a,Math.min(v,w));b=Math.min(b,Math.max(v,w));
      }
      if(b>a){
        const s=scatter.evaluate(along(p,d,a),d,b-a,work);
        airIntervals+=s.active;airPieces+=scatter.pieces;
        weight=weight.map((v,k)=>{sum[k]+=v*s.rgb[k];return v*Math.exp(-gas.sigma[k]*(b-a));});
      }
      if(!node)return true;
      if(node.omitMaterial){work.omittedMaterials=(work.omittedMaterials??0)+1;return true;}
      const {target,plane}=node;
      if(node.sphere){
        work.sphereEntries++;work.sphereExits+=node.sphere.exits.length;
        return node.sphere.evaluate(q,d,weight,(child,u,v,w)=>legField(child,u,v,w,sum),work);
      }
      if(node.interior){
        work.solidEntries=(work.solidEntries??0)+1;
        const ior=target.mat[3];
        const law=dielectric(d,unit(plane.n),1,ior);
        if(!legField(node.front,q,law.reflected,weight.map(v=>v*law.R),sum))return false;
        const w=weight.map(v=>v*law.T/ior**2);
        const ret=node.interior.evaluate(q,law.transmitted,(id,p,d,j,gain)=>
          legField(node.exterior[j],p,d,w.map((v,k)=>v*gain[k]),sum)?[0,0,0]:undefined,work);
        if(!ret)return false;
        for(let k=0;k<3;k++)sum[k]+=w[k]*ret.rgb[k];
        nestedIntervals+=ret.activeIntervals;return true;
      }
      if(!node.reflected){
        if(material){
          const L=material(target.i,q,d);
          if(!L)return false;
          for(let k=0;k<3;k++)sum[k]+=weight[k]*L[k];
        }else terms.push({surface:target.i,slot,point:q,direction:d,weight});
        return true;
      }
      const kind=node.transmitted?'paneReads':'mirrorReads';work[kind]=(work[kind]??0)+1;
      const n=unit(target.n),T=node.transmitted?paneTransmission(dot(d,n),target.mat[3]):0;
      const reflected=weight.map((v,k)=>v*(node.transmitted?1-T:target.mat[k]));
      if(!legField(node.reflected,q,reflect(d,n),reflected,sum))return false;
      return !node.transmitted || legField(node.transmitted,q,d,weight.map((v,k)=>v*T*target.mat[k]),sum);
    }
    if(incident){
      direction=unit(direction);
      if(magnitude(minus(point,domain.point))>domain.pointRadius+pad ||
          magnitude(minus(direction,unit(domain.direction)))>domain.directionRadius+pad ||
          Math.abs(magnitude(minus(point,response.ball.c))-response.ball.r)>2e-6 ||
          dot(minus(point,response.ball.c),direction)>0)return;
      const rgb=[0,0,0];
      work.sphereEntries++;work.sphereExits+=incident.exits.length;
      if(!incident.evaluate(point,direction,[1,1,1],(child,p,d,w)=>legField(child,p,d,w,rgb),work))return;
      return {rgb,terms,activeIntervals:0,airIntervals,airPieces,nestedIntervals,work};
    }
    const result=response.evaluate(point,direction,(id,p,d,j,gain)=>{
      const sum=[0,0,0],first=terms.length;
      if(!legField(roots[j],p,d,[1,1,1],sum))return;
      for(let i=first;i<terms.length;i++)terms[i].weight=terms[i].weight.map((v,k)=>v*gain[k]);
      return sum;
    },work);
    return result && {...result,terms,airIntervals,airPieces,nestedIntervals,work};
  }
  staged.commit();
  return {solid:response,roomLegs,stats,evaluate,remainder};
}
// The registered opaque field is emission + a convex interpolation of
// settled coefficients + finite source integrals. A normalized cosine or
// transformed-cosine integral is at most its tabulated amplitude. P2
// scattering supply uses two vertex values and pair products whose sum
// is at most 3/8 in a tetrahedron. Absorption/emission along a chord is
// a convex combination. Fresnel mixing preserves the bound on L / n².
export function registeredRadianceBound(shapes,media,bank,layout,work={}){
  let coefficient=0,amp=1,index=1,emission=0,paths=0;
  // mixedDevice writes all settled RGB rows before the first knot table.
  // Index words, geometry and inverse tetrahedron sizes carry no radiance.
  const count=shapes[0]?.coefficientRows;
  if(!Number.isSafeInteger(count) || count<0 || 4*count>bank.length)return;
  for(let i=0;i<count;i++)for(let k=0;k<3;k++)coefficient=Math.max(coefficient,Math.abs(bank[4*i+k]));
  let volume=coefficient;
  work.radianceCoefficients=count;work.radianceTetrahedra=0;
  for(const m of media){
    const local=[0,0,0],alb=bank.subarray(4*(m.base+3),4*(m.base+3)+3);
    const [nodes,tree]=bank.subarray(4*(m.base+4),4*(m.base+4)+2);
    for(let i=0;i<nodes;i++){
      const row=bank[4*(tree+2*i)+7];
      if(row<0)continue;
      work.radianceTetrahedra++;
      const curved=bank[4*row+3]>0,vertex=[0,0,0],pair=[0,0,0];
      for(let j=0;j<4;j++){
        const val=bank[4*(row+1+j)+3];
        for(let k=0;k<3;k++)vertex[k]=Math.max(vertex[k],Math.abs(bank[4*val+k]+(curved?bank[4*(row+5+j)+k]:0)));
      }
      if(curved)for(let j=0;j<6;j++)for(let k=0;k<3;k++)pair[k]=Math.max(pair[k],Math.abs(bank[4*(row+9+j)+k]));
      for(let k=0;k<3;k++){
        const max=vertex[k]+3*pair[k]/8;
        volume=Math.max(volume,max);local[k]=Math.max(local[k],alb[k]*max);
      }
    }
    m.chordSourceMax=local.map(v=>v*(1+1e-9)+1e-12);
  }
  for(const s of shapes){
    if(s.mat.slice(0,3).some(v=>v<0 || v>1) || s.emissive && ![0,2].includes(s.kind))return;
    if(s.kind===3){
      if(!(s.mat[3]>=1))return;
      index=Math.max(index,s.mat[3]);
    }
    emission=Math.max(emission,...s.emission);
    if(s.nd>1)for(let k=0;k<64;k++)amp=Math.max(amp,Math.abs(bank[4*(s.kernel+2*k+1)]));
  }
  for(const m of media)if(m.sigma.some(v=>v<0) ||
    bank.subarray(4*(m.base+3),4*(m.base+3)+3).some(v=>v<0 || v>1))return;
  for(let j=0;j<layout.paths;j++)paths+=Math.max(...shapes[bank[4*(layout.base+j)]].emission);
  const sources=[];
  for(let j=0;j<layout.paths;j++){
    const [id,fold]=bank.subarray(4*(layout.base+j)),lamp=shapes[id],mirror=shapes[fold];
    if(lamp.r || lamp.v.length!==4 || mirror?.r)continue;
    const n=mirror && unit(mirror.n),v=lamp.v.map(p=>mirror?along(p,n,-2*dot(n,minus(p,mirror.c))):p);
    const [a,b,c,d]=v,area=(magnitude(cross(minus(b,a),minus(c,a)))+magnitude(cross(minus(c,a),minus(d,a))))/2;
    sources.push({lo:a.map((_,k)=>Math.min(...v.map(p=>p[k]))),hi:a.map((_,k)=>Math.max(...v.map(p=>p[k]))),area,rgb:lamp.emission,power:Math.max(...lamp.emission)});
  }
  if(sources.length===layout.paths)for(const s of shapes){
    if(s.kind!==0 || !s.emissionOnly && s.nd!==1 || s.r>0)continue;
    let bound=Math.max(...s.emission);
    if(!s.emissionOnly){
      bound+=coefficient;
      for(const l of sources){
        const d=magnitude(s.lo.map((v,k)=>Math.max(0,v-l.hi[k]-1e-6,l.lo[k]-s.hi[k]-1e-6)));
        bound+=l.power*(d>0?Math.min(1,(l.area+1e-9)/(Math.PI*d*d)):1);
      }
    }
    s.diffuseRoomMax=bound*(1+1e-8)+1e-10;
  }
  // The settled receiver field bounds the surface port in each channel.
  // For an LTC transform the spherical area Jacobian is |det M| / |M d|³.
  // Its y singular value is one. Enclose the other two on each affine
  // interpolation interval of the stored 2 by 2 coefficient table.
  if(sources.length===layout.paths)for(const s of shapes)if(s.kind===0 || s.kind===2){
    let density=1,amplitude=1;
    if(s.nd>1){
      density=0;amplitude=0;
      for(let j=0;j<63;j++){
        const at=4*(s.kernel+2*j),a=Array.from(bank.subarray(at,at+4)),b=Array.from(bank.subarray(at+8,at+12));
        const det=t=>t[0]*t[3]-t[1]*t[2],d=a.map((v,k)=>v-b[k]);
        // Quadratic Bernstein coefficients bound the determinant between knots.
        const dets=[det(a),det(b),(det(a)+det(b)-det(d))/2],hi=Math.max(...dets.map(Math.abs))+1e-9;
        const lo=Math.max(0,Math.min(...dets),-Math.max(...dets))-1e-9;
        const singular=lo/Math.max(Math.hypot(...a),Math.hypot(...b),1e-30);
        density=Math.max(density,singular>0?hi/Math.min(1,singular)**3:Infinity);
        amplitude=Math.max(amplitude,bank[at+4],bank[at+12]);
      }
    }
    s.surfaceUpper=s.emission.map((v,k)=>{
      if(s.emissionOnly)return v*(1+1e-8)+1e-10;
      let value=v+coefficient;
      for(const l of sources){
        const d=magnitude(s.lo.map((v,i)=>Math.max(0,v-l.hi[i]-1e-6,l.lo[i]-s.hi[i]-1e-6)));
        value+=s.mat[k]*amplitude*l.rgb[k]*(d?Math.min(1,density*(l.area+1e-9)/(Math.PI*d*d)):1);
      }
      return value*(1+1e-8)+1e-10;
    });
  }
  return index**2*Math.max(volume,emission+coefficient+amp*paths);
}
