// Compile the exterior of a fixed physical orbit. Rotating both the exit
// position and ray leaves their Pluecker moment about the ball center fixed.
// Finite-edge, incidence and pairwise depth predicates are consequently
// constants plus first angular harmonics. Phase is the remaining free input.
import {along,cross,dot,minus,times,unit} from './region-geometry.js';
import {certifyOrbitOnDevice} from './orbit-proof-device.js';
import {orbitDirectBound} from './orbit-direct-bound.js';
import {orbitAir} from './orbit-air.js';
import {rotationBlocks,uniformRotationBound} from './angular-return.js';
const tau=2*Math.PI,magnitude=v=>Math.hypot(...v),wrap=x=>x-Math.floor(x);
function form(c,x,y,scale){
  return {c,x,y,e:4e-13*(1+scale+Math.abs(c)+Math.abs(x)+Math.abs(y))};
}
function at(f,t){return f.c+f.x*Math.cos(t*tau)+f.y*Math.sin(t*tau);}
function extrema(f,l,h){
  let a=at(f,l),b=at(f,h),lo=Math.min(a,b),hi=Math.max(a,b);
  const peak=Math.atan2(f.y,f.x)/tau,r=Math.hypot(f.x,f.y);
  if(Math.ceil(l-peak-1e-14)<=Math.floor(h-peak+1e-14))hi=f.c+r;
  if(Math.ceil(l-peak-.5-1e-14)<=Math.floor(h-peak-.5+1e-14))lo=f.c-r;
  return [lo-f.e,hi+f.e];
}
function events(f,lo,hi,list){
  const r=Math.hypot(f.x,f.y);if(!r)return;
  const center=Math.atan2(f.y,f.x)/tau;
  for(const band of [-8*f.e,0,8*f.e]){
    const z=(band-f.c)/r;if(Math.abs(z)>1)continue;
    const a=Math.acos(z)/tau;
    for(const t of [wrap(center+a),wrap(center-a)])if(t>lo && t<hi)list.push(t);
  }
}
function rangeRatio(a,b,l,h){
  const den=extrema(b,l,h),mind=Math.min(...den.map(Math.abs));
  if(den[0]<=0 && den[1]>=0)return [-Infinity,Infinity];
  // (a/b)' b^2 has only constant and first harmonic terms.
  const der=form(a.y*b.x-a.x*b.y,-a.c*b.y,a.c*b.x,Math.hypot(a.x,a.y)*Math.hypot(b.x,b.y));
  const pts=[l,h];events(der,l,h,pts);
  const v=pts.map(t=>at(a,t)/at(b,t)),e=(a.e+Math.max(...v.map(Math.abs))*b.e)/mind+2e-12;
  return [Math.min(...v)-e,Math.max(...v)+e];
}
function knotRange(bank,offset,count,l,h){
  const cells=[];
  for(let i=0;i+1<count;i++){
    const a=bank[4*(offset+i)],b=bank[4*(offset+i+1)];
    if(!(b>a))return;
    if(i && h<a || i<count-2 && l>b)continue;
    cells.push([i,...[l,h].map(t=>Math.min(1,Math.max(0,(t-a)/(b-a))))]);
  }
  return cells;
}
export function prepareSphereOrbit(shapes,bank,media,ball,normal,tangent,cosine,options={}){
  const start=performance.now(),stats={shapeBounds:0,predicates:0,orderPredicates:0,ownerCases:0,
    proofTests:0,knotPredicates:0,coefficientReads:0};
  const fail=reason=>({reason,stats});
  if(!(cosine>=0 && cosine<=1) || ![normal,tangent].every(v=>v?.length===3 && v.every(Number.isFinite)))return fail('invalid orbit');
  const n=unit(normal),u=unit(minus(tangent,times(n,dot(n,tangent)))),axis=cross(n,u);
  if(!Number.isFinite(magnitude(axis)) || Math.abs(magnitude(axis)-1)>1e-10 || Math.abs(dot(n,u))>1e-12)return fail('undefined orbit plane');
  const sn=Math.sqrt((1-cosine)*(1+cosine)),r=ball.r,C=ball.c;
  if(ball.contactLinks.some(link=>Math.abs(dot(axis,minus(link.q,C)))<=4e-7))
    return fail('orbit intersects a registered contact');
  const dx=along(times(n,cosine),u,sn),dy=along(times(u,cosine),n,-sn);
  const moment=times(axis,r*sn),air=media.filter(m=>m.owner<0 && !m.faces);
  if(air.length>1)return fail('overlapping ambient media');
  const gas=air[0],glass=media[ball.mediumIndex];
  if(!glass || glass.scatter || !media.every((m,i)=>m===gas || shapes.some(s=>s.mediumIndex===i && s.kind===3)))return fail('unrepresented volume boundary');
  if(gas && (gas.c.some((v,k)=>Math.abs(C[k]-v)+r>=gas.half[k]) ||
      !options.displaced?.get(media.indexOf(gas))?.includes(glass.base)))return fail('ambient displacement');
  if(media.some((m,i)=>m!==glass && m!==gas && (!m.c.some((v,k)=>Math.abs(C[k]-v)>m.half[k]+r+1e-5) ||
      !shapes.filter(s=>s.mediumIndex===i).every(s=>s.kind===3))))return fail('overlapping solid');
  const rotor=options.material.angularReturn(cosine);
  if(!rotor)return fail('unsupported sphere');
  const faces=[],cuts=[0,1],order=[];
  const lightBound=options.supplyBound;
  if(!(lightBound>0 && Number.isFinite(lightBound)))return fail('unbounded exterior supply');
  function dir(c,v,s){return form(c,dot(v,dx),dot(v,dy),s);}
  function onPlane(s,edge,anchor,h){
    const a=dot(edge,minus(C,anchor)),v=along(times(s.n,a),edge,h);
    return dir(dot(cross(edge,s.n),moment),v,(1+r+magnitude(minus(C,anchor))+Math.abs(h))*magnitude(edge)*magnitude(s.n));
  }
  for(const s of shapes){
    if(s===ball)continue;
    stats.shapeBounds++;
    const delta=minus(s.c,C),h=dot(s.n,delta);
    const box=s.hi.map((v,k)=>(v-s.lo[k])*.5),mid=s.lo.map((v,k)=>v+box[k]);
    if(Math.abs(dot(minus(mid,C),axis))>dot(box,axis.map(Math.abs))+1e-10*(1+magnitude(mid)))continue;
    if(s.r)return fail('curved foreground intersects orbit plane');
    const dist=C.map((v,k)=>Math.max(0,s.lo[k]-v,v-s.hi[k]));
    if(magnitude(dist)<=r+1e-8 && Math.abs(h)<=r*magnitude(s.n)+1e-8)return fail('possible internal or contact surface');
    const den=dir(0,s.n,magnitude(s.n));
    if(den.x===0 && den.y===0 && Math.abs(h)>r*(Math.abs(dot(s.n,n))+Math.abs(dot(s.n,u)))+den.e)continue;
    if(den.x===0 && den.y===0)return fail('coplanar orbit');
    const depth=form(h,-r*dot(s.n,n),-r*dot(s.n,u),magnitude(delta)*magnitude(s.n));
    const sides=s.sides.map((edge,i)=>onPlane(s,edge,s.v[i],h));
    const f={s,h,den,depth,sides,j:faces.length};faces.push(f);
    for(const a of [den,depth,...sides]){events(a,0,1,cuts);stats.predicates++;}
  }
  for(const a of faces){
    order[a.j]=[];
    for(const b of faces.slice(0,a.j)){
      const v=along(times(b.s.n,a.h),a.s.n,-b.h);
      const f=dir(-dot(cross(a.s.n,b.s.n),moment),v,(Math.abs(a.h)+Math.abs(b.h)+r)*magnitude(a.s.n)*magnitude(b.s.n));
      order[a.j][b.j]=f;events(f,0,1,cuts);stats.orderPredicates++;
    }
  }
  function classify(l,h){
    const possible=[];
    for(const f of faces){
      const [dl,dh]=extrema(f.den,l,h),[tl,th]=extrema(f.depth,l,h);
      stats.proofTests+=2;
      for(const sign of [-1,1]){
        if(sign<0?(dl>=0 || tl>=0):(dh<=0 || th<=0))continue;
        let all=sign<0?dh<0 && th<0:dl>0 && tl>0,miss=false;
        for(const edge of f.sides){
          stats.proofTests++;
          const [el,eh]=extrema(edge,l,h);
          if(sign<0?el>0:eh<0){miss=true;break;}
          if(sign<0?eh>=0:el<=0)all=false;
        }
        if(!miss)possible.push({f,sign,all});
      }
    }
    if(!possible.length)return {id:-1,side:0};
    for(const {f,sign,all} of possible){
      if(!all)continue;
      if(possible.every(other=>{
        if(other.f===f)return other.sign===sign;
        const j=other.f.j,pred=f.j>j?order[f.j][j]:order[j][f.j];
        const [lo,hi]=extrema(pred,l,h);stats.proofTests++;
        return (f.j>j?1:-1)*sign*other.sign>0?hi<0:lo>0;
      }))return {id:f.s.i,side:Number(sign>0),f};
    }
    return {id:-2,side:0};
  }
  const boundaries=[...new Set(cuts)].sort((a,b)=>a-b),owners=[];
  for(let i=0;i+1<boundaries.length;i++){
    const l=boundaries[i],h=boundaries[i+1],result=classify(l,h),last=owners.at(-1);
    if(last && last.id===result.id && last.side===result.side)last.h=h;
    else owners.push({l,h,...result});
  }
  stats.ownerCases=owners.length;
  const airField=gas?.scatter && orbitAir(bank,gas,C,r,n,u,dx,dy,stats),airTerms=[];
  const maxLength=gas && magnitude(gas.half.map((v,k)=>Math.abs(gas.c[k]-C[k])+v))+r;
  function airFraction(s){
    let fraction=1;
    if(gas)for(let k=0;k<3;k++){
      const clearance=gas.half[k]-Math.abs(C[k]-gas.c[k])-r;
      const extra=Math.max(0,...s.v.map(p=>Math.abs(p[k]-gas.c[k])-gas.half[k]));
      if(extra>0)fraction=Math.min(fraction,clearance/(clearance+extra));
    }
    return fraction;
  }
  const directBound=orbitDirectBound(shapes,bank,options.layout,options.boxes,stats);
  const local=[],zero=[0,0,0];
  for(const owner of owners){
    const {l,h,id,side,f}=owner;
    if(id<0){local.push({l,h,id,lo:zero,hi:zero,unbound:id===-2});continue;}
    const s=f.s,gasFraction=airFraction(s);
    if(s.kind!==0 || s.nd>1){
      local.push({l,h,id,lo:zero,hi:zero,unbound:true});continue;
    }
    if(gas && C.some((v,k)=>Math.abs(v-gas.c[k])+r>gas.half[k]))return fail('sphere outside ambient');
    // Even packed faces microscopically outside the ambient box have a
    // bounded gas leg. For a start at least a inside a slab and a hit at
    // most e beyond it, at least a/(a+e) of the segment lies inside.
    const emission=s.emission.map(x=>side?0:x),basis=s.orbitBasis;
    if(!basis && !s.emissionOnly)return fail('missing physical surface coefficients');
    const breaks=[l,h];let uv;
    if(!s.emissionOnly){
      const [o,b,c,d]=s.v,e=minus(b,o),g=minus(d,o);
      if(!c.every((v,k)=>v===b[k]+d[k]-o[k])){local.push({l,h,id,lo:zero,hi:zero,unbound:true});continue;}
      const eg=dot(e,g),ee=dot(e,e),gg=dot(g,g),det=ee*gg-eg*eg;
      if(!(det>0))return fail('singular material chart');
      const dual=[times(along(times(e,gg),g,-eg),1/det),times(along(times(g,ee),e,-eg),1/det)];
      uv=dual.map(v=>onPlane(s,v,o,f.h));
      for(let k=0;k<2;k++){
        const [addr,num]=basis.knots[side].slice(2*k,2*k+2);
        for(let j=1;j<num-1;j++){
          const z=bank[4*(addr+j)],a=uv[k],eq=form(a.c,a.x-z*f.den.x,a.y-z*f.den.y,a.e/4e-13);
          // A knot is continuous. Its numerical band is covered by the
          // neighbouring coefficient ranges in the subsequent enclosure.
          if(Math.hypot(eq.x,eq.y)>0){
            const w=-eq.c/Math.hypot(eq.x,eq.y);
            if(Math.abs(w)<=1)for(const t of [-1,1]){
              const phi=wrap((Math.atan2(eq.y,eq.x)+t*Math.acos(w))/tau);
              if(phi>l && phi<h)breaks.push(phi);
            }
          }
          stats.knotPredicates++;
        }
      }
    }
    breaks.sort((a,b)=>a-b);
    for(let i=0;i+1<breaks.length;i++){
      const a=breaks[i],b=breaks[i+1];if(b===a)continue;
      const lo=[...emission],hi=[...emission];
      let direct=zero,sourceBound;
      if(uv){
        const e=minus(s.v[1],s.v[0]),v=minus(s.v[3],s.v[0]);
        sourceBound=(l,h)=>{
          const range=uv.map(fm=>rangeRatio(fm,f.den,l,h).map(x=>Math.min(1,Math.max(0,x))));
          const points=range[0].flatMap(x=>range[1].map(y=>along(along(s.v[0],e,x),v,y)));
          return directBound(s,side,points);
        };
        direct=sourceBound(a,b);
        const [x,nx,y,ny]=basis.knots[side];
        const U=knotRange(bank,x,nx,...rangeRatio(uv[0],f.den,a,b)),V=knotRange(bank,y,ny,...rangeRatio(uv[1],f.den,a,b));
        if(!U?.length || !V?.length)return fail('invalid material knots');
        const min=[Infinity,Infinity,Infinity],max=[-Infinity,-Infinity,-Infinity];
        for(const [j,u0,u1] of U)for(const [k,v0,v1] of V){
          const addr=basis.bases[side]+j+nx*k;
          for(let ch=0;ch<3;ch++){
            const p=bank[4*addr+ch],q=bank[4*(addr+1)+ch],r=bank[4*(addr+nx)+ch],s=bank[4*(addr+nx+1)+ch];
            stats.coefficientReads+=4;
            for(const u of [u0,u1])for(const v of [v0,v1]){
              const val=(1-v)*((1-u)*p+u*q)+v*((1-u)*r+u*s);
              min[ch]=Math.min(min[ch],val);max[ch]=Math.max(max[ch],val);
            }
          }
        }
        for(let k=0;k<3;k++){lo[k]+=min[k];hi[k]+=max[k];}
      }
      const [near,far]=rangeRatio(f.depth,f.den,a,b);
      for(let k=0;k<3;k++){
        const sigma=gas?.sigma[k]??0,tm=sigma?Math.exp(-sigma*far):1,tM=Math.exp(-sigma*Math.max(0,near)*gasFraction);
        if(lo[k]===0 && hi[k]===0)continue;
        const err=2e-12*(1+Math.max(Math.abs(lo[k]),Math.abs(hi[k])));
        const vals=[lo[k]*tm,lo[k]*tM,hi[k]*tm,hi[k]*tM];lo[k]=Math.min(...vals)-err;hi[k]=Math.max(...vals)+err;
      }
      local.push({l:a,h:b,id,lo,hi,direct,sourceBound,unbound:false});
    }
  }
  if(airField)for(const a of local){
    if(a.id<0)continue;
    const f=faces.find(f=>f.s.i===a.id),fraction=airFraction(f.s);
    if(fraction<0)return fail('sphere outside ambient');
    const distances=(l,h)=>{
      const [x,y]=rangeRatio(f.depth,f.den,l,h);
      return [Math.max(0,x)*fraction,Math.min(maxLength,Math.max(0,y))];
    };
    a.air=airField.fit(a.l,a.h,distances,options.airProof??4096);
    airTerms.push(a.air);
  }
  const skip=options.skip??0,tolerance=options.tolerance??1e-6;
  const blocks=rotationBlocks(rotor,skip,tolerance/16,lightBound,stats);
  if(!blocks)return fail('unbounded angular horizon');
  const maxSupply=local.reduce((v,p)=>Math.max(v,...p.hi.map(Math.abs),...p.lo.map(Math.abs)),0);
  // The laws and their errors hold for all starting phases in this plane.
  // The compact series omits a tail. Cover its maximal supply once.
  const errors=[],boundariesForError=[],maximum=[0,0,0];
  for(const a of local){
    const upper=a.hi.map((v,k)=>(v-a.lo[k])/2+(a.air?.error[k]??0));
    const size=a.hi.map((v,k)=>Math.max(Math.abs(v),Math.abs(a.lo[k]))+
      (a.air?Math.abs(a.air.mean[k])+Math.abs(a.air.gradient[k])+a.air.error[k]:0));
    errors.push({l:a.l-blocks.guard,h:a.h+blocks.guard,upper});
    for(const t of [a.l,a.h])boundariesForError.push({l:t-blocks.guard,h:t+blocks.guard,upper:size});
    for(let k=0;k<3;k++)maximum[k]=Math.max(maximum[k],size[k]);
  }
  const uniformComponentError=!options.deviceProof && uniformRotationBound(rotor,skip,[...errors,...boundariesForError],64,stats)
    .map((v,k)=>v+maximum[k]*blocks.tail[k]+2e-12);
  // The discounted orbit averages light even when the incident supply
  // has physical jumps. Enclose the *summed* positive components before
  // deciding whether they still need a phase-dependent operation.
  let ranges=local.flatMap(a=>{
    if(a.air?.proof){
      const proof=a.air.proof;delete a.air.proof;
      const sourceBound=a.sourceBound;delete a.sourceBound;
      return proof.map(p=>({l:p.l,h:p.h,lo:a.lo.map((v,k)=>v+p.lo[k]),hi:a.hi.map((v,k)=>v+p.hi[k]),
        direct:sourceBound && a.direct.some(v=>v>0)?sourceBound(p.l,p.h).map((v,k)=>Math.min(v,a.direct[k])):zero}));
    }
    const half=.5*(a.h-a.l),sine=Math.sin(tau*Math.min(.25,half));
    const mean=a.air?.mean??zero,g=a.air?.gradient??zero,e=a.air?.error??zero;
    return {l:a.l,h:a.h,direct:a.direct??zero,lo:a.lo.map((v,k)=>v+mean[k]-Math.abs(g[k])*sine-e[k]),
      hi:a.hi.map((v,k)=>v+mean[k]+Math.abs(g[k])*sine+e[k])};
  });
  // Only the identified opaque coefficient and certified first-air
  // components enter here. Direct/optical light still uses its own support.
  stats.componentProofArcs=ranges.length;
  const low=zero.map((_,k)=>Math.min(...ranges.map(a=>a.lo[k]))),
    high=zero.map((_,k)=>Math.max(...ranges.map(a=>a.hi[k]))),weight=rotor.mass(skip);
  const span=side=>ranges.map(a=>({l:a.l-blocks.guard,h:a.h+blocks.guard,
    upper:side?a.hi.map((v,k)=>v-low[k]):a.lo.map((v,k)=>high[k]-v)}));
  let constant;
  for(const period of options.deviceProof?[]:[32,128,512]){
    const max=uniformRotationBound(rotor,skip,span(true),period,stats);
    const min=uniformRotationBound(rotor,skip,span(false),period,stats);
    const upper=max.map((v,k)=>v+low[k]*weight[k]),lower=min.map((v,k)=>high[k]*weight[k]-v);
    const rgb=upper.map((v,k)=>(v+lower[k])/2),error=upper.map((v,k)=>(v-lower[k])/2+1e-14*weight[k]);
    constant={period,lower,upper,rgb,error};
    if(error.every(e=>e<=tolerance))break;
  }
  function selectComponent(constant){
    if(!constant?.error.every(e=>e<=tolerance) || !constant.lower.every(v=>v>0))return null;
    return {kind:'uniform returned surface and air component',rgb:constant.rgb,error:constant.error,
      read:()=>constant.rgb.slice()};
  }
  const domain={center:[...C],radius:r,normal:n,tangent:u,cosine,afterExit:skip};
  const component=selectComponent(constant);
  let directMaximum,pending;
  const prepareDevice=options.deviceProof && (device=>{
    if(!pending)pending=certifyOrbitOnDevice(device,ranges,rotor,skip).then(certificate=>{
      directMaximum=certificate.directMaximum;
      ranges=null;
      return {constant:certificate,component:selectComponent(certificate)};
    }).catch(error=>{pending=undefined;throw error;});
    return pending;
  });
  function evaluate(phase){
    if(!Number.isFinite(phase))throw TypeError('Expected a finite orbit phase');
    phase=wrap(phase);
    const directBound=[0,0,0],unresolvedBound=[0,0,0],lo=[0,0,0],hi=[0,0,0],unbound=[0,0,0],airRGB=[0,0,0],airError=[0,0,0],work={};
    for(const a of local){
      const l=a.l,h=a.h,g=blocks.guard;
      const sums=blocks.interval(phase,l,h,work,a.air?.center),w=a.air?sums.weight:sums;
      // The weight in either rounded endpoint neighbourhood is a
      // separate uncertainty, including near a repeating rotation.
      const wl=blocks.interval(phase,l-g,l+g,work),wh=blocks.interval(phase,h-g,h+g,work);
      for(let k=0;k<3;k++){
        const err=wl[k]+wh[k]+1e-13*rotor.channels[k].total;
        const lower=Math.max(0,w[k]-err),upper=w[k]+err;
        lo[k]+=Math.min(lower*a.lo[k],upper*a.lo[k]);hi[k]+=Math.max(lower*a.hi[k],upper*a.hi[k]);
        if(a.unbound)unbound[k]+=upper;
        // A miss can still receive in-scattering before leaving the box.
        if(a.unbound || (gas?.scatter && !a.air))unresolvedBound[k]+=upper*lightBound;
        else if(a.direct)directBound[k]+=upper*a.direct[k];
        if(a.air){
          const {mean,gradient,error}=a.air;
          const bound=Math.abs(mean[k])+Math.abs(gradient[k])+error[k];
          airRGB[k]+=mean[k]*w[k]+gradient[k]*sums.sine[k];
          airError[k]+=w[k]*error[k]+(err+blocks.tail[k])*bound;
        }
      }
    }
    for(let k=0;k<3;k++){
      const err=blocks.tail[k]*maxSupply+1e-13*(1+Math.max(Math.abs(lo[k]),Math.abs(hi[k])));
      lo[k]-=err;hi[k]+=err;
      const missingTail=blocks.tail[k]*lightBound;
      unresolvedBound[k]+=missingTail+directBound[k];
      directBound[k]=Math.min(directBound[k]+missingTail,directMaximum?.[k]??Infinity);
    }
    return {complete:false,unresolvedBound,directBound,airRGB,airError,rgb:lo.map((v,k)=>(v+hi[k])/2),error:lo.map((v,k)=>(hi[k]-v)/2),lo,hi,unbound,work};
  }
  return {complete:false,domain,evaluate,rotor,blocks,lightBound,prepareDevice,uniformComponentError,constant,component,owners:owners.map(({l,h,id,side})=>({l,h,id,side})),local,airTerms,stats,setupMs:performance.now()-start};
}
