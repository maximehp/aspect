// The scene operands begin with the sphere, its absorption and its incident
// field directory. A source/gate edit replaces operands; the shader contains
// no object indices or camera-specific contours.
import {wholeViewShader} from './whole-view-shader.js';
import {planarSupplyShader} from './sphere-planar-shader.js';
import {sphereAirShader} from './sphere-air-chord.js';
export function forwardSphereOperands(field,folded=false){
  const {ball,glass,packed,words,gateFields}=field,header=folded?18:9,data=Array.from({length:header},()=>0);
  const asFloat=new Float32Array(1),asWord=new Uint32Array(asFloat.buffer);
  const bits=x=>(asFloat[0]=x,asWord[0]);
  if(!field.interiorClear || [...gateFields.values()].some(f=>!f.externalSigma || !f.region.vacuum))return;
  data[8]=Number(field.hasScattering);
  data[0]=ball.i;data[1]=words;data[2]=header;data[3]=gateFields.size;
  for(const w of packed)data.push(w);
  data[4]=data.length;const entries=data.length;
  for(let j=0;j<gateFields.size;j++)data.push(0);
  for(const [j,f] of [...gateFields.values()].entries()){
    const r=f.region;data[entries+j]=data.length;
    data.push(r.gate.i,bits(r.sign),r.lights.length,r.groups.length,...(f.externalSigma??[0,0,0]).map(bits));
    data.push(...r.lights.map(l=>l.id));
    for(const group of r.groups){
      data.push(group.axis,group.ids.length);
      for(let i=0;i<group.ids.length;i++)data.push(group.ids[i],bits(group.offsets[i]));
    }
  }
  data[5]=bits(glass.sigma[0]);data[6]=bits(glass.sigma[1]);data[7]=bits(glass.sigma[2]);
  if(folded){
    if(!Number.isFinite(field.planar?.order))return;
    const at=data.length;data[9]=at;data[10]=field.planar.order;
    for(let k=0;k<3;k++){data[11+k]=bits(field.planar.lo[k]);data[14+k]=bits(field.planar.hi[k]);}
    for(let i=0;i<32*words;i++)data.push(0);
    for(const [id,{packed}] of field.continuations){data[at+id]=data.length;for(const u of packed)data.push(u);}
    const solidAt=data.length;data[17]=solidAt;
    for(let i=0;i<32*words;i++)data.push(0);
    for(const solid of new Set(field.solidReflections.values())){
      const base=data.length;
      for(const id of solid.ids)data[solidAt+id]=base;
      for(const u of solid.packed)data.push(u);
    }
  }
  return Uint32Array.from(data);
}
export const forwardMetrics=['sphereReads','incidenceRoots','returns','outgoingReads','maskComparisons','planeCandidates','planeEdgeTests',
  'paneLaws','emitterTests','groupTests','slatCandidates','filletTests','otherSurfaceReads','paneReflectionLeaves','interrupted','unboundMedia','primaryPlaneTests','slatOffsetComparisons','primarySphereTests','normalizations','returnDirectionNormalizations','meridianLengths','airSeedTests','airCellVisits','airFaceTests','airMomentIntervals','airFallbacks','fallbackBVHNodes','fallbackTetrahedra','fallbackMoments','fallbackMedia','airSeedMiss','airParallel','airProgressMiss','airTies','airUnpaired','airTerminalSlivers','airExteriorExits','materialReads','completeMaterialReads','filletQuadraticRoots','filletQuadraticIntervals','primaryCoverageCalls','coverageMaskTests','coverageClips','coverageAreaTerms','planarReflectionReads','planarAirChords','returnToSphere','unboundSolidReads','unboundPlanarReads','planarSphereCandidates','planarSphereRoots','tangentDepths','solidFrontReflections','solidFrontRoots','solidInteriorInputs','solidReflectorFeedback','solidExitLaws','solidExitRoots','solidExitTransmissions','solidInternalReturns'];
export function forwardSphereShader(source,counted=false,ambient=false,materials=false,convexReceivers=false,folded=false){
  const limit=source.indexOf('fn first(');if(limit<0)throw Error('Unknown incident field layout');
  const prefix=source.slice(0,limit),fillet=prefix.includes('fn fillet(');
  const inc=key=>counted?'atomicAdd(&counts['+forwardMetrics.indexOf(key)+'],1u);':'';
  const geometry=counted && fillet?prefix
    .replace('let stop=cuts[i];if(stop<=start){continue;}','let stop=cuts[i];if(stop<=start){continue;}'+inc('filletQuadraticIntervals'))
    .replace('let root=-b-select(',inc('filletQuadraticRoots')+'let root=-b-select('):prefix;
  return geometry+`
  @group(0) @binding(3) var<storage,read> operands:array<u32>;
  ${counted?'@group(0) @binding(6) var<storage,read_write> counts:array<atomic<u32>>;':''}
  fn word(at:u32)->f32{return bitcast<f32>(operands[at]);}
  fn arcInterval(at:u32,x:f32)->u32{
    let n=operands[at];var lo=0u;var hi=n;
    while(lo<hi){${inc('maskComparisons')}let mid=(lo+hi)/2u;if(word(at+1u+mid)<=x){lo=mid+1u;}else{hi=mid;}}
    return at+1u+n+lo*operands[1];
  }
  fn planeDepth(id:i32,p:vec3f,d:vec3f,limit:f32)->f32{
    let s=shapes[id];let den=dot(s.normal.xyz,d);if(abs(den)<1e-9){return inf;}
    let t=dot(s.normal.xyz,s.center.xyz-p)/den;if(t<=eps || t>=limit){return inf;}
    let q=p+t*d;for(var j=0;j<4;j++){
      ${inc('planeEdgeTests')}if(dot(q-s.vertices[j].xyz,bank[i32(s.indices.z)+j].xyz)< -2e-7){return inf;}
    }return t;
  }
  struct Landing{id:i32,t:f32}
  fn forwardOwnerAt(owner:i32,base:u32,p:vec3f,d:vec3f)->Landing{
    ${inc('outgoingReads')}let axis=select(select(2u,1u,abs(d.y)>=abs(d.z)),0u,abs(d.x)>=max(abs(d.y),abs(d.z)));
    let s=shapes[owner];let links=vec2i(s.pad0.xy);
    var h=Landing(-1,inf);
    for(var j=0;j<links.y;j++){
      let l=bank[links.x+2*j];let axis=bank[links.x+2*j+1].xyz;let den=dot(axis,d);
      if(den<=0.){continue;}
      let id=i32(l.w);let sheet=shapes[id];let axial=dot(p-s.center.xyz,axis);
      if(s.center.w>0. && sheet.center.w==0.){
        if(axial>0.){
          ${inc('tangentDepths')}let radial=cross(p-l.xyz,axis);
          let t=dot(radial,radial)/((s.center.w+axial)*den);let q=p+t*d;var present=true;
          for(var k=0;k<4;k++){
            ${inc('planeEdgeTests')}if(dot(q-sheet.vertices[k].xyz,bank[i32(sheet.indices.z)+k].xyz)< -2e-7){present=false;break;}
          }
          if(present && t<h.t){h=Landing(id,t);if(t==0.){return h;}}
        }
      }else if(distance(l.xyz,p)<4e-7){return Landing(id,0.);}
    }
    let tangentOwner=h.id;
    let addr=base+4u*axis+2u*u32(d[axis]>0.);let dn=abs(d[axis]);
    let u=arcInterval(base+operands[addr],d[(axis+1u)%3u]/dn);
    let v=arcInterval(base+operands[addr+1u],d[(axis+2u)%3u]/dn);
    for(var j=0u;j<operands[1];j++){
      var mask=operands[u+j]&operands[v+j];
      while(mask!=0u){
        let id=i32(32u*j+firstTrailingBit(mask));mask=mask&(mask-1u);
        ${folded?`if(id==i32(operands[0])){
          ${inc('planarSphereCandidates')}let ball=shapes[id].center;let off=p-ball.xyz;let v=cross(off,d);let disc=ball.w*ball.w-dot(v,v);
          if(disc>0.){${inc('planarSphereRoots')}let mid= -dot(off,d);let root=sqrt(disc);let t=select(mid+root,mid-root,mid-root>eps);
            if(t>eps && t<h.t){h=Landing(id,t);}}
          continue;}`:''}
        if(id==tangentOwner){continue;}
        ${inc('planeCandidates')}let t=planeDepth(id,p,d,h.t);if(t<h.t){h=Landing(id,t);}
      }
    }
    if(h.id>=0 && h.id!=tangentOwner){
      let ll=vec2i(shapes[h.id].pad0.xy);
      for(var j=0;j<ll.y;j++){let l=bank[ll.x+2*j];
        if(dot(bank[ll.x+2*j+1].xyz,d)<0. && distance(l.xyz,p+d*h.t)<4e-7){h.id=i32(l.w);break;}
      }
    }return h;
  }
  fn forwardOwner(p:vec3f,d:vec3f)->Landing{return forwardOwnerAt(i32(operands[0]),operands[2],p,d);}
  fn slatBound(at:u32,n:u32,x:f32,after:bool)->u32{
    var lo=0u;var hi=n;while(lo<hi){${inc('slatOffsetComparisons')}let m=(lo+hi)/2u;let z=word(at+2u*m+1u);
      if(z<x || (after && z==x)){lo=m+1u;}else{hi=m;}}
    return lo;
  }
  fn beyondWindow(at:u32,p:vec3f,d:vec3f)->Landing{
    let lights=operands[at+2u];let groups=operands[at+3u];var base=at+7u;var h=Landing(-1,inf);
    for(var i=0u;i<lights;i++){${inc('emitterTests')}let id=i32(operands[base+i]);let t=planeDepth(id,p,d,h.t);
      if(t<h.t){h=Landing(id,t);}
    }
    base+=lights;
    for(var j=0u;j<groups;j++){
      ${inc('groupTests')}let axis=operands[base];let count=operands[base+1u];base+=2u;let atGroup=base;base+=2u*count;
      let s=shapes[operands[atGroup]];
      let half=vec3f(s.vertices[0].w,s.vertices[1].w,s.vertices[2].w);
      let k=select(select(2u,1u,half.y>=half.z),0u,half.x>=max(half.y,half.z));
      let a=(k+1u)%3u;let b=(k+2u)%3u;let A=s.vertices[a].xyz;let B=s.vertices[b].xyz;
      let r= -s.center.w;let o=p-s.center.xyz;let dir=vec2f(dot(A,d),dot(B,d));
      let moment=dot(A,o)*dir.y-dot(B,o)*dir.x;let step=A[axis]*dir.y-B[axis]*dir.x;
      let width=(half[a]-r)*abs(dir.y)+(half[b]-r)*abs(dir.x)+r*length(dir);
      let last=word(atGroup+2u*count-1u);let pad=8e-6*(1.+length(o)+last);
      if(abs(moment)>width+pad+abs(step)*last){continue;}
      var lo=0u;var hi=count;if(abs(step)>1e-12){
        let m=moment/step;let w=(width+pad)/abs(step);lo=slatBound(atGroup,count,m-w,false);hi=slatBound(atGroup,count,m+w,true);
      }
      for(var i=lo;i<hi;i++){
        ${inc('slatCandidates')}
        let id=i32(operands[atGroup+2u*i]);let slat=shapes[id];
        let M=transpose(mat3x3f(slat.vertices[0].xyz,slat.vertices[1].xyz,slat.vertices[2].xyz));
        ${fillet?inc('filletTests')+'let t=fillet(M*(p-slat.center.xyz),M*d,half,r,h.t);if(t>eps && t<h.t){h=Landing(id,t);}':''}
      }
    }return h;
  }
  // The incident-emitter channel is linear. Return every other terminal to
  // its owning field as a separate dependency; counters distinguish those
  // reads when this component is probed in a powered scattering scene.
  ${folded?'@group(0) @binding(9) var<storage,read> neighbors:array<i32>; var<private> remainderCount:u32;':ambient?sphereAirShader(source,inc):''}
  ${materials?`struct FieldRead {point:vec4f,ray:vec4f,gain:vec4f}
  @group(0) @binding(10) var<storage,read_write> fieldReads:array<FieldRead>;
  struct ReadQueue {count:atomic<u32>,x:atomic<u32>,y:u32,z:u32}
  @group(0) @binding(11) var<storage,read_write> readQueue:ReadQueue;
  var<private> lastRead:u32;
  var<private> legWeight:vec3f;
  fn receiverValue(id:i32,p:vec3f,d:vec3f,factor:vec3f)->vec3f{
    let s=shapes[id];if(s.normal.w!=0. && s.normal.w!=2.){${inc('otherSurfaceReads')}return vec3f(0);}
    let emitted=bank[i32(s.u.w)].xyz*f32(s.center.w>=0. && dot(d,s.normal.xyz)<0.);
    if(bank[i32(s.indices.x)].x<0.){return emitted;}
    ${inc('materialReads')}let at=atomicAdd(&readQueue.count,1u);
    if(at<arrayLength(&fieldReads)){
      ${convexReceivers?'atomicAdd(&readQueue.x,1u);':'if(at%32u==0u){atomicAdd(&readQueue.x,1u);}'}
      fieldReads[at]=FieldRead(vec4f(p,f32(id+1)),vec4f(d,f32(lastRead)),vec4f(factor*legWeight,0.));lastRead=at+1u;
    }
    return emitted;
  }`:''}
  ${folded?planarSupplyShader(inc):`fn forwardSupply(p:vec3f,d:vec3f)->vec3f{
    let h=forwardOwner(p,d);var airLight=vec3f(0);
    ${ambient?`airLight=walkAir(p,d,h.t).xyz;`:
      `if(operands[8]!=0u){${inc('unboundMedia')}}`}
    if(h.id<0){return airLight;}
    let s=shapes[h.id];let emission=bank[i32(s.u.w)].xyz*f32(dot(d,s.normal.xyz)<0.);
    for(var j=0u;j<operands[3];j++){
      let at=operands[operands[4]+j];if(i32(operands[at])!=h.id || dot(d,s.normal.xyz)*word(at+1u)<=1e-8){continue;}
      let q=p+h.t*d;${inc('paneReflectionLeaves')}let e=beyondWindow(at,q,d);if(e.id<0){return airLight+emission;}
      let src=shapes[e.id];${materials?'':`if(src.center.w<0.){${inc('otherSurfaceReads')}return airLight+emission;}`}
      let material=bank[i32(s.v.w)];let c=clamp(abs(dot(d,s.normal.xyz)),0.,1.);let eta=1./material.w;
      let ct=sqrt(1.-eta*eta*(1.-c*c));let a=(eta*c-ct)/(eta*c+ct);let b=(c-eta*ct)/(c+eta*ct);
      let R=.5*(a*a+b*b);let T=(1.-R)/(1.+R);${inc('paneLaws')}
      let sigma=vec3f(word(at+4u),word(at+5u),word(at+6u));
      return airLight+emission+exp(-h.t*sigma)*T*material.xyz*${materials?'receiverValue(e.id,q+e.t*d,d,exp(-h.t*sigma)*T*material.xyz)':'(bank[i32(src.u.w)].xyz*f32(dot(d,src.normal.xyz)<0.))'};
    }
    ${materials?`let base=neighbors[0];let extent=bank[base+1].xyz;let center=bank[base].xyz;
      var length=h.t;for(var k=0u;k<3u;k++){
        if(d[k]!=0.){length=min(length,(center[k]+select(-extent[k],extent[k],d[k]>0.)-p[k])/d[k]);}
      }
      return airLight+exp(-length*bank[base+2].xyz)*receiverValue(h.id,p+h.t*d,d,exp(-length*bank[base+2].xyz));`:
      `if(bank[i32(s.indices.x)].x>=0. || s.normal.w!=0.){${inc('otherSurfaceReads')}}return airLight+emission;`}
  }
  `}
  fn forwardSurface(p:vec3f,n:vec3f,d:vec3f)->vec3f{
    ${inc('sphereReads')}let s=shapes[operands[0]];let ior=bank[i32(s.v.w)].w;let eta=1./ior;let c=clamp(-dot(d,n),0.,1.);
    let sin2=eta*eta*(1.-c*c);if(sin2>=1.){${materials?'legWeight=vec3f(1.);':''}return forwardSupply(p,reflect(d,n));}
    ${inc('incidenceRoots')}let ct=sqrt(1.-sin2);
    let a=(eta*c-ct)/(eta*c+ct);let b=(c-eta*ct)/(c+eta*ct);let R=select(.5*(a*a+b*b),0.,ior==1.);
    var out=vec3f(0);if(R>=1e-5){${materials?'legWeight=vec3f(R);':''}out=R*forwardSupply(p,reflect(d,n));}
    let sigma=vec3f(word(5u),word(6u),word(7u));let loss=exp(-2.*s.center.w*ct*sigma);
    var gain=vec3f(eta*eta*(1.-R));var normal=n;var inside=eta*d+(eta*c-ct)*n;
    let turn=cross(n,inside);${inc('meridianLengths')}let sine=length(turn);
    let axis=turn/select(1.,sine,sine>0.);
    while(max(max(gain.x,gain.y),gain.z)>=1e-5){
      ${inc('returns')}${inc('normalizations')}normal=normalize(normal+2.*ct*inside);let q=s.center.xyz+s.center.w*normal;
      // Construction proved the open ball contains no intervening surface.
      // A tangent receiver is reached on the exterior side of its glass exit.
      let tangent=cross(axis,normal)*sine;gain*=loss;let weight=gain*((1.-R)*ior*ior);
      if(max(max(weight.x,weight.y),weight.z)>=1e-5){
        let dir=c*normal+ior*tangent;
        ${materials?'legWeight=weight;':''}out+=weight*forwardSupply(q,dir);
      }
      inside=tangent-ct*normal;gain*=R;
    }return out;
  }`;
}

// An exterior ray can terminate only on one of the finite, emission-only
// sheets or in empty space. The same radiance operation accepts any sphere
// point for subsequent transport. Primary projection also handles a camera
// inside the ball, with an attenuated first partial chord.
export function forwardSphereDevice(device,source,field,geo,bank,uniform,audited,observe){
  if(!field.complete)return;
  const data=forwardSphereOperands(field);if(!data)return;
  const counted=Boolean(audited),inc=key=>counted?'atomicAdd(&counts['+forwardMetrics.indexOf(key)+'],1u);':'';
  // Keep the packet's primary finite-emitter area filter. It integrates
  // projected pixel coverage only; none of its polygons build the response.
  const coverage=source.slice(source.indexOf('fn first('),source.indexOf('fn settled('))
    +source.slice(source.indexOf('fn emitterEdge('),source.indexOf('fn directImage('));
  const measured=coverage.replace('line:vec3f){','line:vec3f){'+inc('coverageClips'))
    .replace('->Poly{\n  var poly=base;', '->Poly{'+inc('coverageMaskTests')+'var poly=base;')
    .replace('let area=aperture(l,p',inc('coverageAreaTerms')+'let area=aperture(l,p');
  const streamed=source.includes('fn classifyCameraPixel(');
  const grid=streamed?'select(2u,4u,view.size.y<=180u)':'2u';
  const code=forwardSphereShader(source,counted)+measured+`
  @group(0) @binding(4) var film:texture_storage_2d<rgba16float,write>;
  fn insideBall(origin:vec3f,d:vec3f,t:f32,n:vec3f)->vec3f{
    let s=shapes[operands[0]];let ior=bank[i32(s.v.w)].w;let c=clamp(dot(n,d),0.,1.);
    let st=ior*ior*(1.-c*c);if(st>=1.){return vec3f(0);}
    let ct=sqrt(1.-st);let a=(ior*c-ct)/(ior*c+ct);let b=(c-ior*ct)/(c+ior*ct);
    let R=select(.5*(a*a+b*b),0.,ior==1.);let sigma=vec3f(word(5u),word(6u),word(7u));
    let loss=exp(-2.*s.center.w*c*sigma);var w=exp(-t*sigma);
    var normal=n;var dir=d;var q=origin+d*t;var out=vec3f(0);
    while(max(max(w.x,w.y),w.z)>=1e-5){
      ${inc('returns')}let gain=w*((1.-R)*ior*ior);
      if(max(max(gain.x,gain.y),gain.z)>=1e-5){out+=gain*forwardSupply(q,normalize(ior*dir+(ct-ior*c)*normal));}
      dir-=2.*c*normal;normal=normalize(normal+2.*c*dir);q=s.center.xyz+s.center.w*normal;w*=R*loss;
    }return out;
  }
  fn primaryLanding(origin:vec3f,d:vec3f)->Landing{
    let id=i32(operands[0]);let ball=shapes[id];${inc('primarySphereTests')}let h=sphereSpan(origin,d,ball);var t=select(h.x,h.y,h.x<=eps);
    if(t<=eps){t=inf;}var owner=id;
    for(var j=0u;j<arrayLength(&shapes);j++){
      if(i32(j)==id){continue;}${inc('primaryPlaneTests')}let depth=planeDepth(i32(j),origin,d,t);
      if(depth<t){t=depth;owner=i32(j);}
    }
    return Landing(select(owner,-1,t==inf),t);
  }
  fn primaryForward(origin:vec3f,d:vec3f,filtered:bool)->vec3f{
    let h=primaryLanding(origin,d);let owner=h.id;let t=h.t;
    if(owner<0){return vec3f(0);}let id=i32(operands[0]);let ball=shapes[id];
    if(owner!=id){
      if(filtered){return vec3f(0);}
      let s=shapes[owner];return bank[i32(s.u.w)].xyz*f32(dot(s.normal.xyz,d)<0.);
    }
    let p=origin+d*t;let n=normalize(p-ball.center.xyz);
    if(dot(n,d)>0.){return insideBall(origin,d,t,n);}return forwardSurface(ball.center.xyz+ball.center.w*n,n,d);
  }
  @compute @workgroup_size(8,8) fn drawForward(@builtin(global_invocation_id) gid:vec3u){
    if(any(gid.xy>=view.size.xy)){return;}
    let side=${grid};let uv=vec2f(gid.xy)+.5-.5*vec2f(view.size.xy);
    let center=view.forward.xyz+view.right.xyz*uv.x-view.up.xyz*uv.y;
    var firstID= -1;var sameOwner=true;
    for(var i=0u;i<4u;i++){
      let off=vec2f(vec2u(i%2u,i/2u))-.5;
      let h=primaryLanding(view.eye.xyz,normalize(center+view.right.xyz*off.x-view.up.xyz*off.y));
      if(i==0u){firstID=h.id;}else{sameOwner=sameOwner && firstID==h.id;}
    }
    let filtered=emitterEdge(view.eye.xyz,center,!sameOwner);
    let count=select(side*side,1u,sameOwner && firstID!=i32(operands[0]));var rgb=vec3f(0.);
    var area=vec3f(0.);if(filtered){${inc('primaryCoverageCalls')}area=primaryEmitter(view.eye.xyz,uv);}
    for(var j=0u;j<count;j++){
      let off=select((vec2f(vec2u(j%side,j/side))+.5)/f32(side)-.5,vec2f(0),count==1u);
      let term=primaryForward(view.eye.xyz,normalize(center+view.right.xyz*off.x-view.up.xyz*off.y),filtered)/f32(count);
      ${streamed?'rgb+=term;':'rgb+=term+select(vec3f(0.),area,j==0u);'}
    }
    ${streamed?'rgb+=area;':''}
    textureStore(film,gid.xy,vec4f(rgb,1.));
  }`;
  observe?.('projectionSelected',{mode:'forward-sphere'},code);
  const pipeline=device.createComputePipeline({layout:'auto',compute:{module:device.createShaderModule({code}),entryPoint:'drawForward'}});
  const buffer=device.createBuffer({size:data.byteLength,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_DST});
  device.queue.writeBuffer(buffer,0,data);
  const auditBytes=4*forwardMetrics.length;
  const counts=counted && device.createBuffer({size:auditBytes,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_SRC|GPUBufferUsage.COPY_DST});
  const read=counted && device.createBuffer({size:auditBytes,usage:GPUBufferUsage.MAP_READ|GPUBufferUsage.COPY_DST});
  const stats={bytes:data.byteLength,mediumCount:1,sphereResponses:1,emissionSheets:field.planes.length,auditBytes:counted?2*auditBytes:0};
  let last,group;
  return {field,stats,encode(cmd,image,camera,view){
    device.queue.writeBuffer(uniform,0,view);
    if(last!==image){last=image;
      const entries=[geo,uniform,bank,buffer].map((buffer,binding)=>({binding,resource:{buffer}}));
      entries.push({binding:4,resource:image.createView()});if(counted)entries.push({binding:6,resource:{buffer:counts}});
      group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),entries});
    }
    if(counted)cmd.clearBuffer(counts);const pass=cmd.beginComputePass();pass.setPipeline(pipeline);pass.setBindGroup(0,group);
    pass.dispatchWorkgroups(Math.ceil(image.width/8),Math.ceil(image.height/8));pass.end();
    if(counted)cmd.copyBufferToBuffer(counts,0,read,0,auditBytes);
    return view.byteLength;
  },async operations(){
    if(!counted)return;
    await read.mapAsync(GPUMapMode.READ);const a=new Uint32Array(read.getMappedRange());
    const totals=Object.fromEntries(forwardMetrics.map((key,j)=>[key,a[j]]));read.unmap();return totals;
  },close(){buffer.destroy();if(counted){counts.destroy();read.destroy();}}};
}

export function forwardReceiverShader(source,counted=false,convexReceivers=false){
  return wholeViewShader(source,counted,true,convexReceivers)+`
  struct FieldRead {point:vec4f,ray:vec4f,gain:vec4f}
  @group(0) @binding(10) var<storage,read_write> fieldReads:array<FieldRead>;
  @compute @workgroup_size(${convexReceivers?1:32}) fn evaluateReceivers(@builtin(global_invocation_id) gid:vec3u){
    if(gid.x>=arrayLength(&fieldReads)){return;}let r=fieldReads[gid.x];if(r.point.w<=0.){return;}
    ${counted?'auditRegionBucket=gid.x%256u;':''}let id=i32(r.point.w)-1;let s=shapes[id];var n=s.normal.xyz;
    if(s.center.w<0.){n=bodyNormal(s,r.point.xyz);}
    let side=i32(dot(n,r.ray.xyz)>0.);let key=2*id+side;
    let radiance=settled(id,r.point.xyz,side,-r.ray.xyz,key,n);
    let emission=bank[i32(s.u.w)].xyz*f32(side==0);
    fieldReads[gid.x].gain=vec4f((radiance-emission)*r.gain.xyz,f32(expr[key].y== -9.));
  }`;
}

export function forwardAirReadShader(source,counted=false){
  const charge=key=>counted?'atomicAdd(&counts['+forwardMetrics.indexOf(key)+'],1u);':'';
  return source.slice(0,source.indexOf('fn first('))+`
  @group(0) @binding(3) var<storage,read> operands:array<u32>;
  ${counted?'@group(0) @binding(6) var<storage,read_write> counts:array<atomic<u32>>;':''}
  struct FieldRead {point:vec4f,ray:vec4f,gain:vec4f}
  @group(0) @binding(10) var<storage,read_write> fieldReads:array<FieldRead>;
  ${sphereAirShader(source,charge)}
  @compute @workgroup_size(1) fn evaluateAir(@builtin(global_invocation_id) gid:vec3u){
    if(gid.x>=arrayLength(&fieldReads)){return;}
    let r=fieldReads[gid.x];if(r.point.w!= -1. && r.point.w!= -2.){return;}
    var value=vec3f(0);
    if(r.point.w== -1.){value=walkAir(r.point.xyz,r.ray.xyz,r.gain.w).xyz;}
    else{value=remainingAir(neighbors[0],r.point.xyz,r.ray.xyz,0.,r.gain.w);}
    fieldReads[gid.x].gain=vec4f(value*r.gain.xyz,f32(remainderCount));
  }`;
}

// Linked reads are output records of this frame. The same camera-independent
// material kernel handles direct, hidden and onward callers. A short queue
// explicitly withholds the result so the caller can retry with its exact size.
export const forwardGatherShader=`
  struct FieldRead {point:vec4f,ray:vec4f,gain:vec4f}
  @group(0) @binding(4) var<storage,read_write> sites:array<vec4f>;
  @group(0) @binding(10) var<storage,read> values:array<FieldRead>;
  @group(0) @binding(11) var<storage,read> queue:vec4u;
  @compute @workgroup_size(32) fn gather(@builtin(global_invocation_id) gid:vec3u){
    let i=gid.x*3u;if(i>=arrayLength(&sites)){return;}
    if(queue.x>arrayLength(&values)){sites[i].w= -1.;return;}
    var accum=sites[i].xyz;var fallback=0.;var unresolved=0.;var next=u32(sites[i].w);
    sites[i+1u].x=f32(next);
    while(next!=0u){let r=values[next-1u];next=u32(r.ray.w);
      if(r.point.w<= -3.){unresolved+=1.;continue;}
      accum+=r.gain.xyz;
      if(r.point.w<0.){fallback+=r.gain.w;}else if(r.gain.w==0.){unresolved+=1.;}}
    sites[i]=vec4f(accum,1.);sites[i+2u].w+=fallback;sites[i+1u].w=unresolved;
  }`;

// Apply the arriving inside-interface value to its two physical inputs.
// A reflected interior input remains in the scene's feedback equation.
export function solidExitShader(source,counted=false){
  const inc=k=>counted?'atomicAdd(&counts['+forwardMetrics.indexOf(k)+'],1u);':'';
  return forwardSphereShader(source,counted,true,true,true,true)+`
  @compute @workgroup_size(1) fn exits(@builtin(global_invocation_id) gid:vec3u){
    let row=fieldReads[gid.x];let nShape=i32(arrayLength(&shapes));let id=i32(-3.-row.point.w)-2*nShape;
    if(id<0 || id>=nShape){return;}let table=operands[operands[17]+u32(id)];if(table==0u){return;}
    let s=shapes[id];let n=normalize(s.normal.xyz);let d=row.ray.xyz;let q=row.point.xyz;
    ${inc('solidExitLaws')}let c=clamp(dot(n,d),0.,1.);let ior=bank[i32(s.v.w)].w;let disc=1.-ior*ior*(1.-c*c);
    var R=1.;var out=vec3f(0);lastRead=u32(row.ray.w);
    if(disc>0.){
      ${inc('solidExitRoots')}let ct=sqrt(disc);let a=(ior*c-ct)/(ior*c+ct);let b=(c-ior*ct)/(c+ior*ct);
      R=select(.5*(a*a+b*b),0.,ior==1.);let t=ior*d+(ct-ior*c)*n;
      legWeight=row.gain.xyz*(1.-R)*ior*ior;
      ${inc('solidExitTransmissions')}out=legWeight*exteriorSupply(q,t,forwardOwnerAt(id,table,q,t),false,table);
    }
    if(R>0.){
      ${inc('solidInternalReturns')}legWeight=row.gain.xyz;recordContinuation(id+nShape,q,reflect(d,n),vec3f(R));
    }
    fieldReads[gid.x]=FieldRead(vec4f(q,0.),vec4f(d,f32(lastRead)),vec4f(out,1.));
  }`;
}
