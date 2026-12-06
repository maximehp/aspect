import {dot,poseBasis} from './region-geometry.js';
import {sheetIncidenceShader} from './sheet-incidence.js';
import {sheetEdges,projectSheetEdges,sheetFootprint} from './sheet-coverage.js';
import {packSheetField} from './sheet-field.js';

const prepareCode=`
@group(0) @binding(0) var<storage,read_write> field:array<vec4f>;
@compute @workgroup_size(64) fn prepare(@builtin(global_invocation_id) site:vec3u){
  let job=i32(field[0].w)+i32(site.x);if(job>=i32(arrayLength(&field))){return;}
  let args=vec2i(field[job].xy);let at=args.x;
  if(args.y<0){
    let t=field[at+1].x;field[at]=field[at]/t;field[at+1]=vec4f(1.-1./t,0,0,0);return;
  }
  let eta=1./field[at].x;let c=f32(args.y)/256.;let ct=sqrt(1.-eta*eta*(1.-c*c));
  let a=eta*c+ct;let b=c+eta*ct;let rs=(eta*c-ct)/a;let rp=(c-eta*ct)/b;
  let R=.5*(rs*rs+rp*rp);let dct=eta*eta*c/ct;
  let dR=2.*eta*(ct-c*dct)*(rs/(a*a)+rp/(b*b));
  field[at+1+args.y]=vec4f((1.-R)/(1.+R),-2.*dR/(256.*(1.+R)*(1.+R)),0,0);
}`;

export const sheetMetrics=['samples','primarySupports','successorSupports','visibilityWindows','surfaceReads',
  'solidAngles','mediumSpans','paneReads','mirrorReads','sourceCandidates','incidenceComparisons','boundarySearches','boundaryCandidates','volumeSourceReads','coverageStrips','coverageFallbacks'];
export function sheetFieldShader(source,audited){
  const types=source.slice(source.indexOf('struct Shape'),source.indexOf('const inf='));
  const basis=source.slice(source.indexOf('fn knots('),source.indexOf('fn settled('));
  const charge=name=>audited?'atomicAdd(&counts[(bucket*'+sheetMetrics.length+'u)+'+sheetMetrics.indexOf(name)+'u],1u);':'';
  return types+basis+`
  @group(0) @binding(3) var<storage,read> field:array<vec4f>;
  @group(0) @binding(4) var image:texture_storage_2d<rgba16float,write>;
  ${audited?'@group(0) @binding(5) var<storage,read_write> counts:array<atomic<u32>>;var<private> bucket:u32;':''}
  fn xy(p:vec3f,k:u32)->vec2f{return vec2f(p[(k+1u)%3u],p[(k+2u)%3u]);}
  fn law(id:i32,c:f32)->f32{
    ${charge('paneReads')}
    let at=i32(field[4+3*id].z);if(at==0){return 1.;}
    let x=clamp(abs(c),0.,1.)*256.;let i=min(255,i32(x));let t=x-f32(i);
    let a=field[at+1+i];let b=field[at+2+i];
    return clamp(mix(a.x,b.x,t*t*(3.-2.*t))+t*(1.-t)*((1.-t)*a.y-t*b.y),0.,1.);
  }
  fn trans(p:vec3f,d:vec3f,len:f32)->vec3f{
    let list=vec2i(field[1].xy);var depth=vec3f(0);
    for(var j=0;j<list.y;j++){
      ${charge('mediumSpans')}
      let at=list.x+3*j;let lo=field[at].xyz;let hi=field[at+1].xyz;var a=0.;var b=len;
      for(var k=0;k<3;k++){
        if(d[k]==0.){if(p[k]<lo[k] || p[k]>hi[k]){b= -1.;break;}}
        else{let x=(lo[k]-p[k])/d[k];let y=(hi[k]-p[k])/d[k];a=max(a,min(x,y));b=min(b,max(x,y));}
      }
      depth+=max(0.,b-a)*field[at+2].xyz;
    }return exp(-depth);
  }
  fn segment(p:vec3f,d:vec3f,len:f32,L:vec3f)->vec3f{
    let T=trans(p,d,len);let source=i32(field[1].z);
    if(source==0){return T*L;}${charge('volumeSourceReads')}
    return T*L+(1.-T)*field[source].xyz;
  }
  fn miss(p:vec3f,d:vec3f)->vec3f{
    if(field[1].z==0.){return vec3f(0);}
    return segment(p,d,1e25,vec3f(0));
  }
  fn window(term:vec4f,p:vec2f)->vec4f{
    var q=field[2+3*i32(term.y)];
    let domain=field[i32(term.w)+1];
    if(any(p<domain.xy-1e-5) || any(p>domain.zw+1e-5)){return vec4f(1,1,-1,-1);}
    let bounds=vec3i(field[i32(term.w)].xyz);let open=bounds.z;
    if(((open & 1)!=0 && p.x<=domain.x) || ((open & 2)!=0 && p.y<=domain.y) ||
       ((open & 4)!=0 && p.x>=domain.z) || ((open & 8)!=0 && p.y>=domain.w)){return vec4f(1,1,-1,-1);}
    let list=bounds.xy;
    for(var j=0;j<list.x;j++){
      ${charge('visibilityWindows')}
      let at=i32(field[list.y+j/4][j%4]);let rect=field[at]+field[at+1].x*p.xyxy;
      q=vec4f(max(q.xy,rect.xy),min(q.zw,rect.zw));
    }return q;
  }
  fn edge(x:f32,a:f32,b:f32,z:f32)->f32{let h=length(vec2f(x,z));return x/h*atan2((b-a)*h,h*h+a*b);}
  fn terminal(id:i32,p:vec3f,d:vec3f)->vec3f{
    ${charge('surfaceReads')}
    let s=shapes[id];let k=u32(field[0].x);let header=field[3+3*id];
    let side=u32(dot(s.normal.xyz,d)>0.);var out=bank[i32(s.u.w)].xyz*f32(1u-side);
    let basis=bank[i32(s.indices.x)];if(basis.x<0.){return out;}
    let uv=bilinear(s,p);let b=vec4i(bank[i32(s.indices.y)+i32(side)]);
    let x=knots(b.x,b.y,uv.x);let y=knots(b.z,b.w,uv.y);let at=i32(basis[side])+i32(x.x)+b.y*i32(y.x);
    out+=mix(mix(bank[at].xyz,bank[at+1].xyz,x.y),mix(bank[at+b.y].xyz,bank[at+b.y+1].xyz,x.y),y.y);
    let point=xy(p,k);
    for(var j=0;j<i32(header.w);j++){
      ${charge('sourceCandidates')}let term=field[i32(header.z)+j];let z=term.x-header.x;
      if(z*header.y*f32(1-2*i32(side))<=0.){continue;}
      let rect=window(term,point)-point.xyxy;if(any(rect.zw<=rect.xy)){continue;}
      ${charge('solidAngles')}
      let f=max(0.,(edge(rect.z,rect.y,rect.w,z)-edge(rect.x,rect.y,rect.w,z)+edge(rect.w,rect.x,rect.z,z)-edge(rect.y,rect.x,rect.z,z))*.15915494309);
      let light=shapes[i32(term.y)];var center=light.center.xyz;center[k]=term.x;
      let line=center-p;let len=length(line);let ray=line/len;
      var supply=bank[i32(light.u.w)].xyz;let gate=i32(term.z);
      if(gate>=0 && shapes[gate].normal.w==1.){
        let m=shapes[gate];let t=(m.center[k]-p[k])/ray[k];
        supply*=bank[i32(m.v.w)].xyz*trans(p,ray,t)*trans(p+t*ray,reflect(ray,m.normal.xyz),len-t);
      }else{
        supply*=trans(p,ray,len);
        if(gate>=0){supply*=bank[i32(shapes[gate].v.w)].xyz*law(gate,ray[k]);}
      }
      out+=f*supply*bank[i32(s.v.w)].xyz;
    }return out;
  }
  ${sheetIncidenceShader(charge)}
  fn successor(id:i32,p:vec3f,d:vec3f,k:u32)->vec3f{
    if(d[k]==0.){return miss(p,d);}
    let hdr=field[4+3*id];
    if(hdr.w!=0.){
      let receiver=incidence(i32(hdr.w),p,d,k);if(receiver<0){return miss(p,d);}
      let z=field[3+3*receiver].x;let t=(z-p[k])/d[k];var q=p+t*d;q[k]=z;
      return segment(p,d,t,terminal(receiver,q,d));
    }
    let list=vec2i(hdr.xy);
    for(var j=0;j<list.y;j++){
      ${charge('successorSupports')}
      let term=field[list.x+j];let t=(term.x-p[k])/d[k];if(t<=2e-6){continue;}
      var q=p+d*t;q[k]=term.x;let uv=xy(q,k);let rect=window(term,xy(p,k));
      if(all(uv>=rect.xy) && all(uv<=rect.zw)){return segment(p,d,t,terminal(i32(term.y),q,d));}
    }return miss(p,d);
  }
  fn surface(id:i32,p:vec3f,d:vec3f,k:u32)->vec3f{
    let s=shapes[id];let kind=i32(s.normal.w);if(kind==0){return terminal(id,p,d);}
    let r=successor(id,p,reflect(d,s.normal.xyz),k);let mat=bank[i32(s.v.w)].xyz;
    if(kind==1){${charge('mirrorReads')}return mat*r;}
    let T=law(id,d[k]);return (1.-T)*r+T*mat*successor(id,p,d,k);
  }
  fn fieldRay(p:vec3f,d:vec3f)->vec3f{
    ${charge('samples')}
    let head=vec3i(field[0].xyz);let k=u32(head.x);if(d[k]==0.){return miss(p,d);}
    for(var j=0;j<head.y;j++){
      ${charge('primarySupports')}
      let row=field[head.z+j+select(head.y,0,d[k]>0.)];let t=(row.y-p[k])/d[k];
      if(t<=2e-6){continue;}let id=i32(row.x);var q=p+t*d;q[k]=row.y;
      let uv=xy(q,k);let rect=field[2+3*id];
      if(all(uv>=rect.xy) && all(uv<=rect.zw)){return segment(p,d,t,surface(id,q,d,k));}
    }return miss(p,d);
  }
  ${sheetFootprint(charge,audited)}`;
}

// Both pipelines read the same immutable geometry/settled coefficient buffers
// as the ordinary player. The prepared field buffer is independent of pose.
export function sheetDevice(device,source,field,geo,bank,uniform,audited,observePreparation,programs={},deferJobs=false){
  const packed=packSheetField(field);
  const segments=sheetEdges(field),segmentCount=segments.length/8;
  const maxBytes=Math.min(device.limits.maxStorageBufferBindingSize,device.limits.maxBufferSize);
  if(Math.max(packed.data.byteLength,segments.byteLength)>maxBytes || packed.data.length/4>16777215 ||
    Math.ceil(Math.max(packed.jobs,segmentCount)/64)>device.limits.maxComputeWorkgroupsPerDimension)return;
  const buffer=device.createBuffer({size:packed.data.byteLength,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_DST});
  device.queue.writeBuffer(buffer,0,packed.data);
  const shader=programs.shader??=sheetFieldShader(source,audited);
  observePreparation?.('projectionSelected',{mode:'sheet'},shader);
  const digest=audited && crypto.subtle.digest('SHA-256',new TextEncoder().encode(shader))
    .then(hash=>Array.from(new Uint8Array(hash),x=>x.toString(16).padStart(2,'0')).join(''));
  const pipeline=programs.draw??=device.createComputePipeline({layout:'auto',compute:{module:device.createShaderModule({code:shader}),entryPoint:'draw'}});
  const edges=device.createBuffer({size:segments.byteLength,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_DST});
  const projected=device.createBuffer({size:segmentCount*16,usage:GPUBufferUsage.STORAGE});
  device.queue.writeBuffer(edges,0,segments);
  const project=programs.project??=device.createComputePipeline({layout:'auto',compute:{
    module:device.createShaderModule({code:projectSheetEdges}),entryPoint:'projectEdges'}});
  const edgeGroup=device.createBindGroup({layout:project.getBindGroupLayout(0),
    entries:[edges,uniform,projected].map((buffer,binding)=>({binding,resource:{buffer}}))});
  let pending;
  if(packed.jobs){
    const prep=programs.prep??=device.createComputePipeline({layout:'auto',compute:{module:device.createShaderModule({code:prepareCode}),entryPoint:'prepare'}});
    const group=device.createBindGroup({layout:prep.getBindGroupLayout(0),entries:[{binding:0,resource:{buffer}}]});
    const prepare=e=>{
      const pass=e.beginComputePass();pass.setPipeline(prep);pass.setBindGroup(0,group);
      pass.dispatchWorkgroups(Math.ceil(packed.jobs/64));pass.end();
    };
    if(deferJobs)pending=prepare;
    else{const e=device.createCommandEncoder();prepare(e);device.queue.submit([e.finish()]);}
  }
  const byteSize=256*4*sheetMetrics.length;
  const totals=audited && device.createBuffer({size:byteSize,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_SRC|GPUBufferUsage.COPY_DST});
  const read=audited && device.createBuffer({size:byteSize,usage:GPUBufferUsage.COPY_DST|GPUBufferUsage.MAP_READ});
  let film,group,poseKey;
  const {data,...counts}=packed;
  const stats={...counts,bytes:buffer.size+edges.size,coverageScratchBytes:projected.size,auditBytes:audited?2*byteSize:0,
    segmentCount,edgeProjections:0,preparationDispatches:Number(packed.jobs>0)};
  return {field,buffer,stats,digest,
    encode(e,image,camera,view){
      if(pending){pending(e);pending=undefined;}
      const key=[...camera.position,camera.yaw,camera.pitch,camera.fov,image.width/image.height].join();
      let upload=view;
      if(key!==poseKey){
        const basis=poseBasis(camera,image.width/image.height);
        const dual=v=>v.map(x=>x/dot(v,v));
        upload=new Uint8Array(view.byteLength+64);
        upload.set(view);
        new Float32Array(upload.buffer,view.byteLength).set([basis.p,dual(basis.r),dual(basis.v),basis.d].flatMap(v=>[...v,0]));
        const eye=e.beginComputePass();eye.setPipeline(project);eye.setBindGroup(0,edgeGroup);
        eye.dispatchWorkgroups(Math.ceil(segmentCount/64));eye.end();poseKey=key;stats.edgeProjections++;
      }
      device.queue.writeBuffer(uniform,0,upload);
      if(film!==image){
        const entries=[geo,uniform,bank,buffer].map((b,binding)=>({binding,resource:{buffer:b}}));
        entries.push({binding:4,resource:image.createView()});if(audited)entries.push({binding:5,resource:{buffer:totals}});
        entries.push({binding:6,resource:{buffer:projected}});
        group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),entries});film=image;
      }
      if(audited)e.clearBuffer(totals);
      const pass=e.beginComputePass();pass.setPipeline(pipeline);pass.setBindGroup(0,group);
      pass.dispatchWorkgroups(Math.ceil(image.width/8),Math.ceil(image.height/8));pass.end();
      if(audited)e.copyBufferToBuffer(totals,0,read,0,byteSize);
      return upload.byteLength;
    },
    async operations(){
      if(!audited)return;
      await read.mapAsync(GPUMapMode.READ);const words=new Uint32Array(read.getMappedRange());
      const ops=Object.fromEntries(sheetMetrics.map((key,j)=>[key,Array.from({length:256},(_,i)=>words[i*sheetMetrics.length+j]).reduce((a,b)=>a+b,0)]));
      read.unmap();return ops;
    },
    close(){edges.destroy();projected.destroy();buffer.destroy();if(audited){totals.destroy();read.destroy();}}};
}
