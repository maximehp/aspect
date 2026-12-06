// The color path writes directly to the canvas. Readback is a separate bounded validation operation.
export const fieldShader = `
struct Audit {rgb:vec4f,hit:vec4f,indirect:vec4f}
@group(0) @binding(3) var<storage,read_write> audit:array<Audit>;
@group(0) @binding(4) var<storage,read> sites:array<vec4f>;
fn poseReflected(id:i32,p:vec3f,n:vec3f,keys:PointKey,pLow:vec3f)->vec4f{
 let live=u32(bank[0].w);
 if(live==0u){return reflected(id,p,n,keys,pLow);}
 let i=u32(id);let rec=bank[live+2+i];let base=u32(rec.x);
 let now=shapes[i];var oldP=p;var oldN=n;var low=pLow;
 if(rec.z!=0){
   let old=shapes[i+u32(bank[0].z)];let A=mat3x3f(now.u.xyz,now.v.xyz,now.n.xyz);let B=mat3x3f(old.u.xyz,old.v.xyz,old.n.xyz);
   oldP=old.center.xyz+B*((p-now.center.xyz)*A);oldN=B*(n*A);low=vec3f(0);
 }
 let f=reflected(id,oldP,oldN,keys,low);var gain=vec3f(1);
 if(now.center.w==0){
   let side=u32(dot(now.n.xyz,n)<0);
   if(rec.w==2){
     let d=(p-now.center.xyz)+(pLow-now.centerLow.xyz);
     let uv=clamp(0.5*(vec2f(1)+vec2f(dot(now.u.xyz,d),dot(now.v.xyz,d))),vec2f(0),vec2f(1));
     let a=base+4*side;gain+=mix(mix(bank[a].xyz,bank[a+1].xyz,uv.x),mix(bank[a+2].xyz,bank[a+3].xyz,uv.x),uv.y);
   }else{gain+=bank[base+side].xyz;}
 }
 else{
   let local=n*mat3x3f(now.u.xyz,now.v.xyz,now.n.xyz);
   let w=local*local;
   for(var j=0u;j<3;j++){
     let side=u32(local[j]<0);let value=bank[base+2*j+side].xyz;
     if(rec.w==0){gain+=w[j]*value;}
     else{let k=(j+1)%3;let pair=base+6+4*j+2*side+u32(local[k]<0);
       gain+=w[j]*w[j]*value+2*w[j]*w[k]*bank[pair].xyz;}
   }
 }
 if(bank[live].w!=0 && rec.z==0 && any(gain!=vec3f(1)) && any(f.xyz!=vec3f(0))){
   let count=u32(bank[0].z);var unfilled=1.0;
   for(var j=0u;j<count;j++){
     if(bank[live+2+j].z==0){continue;}
     let current=roundMass(shapes[j],p,n);let old=roundMass(shapes[count+j],p,n);
     let mass=select(max(current,old),abs(current-old),bank[live].w==2);
     unfilled*=1-clamp(mass,0,1);
   }
   gain=vec3f(1)+(1-unfilled)*(gain-1);
 }
 var contactGainRGB=gain;
 if(now.center.w==0 && rec.w==3){contactGainRGB=1+bank[base+2+u32(dot(now.n.xyz,n)<0)].xyz;}
 return vec4f(driveResponse(u32(bank[live+1].w),i,p,n,pLow,keys,f.xyz,gain,contactGainRGB),f.w);
}
fn sampleSurface(id:i32,p:vec3f,n:vec3f,keys:PointKey,pLow:vec3f)->Audit {
 if(id<0){return Audit(vec4f(0),vec4f(0,0,0,-1),vec4f(0));}
 if(view.intensity.w==2){
   let count=u32(bank[0].z);let live=u32(bank[0].w);
   for(var j=0u;j<count;j++){if(bank[live+2+j].z!=0){
     return Audit(vec4f(massDetails(shapes[count+j],p,n),1),vec4f(n,f32(id)),vec4f(massDetails(shapes[j],p,n),0));
   }}
 }
 let f=poseReflected(id,p,n,keys,pLow);var value=f.xyz;if(f.w!=0){value+=direct(id,p,n,false,keys);}
 var blocker=-2.0;
 if(view.intensity.w>0){blocker=f32(trace(p,Ray(view.lamp.xyz-p,vec3f(0),vec2u(0)),id,1.0,false,keys).id);}
 return Audit(vec4f(value,f.w),vec4f(n,f32(id)),vec4f(f.xyz,blocker));
}
fn pixelAt(ix:vec2u)->Audit {
 let d=cameraRay(ix);let h=trace(view.eye.xyz,d,-1,INF,false,PointKey());
 if(h.id<0){return Audit(vec4f(0),vec4f(0,0,0,-1),vec4f(0));}
 let t=vec2f(h.t,h.tLow);var p=vec3f(rayPoint(0,t,d).x,rayPoint(1,t,d).x,rayPoint(2,t,d).x);
 let s=shapes[h.id];
 var pLow=vec3f(0);
 if(s.center.w!=0 || s.edgeU.w==0){
   let wr=wideRay(ix);var wt=wide(t.x,t.y);
   if(s.center.w==0){wt=obliqueTime(s,wr);}
   for(var k=0u;k<3;k++){let z=combine(wr.eye[k],fixedProduct(wr.d[k],wt),1);p[k]=asFloat(z);pLow[k]=asFloat(combine(z,scalarDigits(p[k]),-1));}
 }
 else if(s.edgeU.w!=0){
   let uv=vec2f(p[u32(s.edgeU.x)],p[u32(s.edgeV.x)]);let lo=vec2f(s.edgeU.y,s.edgeV.y);let hi=vec2f(s.edgeU.z,s.edgeV.z);
   if(any(min(uv-lo,hi-uv)<vec2f(1e-5))){
     let wideR=wideRay(ix);let k=u32(s.centerLow.w);let delta=planeOffset(s,k,wideR);
     let time=asFloat(delta)/asFloat(wideR.d[k]);let residual=combine(delta,fixedProduct(scalarDigits(time),wideR.d[k]),-1);
     let param=combine(scalarDigits(time),scalarDigits(asFloat(residual)/asFloat(wideR.d[k])),1);
     p=accuratePoint(wideR,param);p[k]=s.center[k];
   }
 }
 return sampleSurface(h.id,p,h.n,roundedKey(p),pLow);
}
@compute @workgroup_size(64) fn check(@builtin(global_invocation_id) gid:vec3u){
 let j=gid.x;if(j>=arrayLength(&audit)){return;}
 if(arrayLength(&sites)>1){let i=6*j;let s=sites[i];let keys=PointKey(array<vec4u,3>(vec4u(sites[i+2]),vec4u(sites[i+3]),vec4u(sites[i+4])));audit[j]=sampleSurface(i32(s.w),s.xyz,sites[i+1].xyz,keys,sites[i+5].xyz);}
 else {audit[j]=pixelAt(view.size.zw+vec2u(j%u32(view.eye.w),j/u32(view.eye.w)));}
}
@group(0) @binding(5) var<storage,read_write> owners:array<i32>;
@compute @workgroup_size(64) fn primaryOwners(@builtin(global_invocation_id) gid:vec3u){
 let j=gid.x;if(j>=arrayLength(&owners)){return;}
 let ix=view.size.zw+vec2u(j%view.size.x,j/view.size.x);
 owners[j]=trace(view.eye.xyz,cameraRay(ix),-1,INF,false,PointKey()).id;
}
@vertex fn vs(@builtin(vertex_index) i:u32)->@builtin(position) vec4f{
 let v=array<vec2f,3>(vec2f(-1,-1),vec2f(3,-1),vec2f(-1,3));
 return vec4f(v[i],0,1);
}
@fragment fn fs(@builtin(position) p:vec4f)->@location(0) vec4f{
 let a=pixelAt(vec2u(p.xy));
 if(a.rgb.w<0){discard;}
 let linear=a.rgb.xyz/(1+a.rgb.xyz);
 return vec4f(select(12.92*linear,1.055*pow(linear,vec3f(1/2.4))-0.055,linear>vec3f(.0031308)),1);
}`;
export async function fieldDevice(canvas, source, { verifyCanvas = false } = {}) {
  const adapter = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' });
  if (!adapter) throw Error('WebGPU adapter unavailable');
  const device = await adapter.requestDevice();
  const info = adapter.info;
  const adapterInfo = Object.fromEntries(
    ['vendor', 'architecture', 'device', 'description', 'isFallbackAdapter'].map((k) => [k, info[k]]),
  );
  const mod = device.createShaderModule({ code: source + fieldShader });
  const diagnostics = (await mod.getCompilationInfo()).messages.filter((s) => s.type === 'error');
  if (diagnostics.length) throw Error(diagnostics.map((d) => d.lineNum + ' ' + d.message).join('\n'));
  const compute = await device.createComputePipelineAsync({
    layout: 'auto',
    compute: { module: mod, entryPoint: 'check' },
  });
  const ownerPipe = await device.createComputePipelineAsync({
    layout: 'auto',
    compute: { module: mod, entryPoint: 'primaryOwners' },
  });
  const format = navigator.gpu.getPreferredCanvasFormat(),
    ctx = canvas.getContext('webgpu');
  ctx.configure({
    device,
    format,
    alphaMode: 'opaque',
    usage: GPUTextureUsage.RENDER_ATTACHMENT | (verifyCanvas ? GPUTextureUsage.COPY_SRC : 0),
  });
  const render = await device.createRenderPipelineAsync({
    layout: 'auto',
    vertex: { module: mod, entryPoint: 'vs' },
    fragment: { module: mod, entryPoint: 'fs', targets: [{ format }] },
    primitive: { topology: 'triangle-list' },
  });
  function buffer(size, usage) {
    return device.createBuffer({ size, usage });
  }
  function upload(a, usage) {
    const b = buffer(a.byteLength, usage | GPUBufferUsage.COPY_DST);
    device.queue.writeBuffer(b, 0, a);
    return b;
  }
  const uniform = buffer(176, GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST),
    dummy = upload(new Float32Array(4), GPUBufferUsage.STORAGE);
  let shapeData, bankData, shapes, bank, group;
  let deviceCopyBytes = 0,
    bankGrowths = 0;
  let uploaded = 0,
    geometryWrites = 0,
    coefficientWrites = 0,
    viewWrites = 0;
  function replace(old, prior, next, recordWords, recordWrite) {
    if (!old || prior.length !== next.length) {
      old?.destroy();
      uploaded += next.byteLength;
      recordWrite();
      return upload(next, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC);
    }
    const first = new Uint32Array(prior.buffer, prior.byteOffset, prior.length),
      second = new Uint32Array(next.buffer, next.byteOffset, next.length);
    let start = -1;
    for (let j = 0; j <= first.length; j += recordWords) {
      let changed = false;
      for (let k = j; k < Math.min(first.length, j + recordWords); k++)
        if (first[k] !== second[k]) {
          changed = true;
          break;
        }
      if (changed && start < 0) start = j;
      if (!changed && start >= 0) {
        device.queue.writeBuffer(old, start * 4, next.subarray(start, j));
        uploaded += (j - start) * 4;
        recordWrite();
        start = -1;
      }
    }
    return old;
  }
  const bindings = () =>
    [shapes, uniform, bank].map((buffer, binding) => ({ binding, resource: { buffer } }));
  const counts = () => ({
    residentBytes: shapes.size + bank.size + uniform.size,
    uploaded,
    deviceCopyBytes,
    bankGrowths,
    geometryWrites,
    coefficientWrites,
    viewWrites,
  });
  function prepare(geo, field) {
    shapes = replace(shapes, shapeData, geo, 44, () => geometryWrites++);
    bank = replace(bank, bankData, field, 4, () => coefficientWrites++);
    shapeData = geo.slice();
    bankData = field.slice();
    group = device.createBindGroup({ layout: render.getBindGroupLayout(0), entries: bindings() });
    return counts();
  }
  function patch(records) {
    const target = { geo: [shapes, shapeData, 44], bank: [bank, bankData, 4] };
    let needed = bankData.length;
    for (const { name, start, words } of records) {
      const t = target[name];
      if (
        !t ||
        !Number.isSafeInteger(start) ||
        start < 0 ||
        start % t[2] !== 0 ||
        !(words instanceof Float32Array) ||
        words.length % t[2] !== 0 ||
        (name === 'geo' && start + words.length > t[1].length) ||
        (name === 'bank' &&
          4 * (start + words.length) >
            Math.min(device.limits.maxStorageBufferBindingSize, device.limits.maxBufferSize))
      )
        throw Error('Invalid device update range');
      if (name === 'bank') needed = Math.max(needed, start + words.length);
    }
    if (needed > bankData.length) {
      const next = buffer(
        4 * needed,
        GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC | GPUBufferUsage.COPY_DST,
      );
      const encoder = device.createCommandEncoder();
      encoder.copyBufferToBuffer(bank, 0, next, 0, bank.size);
      device.queue.submit([encoder.finish()]);
      deviceCopyBytes += bank.size;
      bankGrowths++;
      bank.destroy();
      bank = next;
      const shadow = new Float32Array(needed);
      shadow.set(bankData);
      bankData = shadow;
      target.bank = [bank, bankData, 4];
      group = device.createBindGroup({ layout: render.getBindGroupLayout(0), entries: bindings() });
    }
    for (const { name, start, words } of records) {
      const [buffer, prior] = target[name];
      device.queue.writeBuffer(buffer, 4 * start, words);
      prior.set(words, start);
      uploaded += words.byteLength;
      if (name === 'geo') geometryWrites++;
      else coefficientWrites++;
    }
    return counts();
  }
  function camera(bytes) {
    device.queue.writeBuffer(uniform, 0, bytes);
    viewWrites++;
  }
  async function project(bytes, w, h, verifySites) {
    if (verifySites && !verifyCanvas) throw Error('Canvas verification was not configured');
    if (canvas.width !== w) canvas.width = w;
    if (canvas.height !== h) canvas.height = h;
    camera(bytes);
    const texture = ctx.getCurrentTexture(),
      enc = device.createCommandEncoder();
    const pass = enc.beginRenderPass({
      colorAttachments: [
        { view: texture.createView(), clearValue: [0, 0, 0, 1], loadOp: 'clear', storeOp: 'store' },
      ],
    });
    pass.setPipeline(render);
    pass.setBindGroup(0, group);
    pass.draw(3);
    pass.end();
    let read;
    try {
      if (verifySites) {
        read = buffer(4 * verifySites.length, GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ);
        verifySites.forEach(([x, y], j) =>
          enc.copyTextureToBuffer({ texture, origin: [x, y, 0] }, { buffer: read, offset: 4 * j }, [1, 1, 1]),
        );
      }
      device.queue.submit([enc.finish()]);
      if (!read) {
        await device.queue.onSubmittedWorkDone();
        return counts();
      }
      await read.mapAsync(GPUMapMode.READ);
      const rgba = new Uint8Array(read.getMappedRange());
      const rgb = verifySites.map((_, j) =>
        (format === 'bgra8unorm' ? [2, 1, 0] : [0, 1, 2]).map((k) => rgba[4 * j + k]),
      );
      read.unmap();
      return rgb;
    } finally {
      read?.destroy();
    }
  }
  async function inspect(bytes, count, width, siteData) {
    if (siteData && count > 65536) {
      if (siteData.length !== 24 * count) throw Error('Mismatched surface array');
      const out = new Float32Array(count * 12);
      for (let at = 0; at < count; at += 65536) {
        const n = Math.min(65536, count - at);
        out.set(await inspect(bytes, n, n, siteData.subarray(24 * at, 24 * (at + n))), 12 * at);
      }
      return out;
    }
    if (!Number.isSafeInteger(count) || count < 1 || count > 65536) throw Error('Invalid audit strip size');
    new Float32Array(bytes.buffer, bytes.byteOffset, 28)[3] = width;
    camera(bytes);
    const output = buffer(count * 48, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC),
      read = buffer(count * 48, GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ);
    const sites = siteData ? upload(siteData, GPUBufferUsage.STORAGE) : dummy;
    if (siteData && siteData.length !== 24 * count) throw Error('Mismatched surface array');
    try {
      const bind = device.createBindGroup({
        layout: compute.getBindGroupLayout(0),
        entries: [
          ...bindings(),
          { binding: 3, resource: { buffer: output } },
          { binding: 4, resource: { buffer: sites } },
        ],
      });
      const enc = device.createCommandEncoder(),
        pass = enc.beginComputePass();
      pass.setPipeline(compute);
      pass.setBindGroup(0, bind);
      pass.dispatchWorkgroups(Math.ceil(count / 64));
      pass.end();
      enc.copyBufferToBuffer(output, 0, read, 0, count * 48);
      device.queue.submit([enc.finish()]);
      await read.mapAsync(GPUMapMode.READ);
      const result = new Float32Array(read.getMappedRange().slice(0));
      read.unmap();
      return result;
    } finally {
      output.destroy();
      read.destroy();
      if (siteData) sites.destroy();
    }
  }
  async function inspectOwners(bytes, count) {
    if (count < 1 || count > 65536) throw Error('Invalid primary strip size');
    camera(bytes);
    const size = count * 4,
      output = buffer(size, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC),
      read = buffer(size, GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ);
    try {
      const entries = [...bindings(), { binding: 5, resource: { buffer: output } }];
      const group = device.createBindGroup({ layout: ownerPipe.getBindGroupLayout(0), entries });
      const enc = device.createCommandEncoder(),
        pass = enc.beginComputePass();
      pass.setPipeline(ownerPipe);
      pass.setBindGroup(0, group);
      pass.dispatchWorkgroups(Math.ceil(count / 64));
      pass.end();
      enc.copyBufferToBuffer(output, 0, read, 0, size);
      device.queue.submit([enc.finish()]);
      await read.mapAsync(GPUMapMode.READ);
      const result = new Int32Array(read.getMappedRange().slice(0));
      read.unmap();
      return result;
    } finally {
      output.destroy();
      read.destroy();
    }
  }
  return { adapterInfo, prepare, patch, project, inspect, inspectOwners, counts };
}
