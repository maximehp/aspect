// Stage 4 experiment. The basis is attached to the authored surfaces and its
// second coordinate is translation. Each endpoint uses its own settled bank.
import { lightingShape } from './lighting-zones.js';

const floats = (base64) => new Float32Array(Uint8Array.from(atob(base64), c => c.charCodeAt(0)).buffer);
const unit = (v) => v.map(x => x / Math.hypot(...v));
const uniform = (n) => Array.from({length:n+1}, (_,i) => i/n);
function materialCharts(packet, divisions) {
  const geo = floats(packet.geo), bank = floats(packet.bank), knots = [], indices = [];
  function patch(xs, ys, evaluate) {
    const start = knots.length / 8;
    for (const y of ys) for (const x of xs) knots.push(...evaluate(x,y));
    for (let j=1;j<ys.length;j++) for(let i=1;i<xs.length;i++){
      const d=start+j*xs.length+i, a=d-xs.length-1;
      indices.push(a,a+1,d,a,d,d-1);
    }
  }
  for(let i=0;i<geo.length/44;i++){
    const s=lightingShape(geo,bank,i);
    if(s.r===0){
      const steps=uniform(divisions);
      patch(steps,steps,(u,v)=>{
        const weights=[(1-u)*(1-v),u*(1-v),u*v,(1-u)*v];
        const p=s.c.map((_,k)=>weights.reduce((sum,w,j)=>sum+w*s.v[j][k],0));
        return [...p,i,...s.n,0];
      });
      continue;
    }
    const radius=Math.abs(s.r), rounded=s.r<0;
    const half=s.v.slice(0,3).map((_,k)=>geo[44*i+11+4*k]);
    const core=half.map(h=>h-radius);
    const domain=(k)=>rounded ? [-half[k],-core[k],0,core[k],half[k]] : uniform(divisions).map(t=>2*t-1);
    for(let k=0;k<3;k++) for(const sign of [-1,1]){
      const u=(k+1)%3,v=(k+2)%3;
      patch(domain(u),domain(v),(a,b)=>{
        const local=[0,0,0]; local[k]=sign*(rounded?half[k]:1);local[u]=a;local[v]=b;
        const base=local.map((x,j)=>rounded?Math.max(-core[j],Math.min(core[j],x)):0);
        const dir=unit(local.map((x,j)=>x-base[j]));
        const world=(x)=>rounded?s.c.map((_,j)=>x.reduce((sum,y,l)=>sum+y*s.v[l][j],0)):x;
        const p=world(base.map((x,j)=>x+radius*dir[j])).map((x,j)=>x+s.c[j]);
        return [...p,i,...world(dir),0];
      });
    }
  }
  return {knots:new Float32Array(knots),indices:new Uint32Array(indices),geo,bank};
}

function materialShader(shader) {
  const boundary=shader.indexOf('// Resolve the primary image');
  const signature='fn radiance(eye:vec3f,dir:vec3f)->vec3f{';
  const first='let h=first(q.p,q.d,q.owner);';
  if(boundary<0 || !shader.includes(signature) || !shader.slice(shader.indexOf(signature),boundary).includes(first))
    throw Error('This field program has no supported material entry point.');
  const prefix=shader.slice(0,boundary);
  const start=prefix.indexOf(signature);
  return prefix.slice(0,start)+prefix.slice(start)
    .replace(signature,'fn atContact(eye:vec3f,dir:vec3f,contact:Hit,landing:vec3f)->vec3f{ var initial=true;')
    .replace(first,'var h=contact; let primary=initial; if(!initial){h=first(q.p,q.d,q.owner);} initial=false;')
    .replace('q.p+=q.d*h.t;', 'q.p=select(q.p+q.d*h.t,landing,primary);')+`
    struct Knot {p:vec4f,n:vec4f}
    @group(0) @binding(3) var<storage,read> materialKnots:array<Knot>;
    @group(0) @binding(4) var<storage,read_write> response:array<vec4f>;
    @group(0) @binding(5) var<uniform> batch:vec4u;
    @compute @workgroup_size(1) fn prepare(@builtin(global_invocation_id) id:vec3u){
      let i=id.x+batch.x; let knot=materialKnots[i];let delta=knot.p.xyz-view.eye.xyz;
      let d=normalize(delta);let h=Hit(i32(knot.p.w),length(delta),knot.n.xyz,i32(dot(knot.n.xyz,d)>0));
      response[i]=vec4f(atContact(view.eye.xyz,d,h,knot.p.xyz),1);
    }`;
}

const raster=`
struct Camera {eye:vec4f,right:vec4f,up:vec4f,forward:vec4f}
@group(0) @binding(0) var<uniform> cam:Camera;
struct Vertex {@builtin(position) p:vec4f,@location(0) rgb:vec3f}
@vertex fn vs(@location(0) a:vec3f,@location(1) b:vec3f,@location(2) la:vec3f,@location(3) lb:vec3f)->Vertex{
  let t=cam.eye.w;let p=mix(a,b,t)-cam.eye.xyz;
  return Vertex(vec4f(dot(p,cam.right.xyz),dot(p,cam.up.xyz),.001,dot(p,cam.forward.xyz)),mix(la,lb,t));
}
struct Film {@location(0) display:vec4f,@location(1) linear:vec4f}
@fragment fn fs(v:Vertex)->Film{
  let rgb=vec3f(unpack2x16float(pack2x16float(v.rgb.xy)),unpack2x16float(pack2x16float(v.rgb.zz)).x);
  let c=max(vec3f(0),rgb);let l=c/(1+c);
  let s=select(12.92*l,1.055*pow(l,vec3f(1/2.4))-.055,l>vec3f(.0031308));
  let d=fract(52.9829189*fract(dot(floor(v.p.xy),vec2f(.06711056,.00583715))));
  return Film(vec4f(floor(clamp(s,vec3f(0),vec3f(1))*255+d)/255,1),vec4f(rgb,1));
}`;

export async function prepareMaterialMotion(canvas,packets,camera,{divisions=4,onProgress=()=>{},batchSize=64}={}){
  if(packets.length!==2 || packets[0].shader!==packets[1].shader || !Number.isInteger(divisions) || divisions<2)
    throw Error('Motion needs two corresponding settled programs and a valid surface subdivision.');
  const pose=JSON.stringify(camera);
  const adapter=await navigator.gpu.requestAdapter(), device=await adapter.requestDevice();
  const context=canvas.getContext('webgpu'),format=navigator.gpu.getPreferredCanvasFormat(),queue=device.queue;
  const errors=[];device.addEventListener('uncapturederror',e=>errors.push(e.error.message));
  const validate=()=>{if(errors.length)throw Error(errors.join('\n'));};
  const buffer=(data,usage)=>{
    const b=device.createBuffer({size:data.byteLength,usage:usage|GPUBufferUsage.COPY_DST});
    queue.writeBuffer(b,0,data);return b;
  };
  try{
    const meshes=packets.map(p=>materialCharts(p,divisions)),count=meshes[0].knots.length/8;
    if(meshes[1].knots.length!==count*8 || meshes[1].indices.length!==meshes[0].indices.length)
      throw Error('Material chart topology changed.');
    const tick=(phase,units,total)=>onProgress({phase,units,total,now:performance.now()});
    await tick('material charts',2,2);
    const code=materialShader(packets[0].shader),module=device.createShaderModule({code});
    const check=async(shader)=>{
      const errors=(await shader.getCompilationInfo()).messages.filter(m=>m.type==='error');
      if(errors.length)throw Error(errors.map(m=>m.lineNum+' '+m.message).join('\n'));
    };
    await check(module);
    const prepare=await device.createComputePipelineAsync({layout:'auto',compute:{module,entryPoint:'prepare'}});
    const uniformView=new Float32Array(44); uniformView.set(camera.position);
    const eye=buffer(uniformView,GPUBufferUsage.UNIFORM),offset=buffer(new Uint32Array(4),GPUBufferUsage.UNIFORM);
    const entries=(resources)=>resources.map(([binding,b])=>({binding,resource:{buffer:b}}));
    const surfaces=[],colors=[];
    for(const [endpoint,m] of meshes.entries()){
      const positions=buffer(m.knots,GPUBufferUsage.STORAGE|GPUBufferUsage.VERTEX);
      const radiance=device.createBuffer({size:count*16,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.VERTEX|GPUBufferUsage.COPY_SRC});
      const geo=buffer(m.geo,GPUBufferUsage.STORAGE),bank=buffer(m.bank,GPUBufferUsage.STORAGE);
      const group=device.createBindGroup({layout:prepare.getBindGroupLayout(0),entries:entries([[0,geo],[1,eye],[2,bank],[3,positions],[4,radiance],[5,offset]])});
      for(let i=0;i<count;i+=batchSize){
        queue.writeBuffer(offset,0,new Uint32Array([i,0,0,0]));
        const enc=device.createCommandEncoder(),pass=enc.beginComputePass();
        pass.setPipeline(prepare);pass.setBindGroup(0,group);pass.dispatchWorkgroups(Math.min(batchSize,count-i));pass.end();
        queue.submit([enc.finish()]);await queue.onSubmittedWorkDone();validate();
        await tick('settled material knots',endpoint*count+Math.min(count,i+batchSize),2*count);
      }
      surfaces.push(positions);colors.push(radiance);geo.destroy();bank.destroy();
    }
    eye.destroy();offset.destroy();
    const index=buffer(meshes[0].indices,GPUBufferUsage.INDEX), uniforms=buffer(new Float32Array(16),GPUBufferUsage.UNIFORM);
    const drawModule=device.createShaderModule({code:raster});
    await check(drawModule);
    const pipeline=await device.createRenderPipelineAsync({layout:'auto',
      vertex:{module:drawModule,entryPoint:'vs',buffers:[32,32,16,16].map((arrayStride,shaderLocation)=>({arrayStride,attributes:[{shaderLocation,format:'float32x3',offset:0}]}))},
      fragment:{module:drawModule,entryPoint:'fs',targets:[{format},{format:'rgba16float'}]},
      depthStencil:{format:'depth32float',depthWriteEnabled:true,depthCompare:'greater'}});
    const group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),entries:entries([[0,uniforms]])});
    context.configure({device,format,alphaMode:'opaque',usage:GPUTextureUsage.RENDER_ATTACHMENT|GPUTextureUsage.COPY_SRC});
    let depth,linear,frame=0;
    const program=[...packets.map(p=>p.field),pose,divisions].join('/');
    return {canvas,program,count,triangles:meshes[0].indices.length/3,errors,
      async project(t,currentCamera,[w,h],capture=false){
        if(JSON.stringify(currentCamera)!==pose || !(t>=0&&t<=1))throw Error('Input outside prepared motion.');
        let resized=!depth||w!==canvas.width||h!==canvas.height;
        if(resized){
          depth?.destroy();linear?.destroy();canvas.width=w;canvas.height=h;
          depth=device.createTexture({size:[w,h],format:'depth32float',usage:GPUTextureUsage.RENDER_ATTACHMENT});
          linear=device.createTexture({size:[w,h],format:'rgba16float',usage:GPUTextureUsage.RENDER_ATTACHMENT|GPUTextureUsage.COPY_SRC});
        }
        const {yaw,pitch,fov,position}=camera,c=Math.cos(yaw),s=Math.sin(yaw),v=Math.cos(pitch),q=Math.sin(pitch);
        const f=1/Math.tan(fov/2),fx=f*h/w;
        queue.writeBuffer(uniforms,0,new Float32Array([...position,t,c*fx,0,s*fx,0,-s*q*f,v*f,c*q*f,0,s*v,q,-c*v,0]));
        const texture=context.getCurrentTexture(),enc=device.createCommandEncoder();
        const pass=enc.beginRenderPass({colorAttachments:[texture,linear].map(tex=>({view:tex.createView(),loadOp:'clear',storeOp:'store',clearValue:{r:0,g:0,b:0,a:1}})),
          depthStencilAttachment:{view:depth.createView(),depthLoadOp:'clear',depthStoreOp:'discard',depthClearValue:0}});
        pass.setPipeline(pipeline);pass.setBindGroup(0,group);
        [...surfaces,...colors].forEach((b,i)=>pass.setVertexBuffer(i,b));
        pass.setIndexBuffer(index,'uint32');pass.drawIndexed(meshes[0].indices.length);pass.end();
        const copies=capture?[texture,linear].map((tex,i)=>{
          const stride=Math.ceil(w*(i?8:4)/256)*256;
          const b=device.createBuffer({size:stride*h,usage:GPUBufferUsage.COPY_DST|GPUBufferUsage.MAP_READ});
          enc.copyTextureToBuffer({texture:tex},{buffer:b,bytesPerRow:stride},[w,h]);return {b,stride,bytes:w*(i?8:4)};
        }):[];
        queue.submit([enc.finish()]);await queue.onSubmittedWorkDone();validate();
        const read=async()=>Promise.all(copies.map(async({b,stride,bytes},i)=>{
          await b.mapAsync(GPUMapMode.READ);const src=new Uint8Array(b.getMappedRange()),out=new Uint8Array(bytes*h);
          for(let y=0;y<h;y++)out.set(src.subarray(y*stride,y*stride+bytes),y*bytes);
          if(!i && format==='bgra8unorm')for(let j=0;j<out.length;j+=4)[out[j],out[j+2]]=[out[j+2],out[j]];
          b.unmap();b.destroy();return out;
        }));
        return {published:true,approximate:true,frame:++frame,t,resized,uniformBytes:64,triangles:meshes[0].indices.length/3,read:capture?read:undefined};
      },close(){context.unconfigure();device.destroy();}};
  }catch(e){device.destroy();throw e;}
}
