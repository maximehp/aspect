// Compile occupied tetrahedron/cell pairs for every scattering medium in a
// single dispatch. Only interval decisions close to the CPU plane threshold
// need its original double-precision test. The directory lives with the
// settled scene and serves material, hidden, and camera segments alike.
import {donorGrid,donorPartition} from './donor-partition.js';
const shader=`
@group(0) @binding(0) var<storage,read> inputs:array<vec4f>;
@group(0) @binding(1) var<storage,read_write> rows:array<u32>;
// The support of a cell along a tetrahedron normal is affine in the column
// index. Intersect that half-line with the row using outward or inward rounding.
fn clipped(span:vec2u,m:f32,b:f32,outer:bool,n:u32)->vec2u{
  if(abs(m)<1e-28){return select(vec2u(0),span,b>=0.);}
  let q= -b/m;
  if(q< -1. || q>f32(n)+1.){return select(vec2u(0),span,b>=0.);}
  let pad=select(1.,-1.,outer)*2e-5*(1.+abs(q));
  if(m>0.){return vec2u(max(span.x,u32(clamp(ceil(q+pad),0.,f32(n)))),span.y);}
  return vec2u(span.x,min(span.y,u32(clamp(1.+floor(q-pad),0.,f32(n)))));
}
@compute @workgroup_size(32) fn classify(@builtin(workgroup_id) group:vec3u,@builtin(local_invocation_index) lane:u32){
  let addr=8u*group.x;let origin=vec4u(inputs[addr]);let dims=vec3u(inputs[addr+1u].xyz);
  let low=inputs[addr+2u].xyz;let step=inputs[addr+3u].xyz;
  let k=u32(inputs[addr+1u].w);let a=(k+1u)%3u;let c=(k+2u)%3u;
  let fin=vec3f(origin.xyz+dims);
  for(var j=lane;j<dims[a]*dims[c];j+=32u){
    var cell=origin.xyz;cell[a]+=j%dims[a];cell[c]+=j/dims[a];
    let lo=low+vec3f(cell)*step;let hi=low+(vec3f(cell)+1.)*step;
    var possible=vec2u(0,dims[k]);var certain=possible;var tests=0u;
    for(var p=0u;p<4u;p++){
      let plane=inputs[addr+4u+p];let n=plane.xyz;
      let tol=2e-6*(1.+dot(abs(n),vec3f(1)));
      let intercept=dot(select(lo,hi,n>vec3f(0)),n)+plane.w+tol;
      // Covers conversion of the double grid and plane constant, both cell
      // endpoints, multiply-adds, the slope times any column, and tolerance.
      let err=2e-6*(1.+abs(plane.w)+dot(abs(n),abs(low)+fin*abs(step))+tol);
      let m=n[k]*step[k];tests++;
      possible=clipped(possible,m,intercept+err,true,dims[k]);
      if(possible.x>=possible.y){break;}
      certain=clipped(certain,m,intercept-err,false,dims[k]);
    }
    rows[origin.w+j]=possible.x | (possible.y<<7u) | (certain.x<<14u) | (certain.y<<21u) | (tests<<28u);
  }
}`;
const pipelines=new WeakMap();
function membershipPipeline(device){
  if(!pipelines.has(device)){
    const promise=device.createComputePipelineAsync({layout:'auto',compute:{
      module:device.createShaderModule({code:shader}),entryPoint:'classify'}});
    pipelines.set(device,promise);promise.catch(()=>pipelines.delete(device));
  }
  return pipelines.get(device);
}
export async function prepareDonorMemberships(device,bank,layout,cache,work){
  if(!device.createComputePipelineAsync)return;
  const start=performance.now(),groups=[],data=[];let rowCount=0,sites=0;
  for(let i=0;i<layout.mediumCount;i++){
    const base=bank[4*(layout.mediumBase+i)],tree=bank.subarray(4*(base+4),4*(base+5));
    if(!tree[0])continue;
    const grid=donorGrid(bank,tree);if(!grid)continue;
    groups.push({grid,base,tree});
    for(const d of grid.donors){
      const dims=d.to.map((t,k)=>1+t-d.from[k]),count=dims[0]*dims[1]*dims[2];
      d.axis=dims.indexOf(Math.max(...dims));d.row=rowCount;rowCount+=count/dims[d.axis];sites+=count;
      data.push(...d.from,d.row,...dims,d.axis,...grid.low,0,...grid.invStep.map(v=>1/v),0);
      for(const plane of d.planes)data.push(...plane);
    }
  }
  const jobs=data.length/32,limit=Math.min(device.limits.maxBufferSize,device.limits.maxStorageBufferBindingSize);
  if(!jobs || jobs>device.limits.maxComputeWorkgroupsPerDimension || rowCount>=16777216 || Math.max(4*rowCount,4*data.length)>limit)return;
  const buffers=[];
  function allocate(size,usage){const b=device.createBuffer({size,usage});buffers.push(b);return b;}
  try{
    const packEnd=performance.now(),pipeline=await membershipPipeline(device);
    const input=allocate(data.length*4,GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_DST);
    const masks=allocate(rowCount*4,GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_SRC);
    const read=allocate(masks.size,GPUBufferUsage.COPY_DST|GPUBufferUsage.MAP_READ);
    device.queue.writeBuffer(input,0,Float32Array.from(data));
    const e=device.createCommandEncoder(),pass=e.beginComputePass();
    pass.setPipeline(pipeline);pass.setBindGroup(0,device.createBindGroup({layout:pipeline.getBindGroupLayout(0),
      entries:[input,masks].map((buffer,binding)=>({binding,resource:{buffer}}))}));
    pass.dispatchWorkgroups(jobs);pass.end();e.copyBufferToBuffer(masks,0,read,0,masks.size);device.queue.submit([e.finish()]);
    await read.mapAsync(GPUMapMode.READ);const result=new Uint32Array(read.getMappedRange());
    const deviceEnd=performance.now();
    const indices=cache.donorPartitions??=new Map();
    for(const {grid,tree,base} of groups){
      if(!indices.has(base))indices.set(base,donorPartition(bank,tree,work,{grid,rows:result}));
    }
    let planeTests=0;for(const row of result)planeTests+=row>>>28;
    read.unmap();Object.assign(work,{donorGPUDispatches:1,donorGPUCells:sites,donorGPURows:rowCount,donorGPUPlaneTests:planeTests,donorGPUBytes:input.size+2*masks.size,
      donorGPUReadBytes:masks.size,donorPackMs:packEnd-start,donorPipelineDispatchReadMs:deviceEnd-packEnd,donorDirectoryMs:performance.now()-deviceEnd,donorPreparationMs:performance.now()-start});
  }finally{for(const b of buffers)b.destroy();}
}
