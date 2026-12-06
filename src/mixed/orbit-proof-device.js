// Bound a discounted sum on every starting phase. Each invocation treats a
// closed interval of possible phases, and visits all physical arcs it can
// overlap after a rotation. The temporary proof intervals are never displayed.
const pipelines=new WeakMap();
const proofShader=`
struct Arc { low:vec4f,high:vec4f,direct:vec4f }
struct Result { low:vec4f,high:vec4f,direct:vec4f }
@group(0) @binding(0) var<storage,read> arcs:array<Arc>;
@group(0) @binding(1) var<storage,read> steps:array<vec4f>;
@group(0) @binding(2) var<storage,read_write> output:array<Result>;
@compute @workgroup_size(64) fn certify(@builtin(global_invocation_id) index:vec3u){
  let count=arrayLength(&output);if(index.x>=count){return;}
  let a=f32(index.x)/f32(count);let b=f32(index.x+1u)/f32(count);
  var low=vec3f(0);var high=vec3f(0);var scale=vec3f(0);
  var direct=vec3f(0);var tests=0u;var overlaps=0u;let num=arrayLength(&arcs);
  for(var j=0u;j<arrayLength(&steps);j++){
    let step=steps[j];let start=a+step.w-2e-6;let stop=b+step.w+2e-6;
    let floorStart=floor(start);let first=start-floorStart;let last=stop-floorStart;
    // Compare unwrapped endpoints so minute arcs rounded to one f32
    // position are still included when that position can be reached.
    var left=0u;var right=num;
    while(left<right){let mid=(left+right)/2u;tests++;
      if(arcs[mid].high.w<first){left=mid+1u;}else{right=mid;}}
    var dir=vec3f(0);var lo=vec3f(1e30);var hi=vec3f(-1e30);
    for(var k=left;k<left+num+1u;k++){
      let arc=arcs[k%num];let shift=f32(k/num);
      if(arc.low.w+shift>last){break;}
      lo=min(lo,arc.low.xyz);hi=max(hi,arc.high.xyz);dir=max(dir,arc.direct.xyz);overlaps++;
    }
    direct+=step.xyz*dir;low+=step.xyz*lo;high+=step.xyz*hi;
    scale+=step.xyz*max(abs(lo),abs(hi));
  }
  // Covers the f32 inputs, products and sequential accumulation. Normalised
  // weights sum to one. The scale operand bounds signed cancellation.
  let guard=(4e-7*f32(arrayLength(&steps))+2e-6)*scale+vec3f(1e-30);
  output[index.x]=Result(vec4f(low-guard,f32(tests)),vec4f(high+guard,f32(overlaps)),vec4f(direct*(1.+4e-7*f32(arrayLength(&steps))+2e-6),0));
}`;
export async function certifyOrbitOnDevice(device,ranges,orbit,skip,period=128,intervals=1024){
  if(period<1 || period>512 || intervals<1 || intervals>8192)throw RangeError('Invalid proof dimensions');
  const start=performance.now(),bytes=new Float32Array(12*ranges.length),steps=new Float32Array(4*period);
  const weight=orbit.mass(skip),buffers=[];
  for(const [i,a] of ranges.entries())bytes.set([...a.lo,a.l,...a.hi,a.h,...a.direct,0],12*i);
  for(let j=0;j<period;j++){
    const phase=j*orbit.turn;
    steps.set([...orbit.channels.map(c=>c.loss===0?0:c.loss*(j?Math.exp(j*c.logQ):1)/(-Math.expm1(period*c.logQ))),phase-Math.floor(phase)],4*j);
  }
  function buffer(size,usage){
    const b=device.createBuffer({size,usage});buffers.push(b);return b;
  }
  let timer;
  try{
    let pipeline=pipelines.get(device);
    const compiled=!pipeline;
    if(!pipeline){pipeline=await device.createComputePipelineAsync({layout:'auto',compute:{
      module:device.createShaderModule({code:proofShader}),entryPoint:'certify'}});pipelines.set(device,pipeline);}
    const B=GPUBufferUsage,storage=B.STORAGE|B.COPY_DST,ab=buffer(bytes.byteLength,storage),sb=buffer(steps.byteLength,storage);
    device.queue.writeBuffer(ab,0,bytes);device.queue.writeBuffer(sb,0,steps);
    const size=intervals*48,output=buffer(size,B.STORAGE|B.COPY_SRC),read=buffer(size+16,B.MAP_READ|B.COPY_DST);
    const encoder=device.createCommandEncoder(),timed=device.features.has('timestamp-query');
    const resolve=timed && buffer(256,B.QUERY_RESOLVE|B.COPY_SRC);
    if(timed)timer=device.createQuerySet({type:'timestamp',count:2});
    const pass=encoder.beginComputePass(timed?{timestampWrites:{querySet:timer,beginningOfPassWriteIndex:0,endOfPassWriteIndex:1}}:{});
    const group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),
      entries:[ab,sb,output].map((buffer,binding)=>({binding,resource:{buffer}}))});
    pass.setPipeline(pipeline);pass.setBindGroup(0,group);pass.dispatchWorkgroups(Math.ceil(intervals/64));pass.end();
    encoder.copyBufferToBuffer(output,0,read,0,size);
    if(timed){encoder.resolveQuerySet(timer,0,2,resolve,0);encoder.copyBufferToBuffer(resolve,0,read,size,16);}
    device.queue.submit([encoder.finish()]);await read.mapAsync(GPUMapMode.READ);
    const mapped=read.getMappedRange(),values=new Float32Array(mapped,0,12*intervals);
    const directMaximum=[0,0,0],lower=[Infinity,Infinity,Infinity],upper=[-Infinity,-Infinity,-Infinity];let tests=0,overlaps=0;
    for(let i=0;i<intervals;i++){
      for(let k=0;k<3;k++){lower[k]=Math.min(lower[k],values[12*i+k]*weight[k]);upper[k]=Math.max(upper[k],values[12*i+4+k]*weight[k]);directMaximum[k]=Math.max(directMaximum[k],values[12*i+8+k]*weight[k]);}
      tests+=values[12*i+3];overlaps+=values[12*i+7];
    }
    const ticks=timed && new BigUint64Array(mapped,size,2),gpuMs=timed?Number(ticks[1]-ticks[0])/1e6:null;
    read.unmap();
    const rgb=upper.map((v,k)=>Math.fround((v+lower[k])/2)),error=upper.map((v,k)=>Math.max(v-rgb[k],rgb[k]-lower[k]));
    return {period,intervals,directMaximum,lower,upper,rgb,error,tests,overlaps,gpuMs,compiled,uploads:2,submissions:1,
      bufferBytes:buffers.reduce((sum,b)=>sum+b.size,0),ms:performance.now()-start};
  }finally{timer?.destroy();for(const b of buffers)b.destroy();}
}
