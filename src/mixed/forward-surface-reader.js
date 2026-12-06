// A scene-space read, independent of a view, a drawing target and a resize.
// Each batch returns the included radiance and the unresolved optical leaves.
// Pipeline and field buffers live for the lifetime of this prepared response.
import {forwardAirReadShader,forwardGatherShader,forwardReceiverShader,forwardSphereOperands,forwardSphereShader,solidExitShader} from './forward-sphere-device.js';
import {splitClosedMaterial} from './opaque-domain-shader.js';
import {solidChordShader} from './solid-chord-shader.js';
import {along,minus,unit} from './region-geometry.js';
export async function createForwardSurfaceReader(device,source,f,geo,bank){
  const field=f.preparedMaterials,air=f.prepareAmbient(),data=f.readerOperands??forwardSphereOperands(f,true);
  if(!field || !air || !data)return;
  const owned=[];
  function immutable(a,uniform=false){
    const b=device.createBuffer({size:Math.max(16,a.byteLength),usage:(uniform?GPUBufferUsage.UNIFORM:GPUBufferUsage.STORAGE)|GPUBufferUsage.COPY_DST});
    owned.push(b);if(a.byteLength)device.queue.writeBuffer(b,0,a);return b;
  }
  function group(p,items){
    return device.createBindGroup({layout:p.getBindGroupLayout(0),entries:items.map(([binding,buffer,offset=0,size])=>({binding,resource:{buffer,offset,size}}))});
  }
  const angular=Float32Array.from(Array.from({length:24},(_,j)=>[Math.cos(j*Math.PI/12),Math.sin(j*Math.PI/12),Math.cos((j+1)*Math.PI/12),Math.sin((j+1)*Math.PI/12)]).flat());
  const split=splitClosedMaterial(source);
  const mask=split && await device.createComputePipelineAsync({layout:'auto',compute:{
    module:device.createShaderModule({code:split.masks}),entryPoint:'closedReceivers'}});
  function maskEntries(cmd,records,count,first=0,indirect){
    if(!mask)return;
    const pass=cmd.beginComputePass();pass.setPipeline(mask);
    pass.setBindGroup(0,group(mask,[[0,geo],[10,records,48*first,48*count]]));
    if(indirect)pass.dispatchWorkgroupsIndirect(indirect,4);else pass.dispatchWorkgroups(count);
    pass.end();
  }
  const programs=[
    [()=>forwardSphereShader(source,false,true,true,true,true)+`
      @group(0) @binding(4) var<storage,read_write> sites:array<vec4f>;
      @compute @workgroup_size(32) fn query(@builtin(global_invocation_id) gid:vec3u){
        let i=gid.x*3u;if(i>=arrayLength(&sites)){return;}
        var rgb=vec3f(0);
        if(sites[i].w>0.){
          legWeight=vec3f(1);recordContinuation(i32(sites[i].w)-1+i32(arrayLength(&shapes)),sites[i].xyz,sites[i+2u].xyz,vec3f(1));
        }else{rgb=forwardSurface(sites[i].xyz,sites[i+1u].xyz,sites[i+2u].xyz);}
        sites[i]=vec4f(rgb,f32(lastRead));}`,'query'],
    [()=>solidChordShader(source),'interior'],[()=>solidExitShader(source),'exits'],[()=>forwardReceiverShader(split?.open??source,false,true),'evaluateReceivers'],[()=>forwardAirReadShader(source),'evaluateAir'],[()=>forwardGatherShader,'gather']
  ];
  const pipelines=[],compiling=[];
  function compile(i){
    const [code,entryPoint]=programs[i];
    return compiling[i]??=device.createComputePipelineAsync({layout:'auto',compute:{module:device.createShaderModule({code:code()}),entryPoint}})
      .then(p=>pipelines[i]=p).catch(e=>{compiling[i]=undefined;throw e;});
  }
  await compile(3);
  const sides=f.receiverSides(),shapeCount=sides.length/8;
  const solids=immutable(f.prepareSolidChords().data),operands=immutable(data),medium=immutable(air.data),directory=immutable(sides),pages=field.store.pages;
  // Page offsets in the installed directory refer to one address space.
  const arrays=pages?.length?pages.map(p=>({at:p.offset,data:p.store.data})):[{at:0,data:field.store.store.data}];
  const bytes=Math.max(...arrays.map(a=>a.at+a.data.byteLength)),words=new Float32Array(bytes/4);
  for(const a of arrays)words.set(a.data,a.at/4);
  const materials=immutable(words),angles=immutable(angular,true);
  let closed=false;
  async function readUnbound(samples,{capacity,continuations=false}={}){
    if(closed)throw Error('Closed sphere field reader');
    if(!samples.length)return [];
    for(let i=0;i<programs.length;i++)await compile(i);
    if(closed)throw Error('Closed sphere field reader');
    const cap=Math.min(device.limits.maxComputeWorkgroupsPerDimension,Math.floor(device.limits.maxStorageBufferBindingSize/48));
    let records=Math.min(cap,capacity??40*samples.length);
    const input=Float32Array.from(samples.flatMap(({point,view,domain,surface})=>{
      if(point?.length!==3 || view?.length!==3 || ![...point,...view].every(Number.isFinite) || !(Math.hypot(...view)>0))
        throw Error('Expected a finite surface position and view');
      const d=unit(view).map(v=>-v);
      if(domain==='interior'){
        const side=f.solidReflections.get(surface);
        if(!side || !f.insideFace(surface,point,d))throw Error('Invalid inward solid boundary read');
        return [...point,surface+1,0,0,0,0,...d,0];
      }
      const n=unit(minus(point,f.ball.c));
      if((surface!==undefined && surface!==f.ball.i) || (domain!==undefined && domain!=='incident') ||
        Math.abs(Math.hypot(...minus(point,f.ball.c))-f.ball.r)>1e-6 || n.reduce((s,v,k)=>s+v*d[k],0)>0)
        throw Error('Sphere field read requires an exterior view at a surface position');
      return [...point,0,...n,0,...d,0];
    }));
    if(Math.ceil(samples.length/32)>device.limits.maxComputeWorkgroupsPerDimension || !Number.isSafeInteger(records) || records<1 || input.byteLength>device.limits.maxStorageBufferBindingSize)throw RangeError('Sphere read batch exceeds device limits');
    for(;;){
      const buffers=[];
      function alloc(size,usage){const b=device.createBuffer({size,usage});buffers.push(b);return b;}
      const rw=GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_SRC|GPUBufferUsage.COPY_DST;
      try{
        const sites=alloc(input.byteLength,rw),values=alloc(48*records,rw),queue=alloc(16,rw|GPUBufferUsage.INDIRECT);
        device.queue.writeBuffer(sites,0,input);device.queue.writeBuffer(queue,0,new Uint32Array([0,0,1,1]));
        const [optical,interior,exit,surface,gas,gather]=pipelines;
        const batches=alloc(16,GPUBufferUsage.INDIRECT|GPUBufferUsage.COPY_DST);
        const groups=[group(optical,[[0,geo],[2,bank],[3,operands],[4,sites],[9,medium],[10,values],[11,queue]]),
          group(interior,[[0,geo],[2,bank],[3,solids],[10,values],[11,queue]]),group(exit,[[0,geo],[2,bank],[3,operands],[9,medium],[10,values],[11,queue]]),group(surface,[[0,geo],[2,bank],[5,directory],[7,materials],[8,angles],[10,values]]),
          group(gas,[[0,geo],[2,bank],[3,operands],[9,medium],[10,values]]),group(gather,[[4,sites],[10,values],[11,queue]])];
        const output=alloc(input.byteLength+16+(continuations?values.size:0),GPUBufferUsage.COPY_DST|GPUBufferUsage.MAP_READ),cmd=device.createCommandEncoder();
        for(const [i,pipeline] of pipelines.entries()){
          if(i===3)maskEntries(cmd,values,records,0,queue);
          const pass=cmd.beginComputePass();pass.setPipeline(pipeline);pass.setBindGroup(0,groups[i]);
          if(i===1 || i===2)pass.dispatchWorkgroupsIndirect(batches,4);
          else if(i===3 || i===4)pass.dispatchWorkgroupsIndirect(queue,4);
          else pass.dispatchWorkgroups(Math.ceil(samples.length/32));
          pass.end();if(i<=1)cmd.copyBufferToBuffer(queue,0,batches,0,16);
        }
        cmd.copyBufferToBuffer(sites,0,output,0,sites.size);cmd.copyBufferToBuffer(queue,0,output,sites.size,16);
        if(continuations)cmd.copyBufferToBuffer(values,0,output,sites.size+16,values.size);
        device.queue.submit([cmd.finish()]);await output.mapAsync(GPUMapMode.READ);
        const raw=output.getMappedRange(),rgb=new Float32Array(raw,0,input.length),used=new Uint32Array(raw,sites.size,1)[0];
        if(used>records){if(used>cap || used>device.limits.maxComputeWorkgroupsPerDimension)throw RangeError('Sphere field work queue exceeds device limits');records=used;continue;}
        const leaves=continuations && new Float32Array(raw,sites.size+16);
        return samples.map((_,j)=>{
          const unresolved=rgb[12*j+7],result={rgb:Array.from(rgb.subarray(12*j,12*j+3)),
            complete:rgb[12*j+3]===1 && unresolved===0,unresolved,mediumFallbacks:rgb[12*j+11]};
          if(leaves){
            result.continuations=[];
            for(let row=rgb[12*j+4];row;){
              const i=12*(row-1),tag=leaves[i+3];
              if(tag<=-3)result.continuations.push({surface:(-3-tag)%shapeCount,domain:['incident','interior','interiorExit'][Math.floor((-3-tag)/shapeCount)],point:Array.from(leaves.subarray(i,i+3)),
                view:Array.from(leaves.subarray(i+4,i+7),v=>-v),weight:Array.from(leaves.subarray(i+8,i+11))});
              row=leaves[i+7];
            }
          }
          return result;
        });
      }finally{for(const b of buffers)b.destroy();}
    }
  }
  const interiorRegions=new Map();
  async function read(samples,options={}){
    const work=options.work;
    if(!interiorRegions.size){
      if(work)work.unboundSamples=(work.unboundSamples??0)+samples.length;
      return readUnbound(samples,options);
    }
    const select=site=>interiorRegions.get(site.surface??f.ball.i)?.find(r=>{
      if(work)work.regionChecks=(work.regionChecks??0)+1;
      return r.domain===(site.domain??'incident') && r.contains(site);
    });
    const raw=[],pending=[],indices=[],jobs=[],consumers=[];
    function enqueue(region,leaf,value){
      jobs.push(region.operands(leaf));consumers.push({leaf,value});
    }
    for(const [i,site] of samples.entries()){
      const region=select(site);
      if(region){
        const value={rgb:[0,0,0],unresolved:1,complete:false,mediumFallbacks:0,continuations:[]};
        raw[i]=value;enqueue(region,{...site,weight:[1,1,1]},value);
      }else{pending.push(site);indices.push(i);}
    }
    if(work)work.unboundSamples=(work.unboundSamples??0)+pending.length;
    const first=await readUnbound(pending,{...options,continuations:true});
    for(const [j,value] of first.entries()){
      raw[indices[j]]=value;
      value.continuations=value.continuations.filter(leaf=>{
        const region=select(leaf);if(!region)return true;
        enqueue(region,leaf,value);return false;
      });
    }
    const bound=await evaluateMaterials(jobs);
    for(const [i,{value,leaf}] of consumers.entries()){
      const term=bound[i];value.unresolved--;
      value.rgb=value.rgb.map((v,k)=>v+leaf.weight[k]*term.rgb[k]);
      value.remainder=(value.remainder??0)+Math.max(...leaf.weight)*term.remainder;
      value.interiorMaterialReads=(value.interiorMaterialReads??0)+term.materialReads;
      value.interiorMomentIntervals=(value.interiorMomentIntervals??0)+term.activeIntervals+term.airIntervals;
      value.interiorWork??={};
      for(const [k,n] of Object.entries(term.work))value.interiorWork[k]=(value.interiorWork[k]??0)+n;
      value.complete=value.unresolved===0;
    }
    if(!options.continuations)for(const value of raw)delete value.continuations;
    return raw;
  }
  async function evaluateMaterials(rows){
    if(closed)throw Error('Closed sphere field reader');
    const jobs=rows.flatMap((row,j)=>row.terms.map(term=>({term,j,receiver:row.field.roomLegs[term.slot]})));
    const result=rows.map(r=>({rgb:r.rgb,activeIntervals:r.activeIntervals+r.nestedIntervals,airIntervals:r.airIntervals,
      materialReads:r.terms.length,work:r.work,remainder:r.field.remainder}));
    const capacity=Math.min(device.limits.maxComputeWorkgroupsPerDimension,Math.floor(device.limits.maxStorageBufferBindingSize/48));
    for(let base=0;base<jobs.length;base+=capacity){
      const batch=jobs.slice(base,base+capacity);
      const input=Float32Array.from(batch.flatMap(({term:t})=>[...t.point,t.surface+1,...t.direction,0,...t.weight,0]));
      const output=device.createBuffer({size:input.byteLength,usage:GPUBufferUsage.COPY_DST|GPUBufferUsage.MAP_READ});
      try{
        const records=device.createBuffer({size:input.byteLength,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_SRC|GPUBufferUsage.COPY_DST});
        try{
          device.queue.writeBuffer(records,0,input);
          const pipe=pipelines[3],cmd=device.createCommandEncoder();maskEntries(cmd,records,batch.length);
          const pass=cmd.beginComputePass();
          pass.setPipeline(pipe);pass.setBindGroup(0,group(pipe,[[0,geo],[2,bank],[5,directory],[7,materials],[8,angles],[10,records]]));
          pass.dispatchWorkgroups(batch.length);pass.end();cmd.copyBufferToBuffer(records,0,output,0,records.size);
          device.queue.submit([cmd.finish()]);await output.mapAsync(GPUMapMode.READ);
          const data=new Float32Array(output.getMappedRange());
          for(const [i,{j,term,receiver:{target,side}}] of batch.entries()){
            if(!target.emissionOnly && data[12*i+11]!==1)throw Error('Incomplete solid receiver');
            for(let k=0;k<3;k++)result[j].rgb[k]+=data[12*i+8+k]+(side===0?target.emission[k]*term.weight[k]:0);
          }
        }finally{records.destroy();}
      }finally{output.destroy();}
    }
    return result;
  }

  let gather,filmPipeline;
  const prepareFilm=()=>gather??=device.createComputePipelineAsync({layout:'auto',compute:{entryPoint:'film',module:device.createShaderModule({code:`
    struct Material {point:vec4f,ray:vec4f,value:vec4f}
    @group(0) @binding(0) var<storage,read> materials:array<Material>;
    @group(0) @binding(1) var<storage,read> pixels:array<vec4f>;
    @group(0) @binding(2) var filmImage:texture_storage_2d<rgba16float,write>;
    @compute @workgroup_size(32) fn film(@builtin(global_invocation_id) id:vec3u){
      let last=arrayLength(&pixels)-1u;if(id.x>=last){return;}
      let p=pixels[id.x];var rgb=p.xyz;
      for(var j=u32(p.w);j<u32(pixels[id.x+1u].w);j++){rgb+=materials[j].value.xyz;}
      let width=textureDimensions(filmImage).x;let offset=bitcast<u32>(pixels[last].z)+id.x;
      textureStore(filmImage,vec2u(offset%width,offset/width),vec4f(rgb,1));
    }`})}}).then(p=>filmPipeline=p);
  function encodeFilm(texture,pixels,jobs){
    // Preserve the full integer output address even for large displays.
    const p=Float32Array.from(pixels);new Uint32Array(p.buffer)[p.length-2]=pixels[p.length-2];
    const input=Float32Array.from(jobs),items=[];
    function pack(data,min){
      const b=device.createBuffer({size:Math.max(min,data.byteLength),usage:GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_DST});
      items.push(b);if(data.length)device.queue.writeBuffer(b,0,data);return b;
    }
    const release=()=>items.forEach(b=>b.destroy());
    try{
      const pos=pack(p,16),records=pack(input,48),cmd=device.createCommandEncoder();
      if(input.length){
        const pipe=pipelines[3],max=device.limits.maxComputeWorkgroupsPerDimension;
        const count=input.length/12,alignment=device.limits.minStorageBufferOffsetAlignment;
        const step=Math.floor(max/alignment)*alignment;
        if(mask)for(let first=0;first<count;first+=step)maskEntries(cmd,records,Math.min(count-first,step),first);
        const pass=cmd.beginComputePass();pass.setPipeline(pipe);
        for(let first=0;first<count;first+=step){
          const n=Math.min(count-first,step);
          pass.setBindGroup(0,group(pipe,[[0,geo],[2,bank],[5,directory],[7,materials],[8,angles],[10,records,48*first,48*n]]));
          pass.dispatchWorkgroups(n);
        }
        pass.end();
      }
      const pass=cmd.beginComputePass();pass.setPipeline(filmPipeline);pass.setBindGroup(0,device.createBindGroup({
        layout:filmPipeline.getBindGroupLayout(0),entries:[{binding:0,resource:{buffer:records}},{binding:1,resource:{buffer:pos}},
          {binding:2,resource:texture.createView()}]}));
      pass.dispatchWorkgroups(Math.ceil((p.length/4-1)/32));pass.end();
      return {encoder:cmd,release,bytes:pos.size+records.size,upload:input.byteLength+p.byteLength,
        closedMaterialTests:mask?input.length/12:0};
    }catch(e){release();throw e;}
  }

  function prepareInteriorRegion(domain,tolerance,prepared){
    domain={...domain,point:[...domain.point],direction:unit(domain.direction)};
    if(closed)throw Error('Closed sphere field reader');
    const field=prepared??f.prepareInteriorResponse(domain,{tolerance,bindRoom:true});
    if(!field?.evaluate)return {reason:field?.reason??'unsupported solid',owner:field?.id,work:field?.stats,solid:field?.solid?.stats};
    // Check the complete side directory during preparation. Material samples
    // below invoke exactly the same resident program as the sphere terminals.
    for(const {target,side} of field.roomLegs){
      if(sides[4*(2*target.i+side)+1]!==-9 && !target.emissionOnly)
        return {reason:'incomplete receiver side',owner:target.i};
    }
    function operands({point,view}){
      const r=field.evaluate(point,unit(view).map(v=>-v));
      if(!r)throw RangeError('Outside prepared solid domain');
      return {...r,field};
    }
    const evaluate=samples=>evaluateMaterials(samples.map(operands));
    const contains=({point,view})=>Math.hypot(...minus(point,domain.point))<=domain.pointRadius &&
      Math.hypot(...minus(unit(view).map(v=>-v),unit(domain.direction)))<=domain.directionRadius;
    const region={domain:domain.surface===f.ball.i?'incident':'interior',contains,operands,evaluate,prepareFilm,encodeFilm,remainder:field.remainder,supplyBound:field.solid.supplyBound,solid:field.solid.stats,air:field.stats,
      exits:field.solid.legs.map(l=>l.exit.i),receivers:field.roomLegs.map(l=>l.target.i)};
    if(!interiorRegions.has(domain.surface))interiorRegions.set(domain.surface,[]);
    interiorRegions.get(domain.surface).push(region);
    return region;
  }
  async function opposedInterior(surface,point){
    const pair=f.opposedPairs.get(surface);if(!pair)return;
    const {d,length,to,ratio,normalizers}=pair,q=along(point,d,length),back=d.map(v=>-v);
    if(!f.insideFace(surface,point,d,2e-6) || !f.insideFace(to,q,back,2e-6))return;
    const inputs=[{surface,point,view:back,domain:'interior'},{surface:to,point:q,view:d,domain:'interior'}];
    const terms=await readUnbound(inputs,{continuations:true});
    const external=[];
    for(const [i,t] of terms.entries()){
      const opposite=inputs[1-i];
      // A declined medium chord still owns the entire source; it cannot be
      // substituted into the two-state equation.
      const feedback=t.continuations.find(l=>l.domain==='interior' && l.surface===opposite.surface &&
        Math.hypot(...minus(l.point,opposite.point))<2e-6 && Math.hypot(...minus(l.view,opposite.view))<2e-6);
      if(t.unresolved!==t.continuations.length || (ratio.some(x=>x>0) && !feedback))return;
      for(const l of t.continuations)if(l!==feedback)external.push({...l,
        weight:l.weight.map((v,k)=>v*normalizers[k]*(i?ratio[k]:1))});
    }
    return {rgb:terms[0].rgb.map((v,k)=>(v+ratio[k]*terms[1].rgb[k])*normalizers[k]),
      complete:!external.length,continuations:external,mediumFallbacks:terms.reduce((s,t)=>s+t.mediumFallbacks,0),pair};
  }
  return {read,opposedInterior,prepareInteriorRegion,bytes:owned.reduce((n,b)=>n+b.size,0),close(){if(!closed)for(const b of owned)b.destroy();interiorRegions.clear();closed=true;}};
}
