import {preparePairTables} from './sphere-pair-device.js';
import {sphereContourBasis} from './sphere-contour-basis.js';
import {wholeMetrics,wholeAuditBytes} from './whole-view-audit.js';
import {projectedTriangles} from './projected-triangles.js';
import {projectionCompletion} from './projection-completion.js';
// Rasterize each continuous polygon into a sample's expression ID. The
// evaluator reads only its selected program and the resident material field.
export async function wholeProjector(device,module,audited,zones){
  const V=GPUShaderStage.VERTEX,C=GPUShaderStage.COMPUTE;
  const inputs=device.createBindGroupLayout({entries:[
    {binding:0,visibility:C,buffer:{type:'read-only-storage'}},
    {binding:1,visibility:C|V|GPUShaderStage.FRAGMENT,buffer:{type:'uniform'}},
    {binding:2,visibility:C,buffer:{type:'read-only-storage'}},
    {binding:5,visibility:C,buffer:{type:'read-only-storage'}},
    {binding:7,visibility:C,buffer:{type:'read-only-storage'}},
    {binding:8,visibility:C,buffer:{type:'uniform'}},
    ...(zones?[{binding:6,visibility:C,buffer:{type:'read-only-storage'}}]:[]),
  ]});
  const outputs=device.createBindGroupLayout({entries:[
    {binding:0,visibility:C,texture:{sampleType:'uint',viewDimension:'2d-array'}},
    {binding:1,visibility:C,storageTexture:{format:'rgba16float',access:'write-only'}},
    ...(audited?[{binding:2,visibility:C,buffer:{type:'storage'}}]:[]),
    {binding:3,visibility:C,buffer:{type:'uniform',hasDynamicOffset:true}},
    {binding:4,visibility:C,buffer:{type:'storage'}},
    {binding:5,visibility:C,texture:{sampleType:'uint',viewDimension:'2d-array'}},
    {binding:6,visibility:C,texture:{sampleType:'uint',viewDimension:'2d'}},
  ]});
  const renderLayout=device.createPipelineLayout({bindGroupLayouts:[inputs]});
  const projection=(format,writeMask,continuous)=>device.createRenderPipelineAsync({layout:renderLayout,
    vertex:continuous?{module,entryPoint:'coverageVertex',buffers:[{arrayStride:48,stepMode:'instance',attributes:
      [0,1,2].map(i=>({shaderLocation:i,offset:16*i,format:'float32x4'}))}]}:
      {module,entryPoint:'regionVertex',buffers:[{arrayStride:16,attributes:[{shaderLocation:0,offset:0,format:'float32x4'}]}]},
    fragment:{module,entryPoint:continuous?'coverageID':'regionID',targets:[{format,writeMask}]},primitive:{topology:'triangle-list'}});
  const pipelines=new Map();
  function forFormat(format){
    if(!pipelines.has(format))pipelines.set(format,Promise.all([1,2,4,8].map(mask=>projection(format,mask,true))));
    return pipelines.get(format);
  }
  const [primary,underlay]=await Promise.all([true,false].map(continuous=>projection('r32uint',1,continuous)));
  await forFormat('rgba16uint');
  const layout=device.createPipelineLayout({bindGroupLayouts:[inputs,outputs]});
  let shading;
  async function prepareShading(){
    const start=performance.now();
    const pipelines=await Promise.all(['prepareFootprint','evaluateSheetSamples','evaluateRegions','resolveRegions'].map(entryPoint=>
      device.createComputePipelineAsync({layout,compute:{module,entryPoint}})));
    stats.evaluationPipelineMs=performance.now()-start;
    return pipelines;
  }
  const checker=await projectionCompletion(device);
  const contourBasis=await sphereContourBasis(device);
  let preparedPair,preparedBuffer;
  const stats={completionPasses:0,retriedTiles:0,contourBasisBytes:contourBasis.size,contourBasisConstructions:1};
  const stride=device.limits.minUniformBufferOffsetAlignment;
  let mesh,width,height,counts=[],vertices=[],format,passes,film,indices,dustIDs,corners,tiles,samples,group,nx,ny,outputGroup;
  const buf=(size,usage)=>device.createBuffer({size,usage});
  const totals=audited?buf(wholeAuditBytes,GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_SRC|GPUBufferUsage.COPY_DST):null;
  const read=audited?buf(wholeAuditBytes,GPUBufferUsage.MAP_READ|GPUBufferUsage.COPY_DST):null;
  async function counters(){
    if(!audited)return;
    const e=device.createCommandEncoder();e.copyBufferToBuffer(totals,0,read,0,wholeAuditBytes);e.clearBuffer(totals);device.queue.submit([e.finish()]);
    await read.mapAsync(GPUMapMode.READ);const words=new Uint32Array(read.getMappedRange());
    const counts=Object.fromEntries(wholeMetrics.map((key,j)=>{
      let sum=0;for(let lane=0;lane<256;lane++){
        const k=2*(lane*wholeMetrics.length+j);sum+=words[k]+4294967296*words[k+1];
      }
      return [key,sum];
    }));
    const diag=words.slice(256*wholeMetrics.length*2);
    if(diag[0])stats.numericDiagnostics.push(Array.from(diag.subarray(0,11)));
    read.unmap();return {...counts,coveragePixels:counts.linearWrites};
  }
  const side=128;
  async function draw(inputsGroup,image,geometry){
    // A pose preparation can fail before it has any drawing programs.
    // Compile the evaluation kernels on the first drawable pose and reuse
    // the pipelines for all subsequent frames from this resident player.
    const [footprint,sheet,evaluate,resolve]=await (shading??=prepareShading().catch(e=>{shading=undefined;throw e;}));
    stats.projectionTriangleTests=0;stats.projectionCullMs=0;stats.projectionUploadBytes=0;
    if(mesh!==geometry || width!==image.width || height!==image.height){
      const start=performance.now();mesh=geometry;width=image.width;height=image.height;for(const v of vertices)v.destroy();
      const upload=words=>{
        const buffer=buf(Math.max(16,words.byteLength),GPUBufferUsage.VERTEX|GPUBufferUsage.COPY_DST);
        if(words.length)device.queue.writeBuffer(buffer,0,words);return buffer;
      };
      counts=[];vertices=mesh.layers.map((layer,k)=>{
        const projected=projectedTriangles(layer,width,height,k===0);
        stats.projectionTriangleTests+=layer.length/12;counts.push(projected.length/4);
        stats.projectionUploadBytes+=projected.byteLength;
        return upload(projected);
      });
      stats.projectionCullMs=performance.now()-start;
      stats.projectionTriangles=counts.map(n=>n/3);
    }
    const layers=(image.height<=180?16:4)+2;
    const nextFormat=Math.max(...mesh.layerPrograms.slice(1))<=65535?'rgba16uint':'rgba32uint';
    if(film!==image || format!==nextFormat){
      format=nextFormat;passes=await forFormat(format);
      film=image;indices?.destroy();dustIDs?.destroy();corners?.destroy();tiles?.destroy();
      const attachment=(format,count,border=0)=>device.createTexture({size:[width+border,height+border,count],format,
        usage:GPUTextureUsage.RENDER_ATTACHMENT|GPUTextureUsage.TEXTURE_BINDING});
      indices=attachment('r32uint',layers-1);corners=attachment('r32uint',1,1);
      dustIDs=attachment(format,layers-1);
      nx=Math.ceil(film.width/side);ny=Math.ceil(film.height/side);
      tiles=buf(nx*ny*stride,GPUBufferUsage.UNIFORM|GPUBufferUsage.COPY_DST);
      samples?.destroy();samples=buf(8*(layers-2)*side*side*16,GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_DST);
      const offsets=new Uint32Array(nx*ny*stride/4);
      for(let i=0;i<nx*ny;i++)offsets.set([i%nx*side,Math.floor(i/nx)*side,i%8,side],i*stride/4);
      device.queue.writeBuffer(tiles,0,offsets);
      outputGroup=origins=>device.createBindGroup({layout:outputs,entries:[{binding:0,resource:indices.createView()},
        {binding:1,resource:image.createView()},...(audited?[{binding:2,resource:{buffer:totals}}]:[]),
        {binding:3,resource:{buffer:origins,size:16}},{binding:4,resource:{buffer:samples}},{binding:5,resource:dustIDs.createView({dimension:'2d-array'})},{binding:6,resource:corners.createView()}]});group=outputGroup(tiles);checker.resize(image);
    }
    const rasterStart=performance.now();
    let encoder=device.createCommandEncoder();
    let jobBuffer;
    const preparation=geometry.pairPreparation;
    if(preparation && (preparedPair!==preparation || preparedBuffer!==geometry.expressionBuffer)){
      jobBuffer=await preparePairTables(device,geometry.expressionBuffer,preparation,encoder);
      stats.pairPreparationDispatches=(stats.pairPreparationDispatches??0)+1;
      stats.pairSequenceBands=(stats.pairSequenceBands??0)+256*preparation.sequences.length;
      stats.pairMaterialKnots=(stats.pairMaterialKnots??0)+257*preparation.jobs.length;
    }
    encoder.beginRenderPass({colorAttachments:[{view:image.createView(),loadOp:'clear',storeOp:'store',clearValue:[0,0,0,0]}]}).end();
    const beginLayer=(texture,i)=>encoder.beginRenderPass({colorAttachments:[{
      view:texture.createView({dimension:'2d',baseArrayLayer:i,arrayLayerCount:1}),
      loadOp:'clear',storeOp:'store',clearValue:[0,0,0,0]}]});
    for(let i=0;i<layers;i++){
      const corner=i===layers-1;
      const pass=beginLayer(corner?corners:indices,corner?0:i);
      pass.setBindGroup(0,inputsGroup);pass.setVertexBuffer(0,vertices[0]);
      pass.setPipeline(underlay);pass.draw(counts[0],5,0,5*i);
      pass.setPipeline(primary);pass.draw(12,counts[0]/3,12*i);
      pass.end();
      if(i+1===layers)continue;
      const medium=beginLayer(dustIDs,i);
      medium.setBindGroup(0,inputsGroup);
      for(let k=1;k<counts.length;k++){
        if(!counts[k])continue;
        medium.setPipeline(passes[k-1]);medium.setVertexBuffer(0,vertices[k]);
        medium.draw(12,counts[k]/3,12*i);
      }
      medium.end();
    }
    const tileIndices=Array.from({length:nx*ny},(_,i)=>i);
    function encodeShade(encoder,indices,bindings,extent){
      encoder.clearBuffer(samples);
      for(const [pipeline,z] of [[footprint,1],[sheet,layers-2],[evaluate,layers-2],[resolve,1]]){
        const pass=encoder.beginComputePass();pass.setPipeline(pipeline);pass.setBindGroup(0,inputsGroup);
        for(const i of indices){pass.setBindGroup(1,bindings,[i*stride]);pass.dispatchWorkgroups(extent/8,extent/8,z);}
        pass.end();
      }
    }
    async function shade(indices,batch,bindings=group,extent=side){
      for(let j=0;j<indices.length;j+=batch){
        const e=device.createCommandEncoder();
        encodeShade(e,indices.slice(j,j+batch),bindings,extent);
        device.queue.submit([e.finish()]);
        if(j+batch>=indices.length || (j/batch+1)%4===0)await device.queue.onSubmittedWorkDone();
      }
    }
    let firstReport;
    stats.singleBatchProjection=!audited && tileIndices.length<=8;
    if(stats.singleBatchProjection){
      // The entire film fits in the existing scratch allocation. The GPU
      // consumes raster IDs, shades, resolves and validates in queue order.
      encodeShade(encoder,tileIndices,group,side);
      checker.encode(encoder);
      device.queue.submit([encoder.finish()]);
      firstReport=await checker.result();
      stats.projectionBatchMs=performance.now()-rasterStart;
      delete stats.projectionFirstShadeMs;
    }else{
      device.queue.submit([encoder.finish()]);
      if(audited){
        await device.queue.onSubmittedWorkDone();
        stats.projectionRasterMs=performance.now()-rasterStart;
      }
      const shadeStart=performance.now();
      await shade(tileIndices,8);
      stats.projectionFirstShadeMs=performance.now()-shadeStart;
      delete stats.projectionBatchMs;
    }
    if(jobBuffer){preparedPair=preparation;preparedBuffer=geometry.expressionBuffer;jobBuffer.destroy();}
    stats.numericDiagnostics=[];
    const operations={initial:await counters(),repairs:[]};
    for(let attempt=0;;attempt++){
      const missing=attempt===0 && firstReport!==undefined?firstReport:await checker.inspect();stats.completionPasses++;
      if(!missing.length)break;
      if(attempt>=2){
        stats.opticalOperations=operations;
        throw Error('Incomplete prepared region evaluation '+JSON.stringify({missing:missing.slice(0,8),blocks:missing.length,operations,diagnostics:stats.numericDiagnostics}));
      }
      // Repeat the reported coverage block with its own origin. On a second
      // failure submit each hardware workgroup separately.
      const block=image.height<=180?8:32,extent=attempt===0?block:8,sites=[];
      for(const [x,y] of missing)for(let dy=0;dy<block;dy+=extent)for(let dx=0;dx<block;dx+=extent){
        if(x+dx<image.width && y+dy<image.height)sites.push([x+dx,y+dy]);
      }
      const offsets=new Uint32Array(sites.length*stride/4);sites.forEach((p,i)=>offsets.set([...p,0,extent],i*stride/4));
      const origins=buf(offsets.byteLength,GPUBufferUsage.UNIFORM|GPUBufferUsage.COPY_DST);
      try{
        device.queue.writeBuffer(origins,0,offsets);stats.retriedTiles+=sites.length;
        await shade(sites.map((_,i)=>i),1,outputGroup(origins),extent);
      }finally{origins.destroy();}
      operations.repairs.push(await counters());
    }
    if(audited)stats.opticalOperations=operations;
    stats.projectionIDBytes=width*height*(layers-1)*(4+(format==='rgba16uint'?8:16))+4*(width+1)*(height+1);
  }
  return {inputs,stats,draw,contourBasis,get scratchBytes(){return contourBasis.size+(stats.projectionIDBytes??0)+vertices.reduce((sum,v)=>sum+v.size,0)+(tiles?.size??0)+(samples?.size??0)+2*checker.reportBytes;},
    close(){contourBasis.destroy();for(const v of vertices)v.destroy();tiles?.destroy();samples?.destroy();indices?.destroy();dustIDs?.destroy();corners?.destroy();totals?.destroy();read?.destroy();checker.close();}};
}
