import {projectViewRaster} from './view-raster.js';
import { projectionCompletion } from './projection-completion.js';

// Tile-local scratch holds only projected radiance. All three camera passes
// reference the same immutable geometry, coefficients and view uniform.
export async function cameraProjector(device, module, roundedShadows = false, checked = false, side = 32, primaryProof = false, lightingZones = false, audit = null, sampleHeight = 8, terminalRegions = false, cornerPrograms = false) {
  const visibility = GPUShaderStage.COMPUTE;
  const inputs = device.createBindGroupLayout({
    entries: [
      { binding: 0, visibility, buffer: { type: 'read-only-storage' } },
      { binding: 1, visibility, buffer: { type: 'uniform' } },
      { binding: 2, visibility, buffer: { type: 'read-only-storage' } },
      ...(audit ? [{ binding: 7, visibility, buffer: { type: 'storage' } }] : []),
      ...(lightingZones ? [{ binding: 6, visibility, buffer: { type: 'read-only-storage' } }] : []),
      ...(primaryProof ? [{ binding: 5, visibility, buffer: { type: 'read-only-storage' } }] : []),
    ],
  });
  const tileLayout = device.createBindGroupLayout({
    entries: [
      { binding: 0, visibility, buffer: { type: 'uniform', hasDynamicOffset: true } },
      { binding: 1, visibility, buffer: { type: 'storage' } },
      { binding: 2, visibility, storageTexture: { access: 'write-only', format: 'rgba16float' } },
      { binding: 3, visibility, buffer: { type: 'storage' } },
    ],
  });
  const layout = device.createPipelineLayout({ bindGroupLayouts: [inputs, tileLayout] });
  const entries=['classifyCameraPixel',...(terminalRegions?['cameraTerminalMedium','cameraTerminalSamples','cameraPaneMedium','cameraPaneSamples']:[]),'cameraSamples','writeCameraPixel'];
  const sampleEntry=(entry)=>entry==='cameraSamples'||entry==='cameraTerminalSamples'||entry==='cameraTerminalMedium'||entry==='cameraPaneSamples'||entry==='cameraPaneMedium';
  function pipeline(entryPoint,height){
    const constants={TILE_SIDE:side};
    if(primaryProof && sampleEntry(entryPoint))constants.CAMERA_SAMPLE_Y=height;
    if(cornerPrograms)constants.COMPILED_CONTOUR_CORNERS=Number(entryPoint==='cameraTerminalSamples' || entryPoint==='cameraPaneSamples');
    return device.createComputePipelineAsync({layout,compute:{module,entryPoint,constants}});
  }
  const kernels=[];
  // Compile one sampling entry at a time. The two material kernels may
  // carry different private stack requirements on the native driver.
  for(const entry of entries)kernels.push(await pipeline(entry,sampleHeight));
  let smallestSamples;
  let scratch,footprints;
  function sizedBuffer(previous,size){
    if(previous?.size===size)return previous;
    const next=device.createBuffer({size,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.COPY_DST});
    previous?.destroy();return next;
  }
  const completion = checked ? await projectionCompletion(device) : null;
  const stride = device.limits.minUniformBufferOffsetAlignment;
  let normal, texture, step,viewRaster;
  const projections=new Map();
  function schedule(film, positions, size) {
    let coverage;
    if(terminalRegions && viewRaster){
      coverage=projections.get(size);
      if(!coverage){
        coverage=projectViewRaster(viewRaster,film.width,film.height,size);
        projections.set(size,coverage);stats.rasterStrips+=coverage.strips;
      }
    }
    const masks=new Uint8Array(positions.length);
    const offsets = new Uint32Array((positions.length * stride) / 4);
    positions.forEach(([x,y],i)=>{
      const index=coverage?Math.floor(y/size)*coverage.cols+Math.floor(x/size):0;
      masks[i]=coverage?.mask[index]||7;
      offsets.set([x,y,Math.max(0,1+(coverage?.id[index]??-1)),Math.max(0,1+(coverage?.pair[index]??-1))],i*stride/4);
    });
    const origins = device.createBuffer({
      size: offsets.byteLength,
      usage: GPUBufferUsage.UNIFORM,
      mappedAtCreation: true,
    });
    new Uint32Array(origins.getMappedRange()).set(offsets);
    origins.unmap();
    const outputGroup = device.createBindGroup({
      layout: tileLayout,
      entries: [
        { binding: 0, resource: { buffer: origins, size: terminalRegions?16:8 } },
        { binding: 1, resource: { buffer: scratch } },
        { binding: 2, resource: film.createView() },
        { binding: 3, resource: { buffer: footprints } },
      ],
    });
    return { origins, outputGroup, masks,tiles: positions.length };
  }
  function positions(x, y, right, bottom, size) {
    const result = [];
    for (let j = y; j < bottom; j += size) for (let i = x; i < right; i += size) result.push([i, j]);
    return result;
  }
  async function drawTiles(group, film, { tiles, outputGroup,masks }, step, batch) {
    const smallGroup = primaryProof && step < sampleHeight;
    if(smallGroup && !smallestSamples){
      smallestSamples=new Map();
      for(const entry of entries.filter(sampleEntry))smallestSamples.set(entry,await pipeline(entry,4));
    }
    for (let i = 0; i < tiles; i++) {
      const encoder = device.createCommandEncoder();
      for (const [index, pipeline] of kernels.entries()) {
        if(terminalRegions && sampleEntry(entries[index])){
          const branch=entries[index]==='cameraSamples';
          const pane=entries[index]==='cameraPaneSamples'||entries[index]==='cameraPaneMedium';
          if(!(masks[i]&(branch?2:pane?4:1)))continue;
          if(entries[index]==='cameraPaneSamples')stats.paneTiles++;
          if(branch)stats.branchTiles++;else if(entries[index]==='cameraTerminalMedium')stats.terminalTiles++;
        }
        const layers = index === 0 || index === kernels.length - 1 ? 1 : film.height <= 180 ? 16 : 4;
        const pass = encoder.beginComputePass();
        const wide = primaryProof && sampleEntry(entries[index]);
        pass.setPipeline(smallGroup && wide ? smallestSamples.get(entries[index]) : pipeline);
        pass.setBindGroup(0, group);
        pass.setBindGroup(1, outputGroup, [i * stride]);
        pass.dispatchWorkgroups(step / 4, step / (wide && !smallGroup ? sampleHeight : 4), layers);
        pass.end();
      }
      device.queue.submit([encoder.finish()]);
      if ((i + 1) % batch === 0 || i + 1 === tiles) await device.queue.onSubmittedWorkDone();
    }
  }
  const stats = {
    rasterStrips:0,branchTiles:0,paneTiles:0,terminalTiles:0,completionPasses: 0, completionCheckBytes: 0, retriedTiles: 0,
    missedClassBlocks: 0, missedSampleBlocks: 0, missedWriteBlocks: 0, missedCheckBlocks: 0,
  };
  async function draw(group, film, raster) {
    if (texture !== film || viewRaster!==raster) {
      viewRaster=raster;projections.clear();
      texture = film;
      step = film.height <= 180 ? (terminalRegions ? 8 : roundedShadows ? 16 : 32) : side;
      normal?.origins.destroy();
      const stride=terminalRegions?step:side;
      const layers=film.height<=180?16:4;
      scratch=sizedBuffer(scratch,stride*stride*layers*16*(terminalRegions?13:1));
      footprints=sizedBuffer(footprints,stride*stride*8);
      normal = schedule(film, positions(0, 0, film.width, film.height, step),step);
      completion?.resize(film);
    }
    if (completion) {
      const clear = device.createCommandEncoder();
      clear.clearBuffer(scratch);
      clear.clearBuffer(footprints);
      clear
        .beginRenderPass({
          colorAttachments: [
            { view: film.createView(), loadOp: 'clear', storeOp: 'store', clearValue: [0, 0, 0, 0] },
          ],
        })
        .end();
      device.queue.submit([clear.finish()]);
    }
    await drawTiles(group, film, normal, step, roundedShadows ? 4 : 16);
    if(audit)stats.opticalOperations={initial:await audit.take(),repairs:[]};
    if (!completion) return;
    let repairSide = Math.min(completion.blockSide, step / 2);
    for (;;) {
      const missing = await completion.inspect();
      stats.completionPasses++;
      stats.completionCheckBytes += completion.reportBytes;
      if (!missing.length) return;
      for (const [, , flags] of missing) {
        if (flags & 2) stats.missedClassBlocks++;
        if (flags & 4) stats.missedSampleBlocks++;
        if (flags & 8) stats.missedWriteBlocks++;
        if (flags === 0) stats.missedCheckBlocks++;
      }
      if (repairSide < 4) throw Error('Incomplete camera projection after retrying the smallest workgroup at '+JSON.stringify(missing.slice(0,8))+' ('+missing.length+' blocks)');
      const repairs = missing.flatMap(([x, y]) =>
        positions(x, y, Math.min(film.width, x + completion.blockSide),
          Math.min(film.height, y + completion.blockSide), repairSide),
      );
      const repair = schedule(film, repairs,repairSide);
      try {
        stats.retriedTiles += repairs.length;
        await drawTiles(group, film, repair, repairSide, 1);
        if(audit)stats.opticalOperations.repairs.push(await audit.take());
      } finally {
        repair.origins.destroy();
      }
      repairSide /= 2;
    }
  }
  return {
    inputs,
    draw,
    stats,
    get scratchBytes() {
      return (
        (scratch?.size??0) + (footprints?.size??0) + (normal?.origins.size ?? 0) + 2 * (completion?.reportBytes ?? 0)
      );
    },
    close() {
      scratch?.destroy();
      footprints?.destroy();
      normal?.origins.destroy();
      completion?.close();
    },
  };
}
