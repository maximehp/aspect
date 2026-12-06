// Small views report 8-pixel blocks so a missed tile doesn't replay its
// expensive neighbors. Native views amortize readback over 32-pixel blocks.
export async function projectionCompletion(device) {
  const module = device.createShaderModule({
    code: `
    @group(0) @binding(0) var film:texture_2d<f32>;

    @group(0) @binding(1) var<storage,read_write> complete:array<u32>;
    var<workgroup> observed:atomic<u32>;
    var<workgroup> failures:atomic<u32>;
    @compute @workgroup_size(8,8) fn inspect(@builtin(local_invocation_id) lane:vec3u,
      @builtin(workgroup_id) block:vec3u, @builtin(num_workgroups) groups:vec3u) {
      let size=textureDimensions(film);
      let side=select(32u,8u,size.y<=180u);
      var count=0u; var reasons=0u;
      for(var y=0u;y<side;y+=8u){for(var x=0u;x<side;x+=8u){
        let pixel=block.xy*side+lane.xy+vec2u(x,y);
        if(all(pixel<size)){
          let alpha=textureLoad(film,pixel,0).w;
          if(alpha==1.){count++;}
          else if(alpha== -1.){reasons |= 2u;}
          else if(alpha== -2.){reasons |= 4u;}
          else {reasons |= 8u;}
        }
      }}
      atomicAdd(&observed,count);
      if(reasons!=0u){atomicOr(&failures,reasons);}
      workgroupBarrier();
      if(all(lane.xy==vec2u(0))){
        let extent=min(size-block.xy*side,vec2u(side));
        complete[block.y*groups.x+block.x]=select(atomicLoad(&failures),1u,atomicLoad(&observed)==extent.x*extent.y);
      }
    }`,
  });
  const pipeline = await device.createComputePipelineAsync({
    layout: 'auto',
    compute: { module, entryPoint: 'inspect' },
  });
  let report, read, group, nx, ny, side;
  function resize(film) {
    report?.destroy();
    read?.destroy();
    side = film.height <= 180 ? 8 : 32;
    nx = Math.ceil(film.width / side);
    ny = Math.ceil(film.height / side);
    const size = 4 * nx * ny;
    report = device.createBuffer({
      size,
      usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC | GPUBufferUsage.COPY_DST,
    });
    read = device.createBuffer({ size, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ });
    group = device.createBindGroup({
      layout: pipeline.getBindGroupLayout(0),
      entries: [
        { binding: 0, resource: film.createView() },
        { binding: 1, resource: { buffer: report } },
      ],
    });
  }
  function encode(encoder) {
    encoder.clearBuffer(report);
    const pass = encoder.beginComputePass();
    pass.setPipeline(pipeline);
    pass.setBindGroup(0, group);
    pass.dispatchWorkgroups(nx, ny);
    pass.end();
    encoder.copyBufferToBuffer(report, 0, read, 0, read.size);
  }
  async function result() {
    await read.mapAsync(GPUMapMode.READ);
    try {
      const words = new Uint32Array(read.getMappedRange());
      const missing = [];
      for (let i = 0; i < words.length; i++)
        if (words[i] !== 1) missing.push([(i % nx) * side, Math.floor(i / nx) * side, words[i]]);
      return missing;
    } finally {
      read.unmap();
    }
  }
  return {
    resize,
    encode,
    result,
    inspect() {
      const encoder = device.createCommandEncoder();
      encode(encoder);
      device.queue.submit([encoder.finish()]);
      return result();
    },
    get blockSide() { return side; },
    get reportBytes() {
      return read?.size ?? 0;
    },
    close() {
      report?.destroy();
      read?.destroy();
    },
  };
}
