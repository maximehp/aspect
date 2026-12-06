// Evaluate the angular constants of the authored sphere silhouette on the
// same device as its material expressions. The table is shared by all
// receivers, views, source poses and sizes of the resident projector.
export async function sphereContourBasis(device){
  const module=device.createShaderModule({code:`
    @group(0) @binding(0) var<storage,read_write> basis:array<vec4f,24>;
    const pi=3.141592653589793;
    @compute @workgroup_size(24) fn prepare(@builtin(local_invocation_index) i:u32){
      let a=f32(i)*pi/12.;let b=f32((i+1u)%24u)*pi/12.;
      basis[i]=vec4f(cos(a),sin(a),cos(b),sin(b));
    }`});
  const pipeline=await device.createComputePipelineAsync({layout:'auto',compute:{module,entryPoint:'prepare'}});
  const buffer=device.createBuffer({size:24*16,usage:GPUBufferUsage.STORAGE|GPUBufferUsage.UNIFORM});
  const group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),entries:[{binding:0,resource:{buffer}}]});
  const encoder=device.createCommandEncoder(),pass=encoder.beginComputePass();
  pass.setPipeline(pipeline);pass.setBindGroup(0,group);pass.dispatchWorkgroups(1);pass.end();
  device.queue.submit([encoder.finish()]);return buffer;
}
