// Installed only by the control replay. Sample the *same* shader module and
// bound storage used by the last render pass without modifying its uniform.
(() => {
  let device, module, storage, view, pipe, moduleDigest;
  const shader = GPUDevice.prototype.createShaderModule,
    bind = GPUDevice.prototype.createBindGroup,
    write = GPUQueue.prototype.writeBuffer;
  GPUDevice.prototype.createShaderModule = function (desc) {
    const m = shader.call(this, desc);
    if (desc.code.includes('fn sampleSurface(')) {
      device = this;
      module = m;
      pipe = null;
      moduleDigest = crypto.subtle.digest('SHA-256', new TextEncoder().encode(desc.code)).then(
        (bytes) => Array.from(new Uint8Array(bytes), (v) => v.toString(16).padStart(2, '0')).join(''),
      );
    }
    return m;
  };
  GPUDevice.prototype.createBindGroup = function (desc) {
    if (this === device && desc.entries[0]?.resource.buffer && desc.entries[1]?.resource.buffer && desc.entries[2]?.resource.buffer)
      storage = desc.entries.slice(0, 3);
    return bind.call(this, desc);
  };
  GPUQueue.prototype.writeBuffer = function (buffer, start, data, ...extra) {
    if (data.byteLength === 176 && buffer.size === 176 && buffer.usage & GPUBufferUsage.UNIFORM) {
      view = new Uint8Array(data.buffer ?? data, data.byteOffset ?? 0, data.byteLength).slice();
    }
    return write.call(this, buffer, start, data, ...extra);
  };
  window.auditRoomView = () => Array.from(view);
  window.auditRoomModule = () => moduleDigest;
  window.auditRoomField = async (encoded, count, originY = 0, crop = null) => {
    if (!storage || !view) throw Error('No presented room to inspect');
    pipe ??= await device.createComputePipelineAsync({
      layout: 'auto',
      compute: { module, entryPoint: 'check' },
    });
    const bytes = crop ? Uint8Array.from(crop.view) : view.slice(),
      u = new Uint32Array(bytes.buffer);
    new Float32Array(bytes.buffer)[3] = crop?.width ?? u[24];
    u[27] = originY;
    const sites = encoded ? Uint8Array.from(atob(encoded), (c) => c.charCodeAt(0)) : new Uint8Array(16);
    const buffer = (size, usage) => device.createBuffer({ size, usage });
    const uniform = buffer(176, GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST),
      points = buffer(sites.byteLength, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST),
      output = buffer(count * 48, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC),
      read = buffer(count * 48, GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ);
    try {
      write.call(device.queue, uniform, 0, bytes);
      write.call(device.queue, points, 0, sites);
      const entries = [storage[0].resource.buffer, uniform, storage[2].resource.buffer, output, points].map(
        (b, binding) => ({ binding, resource: { buffer: b } }),
      );
      const group = bind.call(device, { layout: pipe.getBindGroupLayout(0), entries });
      const enc = device.createCommandEncoder(),
        pass = enc.beginComputePass();
      pass.setPipeline(pipe);
      pass.setBindGroup(0, group);
      pass.dispatchWorkgroups(Math.ceil(count / 64));
      pass.end();
      enc.copyBufferToBuffer(output, 0, read, 0, count * 48);
      device.queue.submit([enc.finish()]);
      await read.mapAsync(GPUMapMode.READ);
      const pixels = new Uint8Array(read.getMappedRange());
      let str = '';
      for (let at = 0; at < pixels.length; at += 16384)
        str += String.fromCharCode(...pixels.subarray(at, at + 16384));
      return btoa(str);
    } finally {
      read.destroy();
      output.destroy();
      points.destroy();
      uniform.destroy();
    }
  };
})();
