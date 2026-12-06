const vertex = `#version 300 es
layout(location=0) in vec3 p;layout(location=1) in vec3 n;layout(location=2) in vec2 tex;
layout(location=3) in vec3 rgb;layout(location=4) in vec3 front;layout(location=5) in vec3 back;
layout(location=6) in float mat;
uniform vec3 eye,right,up,forward;uniform float aspect;
out vec3 position,normal,vertexColor,frontLight,backLight;out vec2 uv;flat out int material,receiver;
void main(){
  vec3 q=p-eye;float z=dot(q,forward);
  gl_Position=vec4(dot(q,right)/(.57*aspect),dot(q,up)/.57,1.00018752*z-.03000281,z);
  position=p;normal=n;uv=tex;vertexColor=rgb;frontLight=front;backLight=back;material=int(mat);receiver=gl_VertexID/3;
}`;
const skyVertex = `#version 300 es
out vec2 screen;void main(){screen=vec2((gl_VertexID<<1)&2,gl_VertexID&2)*2.-1.;gl_Position=vec4(screen,0,1);}`;
const skyFragment = `#version 300 es
precision highp float;in vec2 screen;out vec4 color;
uniform vec3 right,up,forward,zenith,horizon;uniform float aspect,intensity;
void main(){vec3 d=normalize(forward+.57*(aspect*screen.x*right+screen.y*up));
vec3 l=mix(horizon,zenith,sqrt(max(0.,d.y)))*intensity;l=l/(l+.74);
color=vec4(mix(12.92*l,1.055*pow(l,vec3(1./2.4))-.055,greaterThan(l,vec3(.0031308))),1);}`;

export async function createMeshProjector(canvas) {
  const source = await fetch(new URL('./surface.frag', import.meta.url));
  if (!source.ok) throw Error('Missing mesh projection shader.');
  const gl = canvas.getContext('webgl2', { alpha: false, antialias: true, preserveDrawingBuffer: true });
  if (!gl) throw Error('Imported mesh projection requires WebGL 2.');
  function program(v, f) {
    const p = gl.createProgram();
    for (const [kind, s] of [
      [gl.VERTEX_SHADER, v],
      [gl.FRAGMENT_SHADER, f],
    ]) {
      const sh = gl.createShader(kind);
      gl.shaderSource(sh, s);
      gl.compileShader(sh);
      if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(sh));
      gl.attachShader(p, sh);
      gl.deleteShader(sh);
    }
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(p));
    const u = {};
    for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) {
      const name = gl.getActiveUniform(p, i).name;
      u[name] = gl.getUniformLocation(p, name);
    }
    return { p, u };
  }
  const surface = program(vertex, await source.text()),
    sky = program(skyVertex, skyFragment);
  const limit = gl.getParameter(gl.MAX_TEXTURE_SIZE),
    width = Math.min(1024, limit);
  const textures = Array.from({ length: 4 }, () => gl.createTexture()),
    buffer = gl.createBuffer(),
    vao = gl.createVertexArray();
  gl.bindVertexArray(vao);
  gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
  let offset = 0;
  [3, 3, 2, 3, 3, 3, 1].forEach((n, i) => {
    gl.enableVertexAttribArray(i);
    gl.vertexAttribPointer(i, n, gl.FLOAT, false, 72, offset);
    offset += 4 * n;
  });
  gl.bindVertexArray(null);
  function upload(i, values, bytes = false) {
    const h = Math.max(1, Math.ceil(values.length / (width * 4)));
    if (h > limit) throw Error('Mesh data exceeds the device texture capacity.');
    const data = bytes ? new Uint8Array(width * h * 4) : new Float32Array(width * h * 4);
    data.set(values);
    gl.activeTexture(gl.TEXTURE0 + i);
    gl.bindTexture(gl.TEXTURE_2D, textures[i]);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    gl.texImage2D(
      gl.TEXTURE_2D,
      0,
      bytes ? gl.RGBA8 : gl.RGBA32F,
      width,
      h,
      0,
      gl.RGBA,
      bytes ? gl.UNSIGNED_BYTE : gl.FLOAT,
      data,
    );
  }
  let installed;
  function install(packet) {
    const offsets = [],
      count = packet.textures.reduce((n, t) => {
        offsets.push(n);
        return n + t.width * t.height;
      }, 0);
    if (count >= 2 ** 24 || count > width * limit)
      throw Error('The model textures exceed the supported packed address range.');
    const pixels = new Uint8Array(count * 4);
    packet.textures.forEach((t, i) => pixels.set(t.pixels, 4 * offsets[i]));
    const materials = packet.materials.flatMap((m) => {
      const img = packet.textures[m.map];
      return [
        ...m.rgb,
        img ? offsets[m.map] : -1,
        img?.width ?? 0,
        img?.height ?? 0,
        (m.wrapS ?? 0) + 4 * (m.wrapT ?? 0),
        Number(Boolean(m.linear)),
      ];
    });
    upload(0, packet.tree);
    upload(1, packet.geometry);
    upload(2, materials);
    upload(3, pixels, true);
    gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
    gl.bufferData(gl.ARRAY_BUFFER, packet.vertices, gl.STATIC_DRAW);
    if (gl.getError() !== gl.NO_ERROR) throw Error('Device could not install this mesh.');
    installed = packet;
  }
  const debug = gl.getExtension('WEBGL_debug_renderer_info');
  return {
    adapter: debug ? gl.getParameter(debug.UNMASKED_RENDERER_WEBGL) : gl.getParameter(gl.RENDERER),
    async project(packet, camera, [w, h], intensity) {
      const illumination = packet.lighting;
      const changed = installed !== packet;
      if (changed) install(packet);
      if (canvas.width !== w) canvas.width = w;
      if (canvas.height !== h) canvas.height = h;
      if (gl.drawingBufferWidth !== w || gl.drawingBufferHeight !== h)
        throw Error('The requested mesh viewport exceeds the drawable.');
      gl.viewport(0, 0, w, h);
      gl.clear(gl.DEPTH_BUFFER_BIT);
      const cx = Math.cos(camera.yaw),
        sx = Math.sin(camera.yaw),
        cy = Math.cos(camera.pitch),
        sy = Math.sin(camera.pitch);
      for (const pass of [sky, surface]) {
        const { p, u } = pass;
        gl.useProgram(p);
        gl.uniform3fv(u.right, [cx, 0, sx]);
        gl.uniform3fv(u.up, [-sx * sy, cy, cx * sy]);
        gl.uniform3fv(u.forward, [sx * cy, sy, -cx * cy]);
        gl.uniform1f(u.aspect, w / h);
        gl.uniform1f(u.intensity, intensity);
        if (pass === sky) {
          gl.disable(gl.DEPTH_TEST);
          gl.bindVertexArray(null);
          gl.uniform3fv(u.zenith, illumination.zenith);
          gl.uniform3fv(u.horizon, illumination.horizon);
          gl.drawArrays(gl.TRIANGLES, 0, 3);
        } else {
          gl.enable(gl.DEPTH_TEST);
          gl.bindVertexArray(vao);
          gl.uniform3fv(u.eye, camera.position);
          gl.uniform3fv(u.sun, illumination.sun);
          gl.uniform3fv(u.sunRGB, illumination.sunRGB);
          gl.uniform1i(u.bankWidth, width);
          ['tree', 'geometry', 'finishes', 'images'].forEach((k, i) => gl.uniform1i(u[k], i));
          gl.drawArrays(gl.TRIANGLES, 0, packet.vertices.length / 18);
        }
      }
      const fence = gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE, 0);
      gl.flush();
      try {
        let status;
        do {
          await new Promise((r) => setTimeout(r, 1));
          status = gl.clientWaitSync(fence, 0, 0);
          if (status === gl.WAIT_FAILED || gl.isContextLost()) throw Error('Mesh projection failed.');
        } while (status === gl.TIMEOUT_EXPIRED);
      } finally {
        gl.deleteSync(fence);
      }
      if (gl.getError() !== gl.NO_ERROR) throw Error('Mesh projection failed on the device.');
      return {
        published: true,
        approximate: true,
        method: 'two-sided diffuse mesh field',
        counters: {
          opticalUploads: Number(changed),
          triangles: packet.stats.triangles,
          completedPixels: w * h,
        },
      };
    },
    close() {
      gl.getExtension('WEBGL_lose_context')?.loseContext();
    },
  };
}
