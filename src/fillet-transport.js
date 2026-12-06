import {projectSurfaces} from './projected-surfaces.js';
import {compileIncidence} from './optical-incidence.js';
import {painter,cameraSeparators} from './painter.js';
const mul = (v, s) => v.map((x) => x * s);
export class Scanlines {
  constructor(module) {
    this.wasm = new WebAssembly.Instance(module, {
      geometry:{nearer:(i,j,x,y)=>this.projected.nearer(i,j,x,y)}
    }).exports;
    this.reset();
  }
  reset() {
    this.end = Number(this.wasm.__heap_base);
  }
  space(bytes) {
    const at = Math.ceil(this.end / 8) * 8;
    this.end = at + bytes;
    const memory = this.wasm.memory;
    if (this.end > memory.buffer.byteLength)
      memory.grow(Math.ceil((this.end - memory.buffer.byteLength) / 65536));
    return at;
  }
  put(Type, data) {
    const p = this.space(Type.BYTES_PER_ELEMENT * data.length);
    new Type(this.wasm.memory.buffer, p, data.length).set(data);
    return p;
  }

  prepare(scene,geometry=compileIncidence(scene.shapes)) {
    this.reset();
    this.geometry=geometry;
    this.separators=cameraSeparators(geometry);
    this.mark=this.end;
  }
  render(camera,w,h){
    this.end=this.mark;
    const ordered = painter(this.separators, camera.position).reverse(),
      ids = [],
      groups = [];
    ordered.forEach((group, i) => {
      for (const id of Array.isArray(group) ? group : [group]) {
        ids.push(id);
        groups.push(i);
      }
    });
    const order = this.put(Int32Array, ids),
      group = this.put(Int32Array, groups);
    const cx = Math.cos(camera.yaw),
      sx = Math.sin(camera.yaw),
      cy = Math.cos(camera.pitch),
      sy = Math.sin(camera.pitch);
    const step = (2 * Math.tan(camera.fov / 2)) / h,
      dx = mul([cx, 0, sx], step),
      dy = mul([-sx * sy, cy, cx * sy], step);
    const base = [sx * cy, sy, -cx * cy].map((x, k) => x + (0.5 - w / 2) * dx[k] + (0.5 - h / 2) * dy[k]);
    this.projected=projectSurfaces(this.geometry,camera.position,base,dx,dy,w,h);
    const rows=this.put(Int32Array,this.projected.data),kinds=this.put(Int32Array,this.projected.kinds);
    const stats = this.space(16),
      mark = this.end;
    let cap = this.capacity || 4 * h;
    for (;;) {
      this.end = mark;
      const out = this.space(16 * cap);
      new Int32Array(this.wasm.memory.buffer, stats, 4).fill(0);
      const used = this.wasm.renderRuns(
        ids.length,kinds,rows,order,group,
        w,
        h,
        out,
        cap,
        stats,
      );
      if (used > cap) {
        cap = Math.max(cap * 2, used);
        continue;
      }
      this.capacity = cap;
      return {
        runs: new Int32Array(this.wasm.memory.buffer, out, 4 * used),
        stats: Array.from(new Int32Array(this.wasm.memory.buffer, stats, 4)),
        surfaceAt:this.projected.surfaceAt,
        planeBox:this.projected.planeBox,
        shadowIntervals:this.projected.shadowIntervals,
        eye:camera.position,
        base,
        dx,
        dy,
      };
    }
  }
}
