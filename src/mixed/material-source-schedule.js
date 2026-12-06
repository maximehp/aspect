import {enclosedPoint} from './glazed-enclosures.js';

// A sheet's normal is fixed, so a strict half-space separation of its
// entire support from a finite source rules out that source at every point.
// The closed-enclosure certificates also apply to receivers behind the eye.
// The shader checks the actual point before using its sided source list.
export function materialSourceSchedules(shapes, paths, domains, put) {
  if (!paths.length || paths.length > 23) return null;
  const full = (1 << paths.length) - 1;
  let first, excluded = 0;
  for (const s of shapes) {
    const scale = Math.max(1, ...s.lo.map(Math.abs), ...s.hi.map(Math.abs));
    const lo = s.lo.map(v => Math.fround(v - 1e-5 * scale));
    const hi = s.hi.map(v => Math.fround(v + 1e-5 * scale));
    const corners = Array.from({length:8}, (_,i) => lo.map((v,k) => i & (1 << k) ? hi[k] : v));
    const masks = [full, full];
    for (const [j,path] of paths.entries()) {
      const lamp = shapes[path.lamp];
      for (let side=0; side<2; side++) {
        let absent = path.mirror >= 0 && (path.mirror === s.i ||
          domains.folded.has(path.lamp+'/'+path.mirror));
        const n = s.r ? null : s.n.map(v => side ? -v : v);
        if (!absent && path.mirror < 0 && path.gate < 0) {
          absent = domains.boxes.get(path.lamp)?.some(box =>
            corners.every(p => enclosedPoint(box,p,n,s)));
        }
        if (!absent && n && path.mirror < 0) {
          // Both dot products are affine. Use the most permissive values
          // on the AABB and the four actual emitter corners. The margin
          // includes the packet's float32 centre, half axes and dot products.
          const guard = 1e-5 * Math.max(scale, ...lamp.vertices.flat().map(Math.abs));
          const behind = vertices => corners.every(p => vertices.every(q =>
            n[0]*(q[0]-p[0]) + n[1]*(q[1]-p[1]) + n[2]*(q[2]-p[2]) < -guard));
          absent = behind(lamp.vertices);
        }
        if (absent) { masks[side] ^= 1 << j; excluded++; }
      }
    }
    const at = put(...lo,masks[0]);
    if (first === undefined) first = at;
    put(...hi,masks[1]);
  }
  return {first, excluded, relationships:2 * shapes.length * paths.length, bytes:32 * shapes.length};
}

export function materialSourceScheduleShader(source, layout, header) {
  if (!layout.paths || layout.paths > 23) return source;
  const loop = new RegExp('for\\(var j=0;j<'+layout.paths+';j\\+\\+\\)\\{(\\s*let path=vec2i\\(bank\\['+layout.base+'\\+j\\]\\.xy\\);)');
  if (!loop.test(source)) return source;
  return source.replace(loop,`let bound=i32(zones[${header}].w)+2*id;
    let a=zones[bound];let b=zones[bound+1];var remaining=${(1<<layout.paths)-1}u;
    if(all(p>=a.xyz) && all(p<=b.xyz)){remaining=u32(select(a.w,b.w,side!=0));}
    while(remaining!=0u){let j=i32(countTrailingZeros(remaining));remaining&=remaining-1u;$1`);
}
