// Read the mixed packet's packed quadrilaterals, spheres and rounded bodies.
// Only complete axis-aligned opaque rectangles without contact redirects can
// certify ownership. Every other body still participates in depth exclusion.
import { primaryRegions, regionSide } from '../primary-regions.js';

export function mixedBounds(geo, readSides) {
  if (!geo?.length || geo.length % 44) return [];
  const boxes = [];
  for (let offset = 0; offset < geo.length; offset += 44) {
    const s = geo.subarray(offset, offset + 44);
    const center = Array.from(s.slice(0, 3));
    const vertices = Array.from({ length: 4 }, (_, j) => Array.from(s.slice(8 + 4 * j, 11 + 4 * j)));
    let lo,
      hi,
      axis = -1,
      onlyPlane;
    if (s[3] !== 0) {
      let extent = center.map(() => s[3]);
      if (s[3] < 0) {
        const axes = vertices.slice(0, 3);
        const dot = (a, b) => a.reduce((sum, x, i) => sum + x * b[i], 0);
        if (axes.some((a, i) => axes.some((b, j) => Math.abs(dot(a, b) - Number(i === j)) > 1e-6))) return [];
        if ([11, 15, 19].some((i) => s[i] < -s[3])) return [];
        extent = center.map((_, k) => axes.reduce((x, a, i) => x + Math.abs(a[k]) * s[11 + 4 * i], 0));
      }
      lo = center.map((v, k) => v - extent[k]);
      hi = center.map((v, k) => v + extent[k]);
    } else {
      lo = center.map((_, k) => Math.min(...vertices.map((v) => v[k])));
      hi = center.map((_, k) => Math.max(...vertices.map((v) => v[k])));
      // Very acute corners can enlarge the leaf's side tolerance beyond
      // our padding. Withhold the entire proof on ill-conditioned geometry.
      const k = lo.findIndex(
        (x, i) =>
          x === hi[i] &&
          center[i] === x &&
          Math.abs(s[4 + i]) === 1 &&
          [0, 1, 2].every((j) => j === i || s[4 + j] === 0),
      );
      const sides = readSides(4*s[34]);
      const normal = s.subarray(4,7);
      for (let j = 0; j < 4; j++) {
        const a = vertices[(j + 3) % 4].map((v, k) => v - vertices[j][k]);
        const b = vertices[(j + 1) % 4].map((v, k) => v - vertices[j][k]);
        const lengths = Math.hypot(...a) * Math.hypot(...b);
        const expected = [0,1,2].map(i => normal[(i+1)%3]*b[(i+2)%3] - normal[(i+2)%3]*b[(i+1)%3]);
        const length = Math.hypot(...expected);
        const validSide = expected.every((v,i) => Math.abs(v/length-sides?.[4*j+i]) < 1e-5);
        if (!validSide || !(lengths > 0) || Math.abs(a.reduce((sum, x, k) => sum + x * b[k], 0)) >= 0.99 * lengths) {
          if (k < 0) return [];
          // The infinite supporting plane is still a valid depth bound even
          // when the finite footprint cannot certify any ownership.
          onlyPlane = k;
        }
      }
      if (k >= 0 && onlyPlane === undefined && s[7] === 0 && !s[37]) {
        const corners = new Set(vertices.map((v) => v.join(',')));
        if (corners.size === 4 && vertices.every((v) => v.every((x, j) => x === lo[j] || x === hi[j])))
          axis = k;
      }
    }
    if (![...lo, ...hi].every(Number.isFinite)) return [];
    boxes.push({ lo, hi, axis, onlyPlane, localPadding: true });
  }
  return boxes;
}

export function mixedPrimaryShader(source) {
  const start = 'var primary=-2;var uniformOwner=true;\n  for(var i=0;i<4;i++){';
  const end = '  let emitterPixel=emitterEdge(view.eye.xyz,center,!uniformOwner);';
  if (!source.includes(start) || !source.includes(end) || !source.includes('fn cameraTileStamp()'))
    return source;
  const first = source.match(/fn first\(p:vec3f,d:vec3f,owner:i32\)->Hit\{[\s\S]*?\n\}/)?.[0];
  const count = first?.match(/for\(var i=0;i<(\d+);i\+\+\)\{/)?.[1];
  const eyeTrace = 'let h=first(q.p,q.d,q.owner);';
  if (!count || !source.includes(eyeTrace) || !source.includes('var L=radiance(view.eye.xyz,d);'))
    return source;
  const search = first
    .replace('fn first(', 'fn firstRange(')
    .replace('owner:i32)', 'owner:i32,low:i32,high:i32)')
    .replace(`for(var i=0;i<${count};i++){`, 'for(var i=low;i<high;i++){');
  // The four corners of a pixel and all its subpixels lie in this same cell.
  // Pixels meeting a cell boundary retain all four original searches.
  return source
    .replace('@workgroup_size(4,4) fn cameraSamples', '@workgroup_size(4,CAMERA_SAMPLE_Y) fn cameraSamples')
    .replace(
      first,
      search + `\nfn first(p:vec3f,d:vec3f,owner:i32)->Hit{return firstRange(p,d,owner,0,${count});}`,
    )
    .replace('fn radiance(eye:vec3f,dir:vec3f)', 'fn radiance(eye:vec3f,dir:vec3f,certified:i32)')
    .replace(
      eyeTrace,
      `let proved=q.owner<0 && certified>=0;
      let h=firstRange(q.p,q.d,q.owner,select(0,certified,proved),select(${count},certified+1,proved));`,
    )
    .replace('linear=radiance(view.eye.xyz,d);', 'linear=radiance(view.eye.xyz,d,-1);')
    .replace('var L=radiance(view.eye.xyz,d);', 'var L=radiance(view.eye.xyz,d,footprintOwner(pixel));')
    .replace(
      '@compute @workgroup_size(4,4) fn classifyCameraPixel',
      `
    override CAMERA_SAMPLE_Y:u32=4u;
    @group(0) @binding(5) var<storage,read> mixedOwners:array<i32>;
    fn footprintOwner(pixel:vec2u)->i32{
      let low=pixel*${regionSide}u/view.size.xy;
      let high=(pixel+1u)*${regionSide}u/view.size.xy;
      if(all(low==high)){return mixedOwners[low.y*${regionSide}u+low.x];}
      return -1;
    }
    @compute @workgroup_size(4,4) fn classifyCameraPixel`,
    )
    .replace(
      start,
      `var primary=footprintOwner(pixel);var uniformOwner=true;
    if(primary<0){
    for(var i=0;i<4;i++){`,
    )
    .replace(end, '  }\n' + end);
}

// Store one proof per resident camera, independent of the display dimensions.
export function mixedCameraOwners(device) {
  const buffer = device.createBuffer({
    size: regionSide ** 2 * 4,
    usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
  });
  let geo, boxes, key;
  let sides = new Map();
  const stats = { mixedProofUploads: 0, mixedProofCells: 0, mixedProofMs: 0 };
  return {
    buffer,
    stats,
    writeGeometry(start, data, length) {
      if (start === 0 && length === data.length) geo = data.slice();
      else geo.set(data, start);
      const next = new Map();
      for(let i=0;i<geo.length;i+=44) if(geo[i+3]===0) {
        const at=4*geo[i+34];
        next.set(at,sides.get(at) ?? new Float32Array(16).fill(NaN));
      }
      sides=next;
      boxes = null;
    },
    writeBank(start,data) {
      for(const [at,record] of sides){
        const lo=Math.max(start,at), hi=Math.min(start+data.length,at+16);
        if(hi<=lo)continue;
        record.set(data.subarray(lo-start,hi-start),lo-at);
        boxes=null;
      }
    },
    prepare(camera, aspect) {
      const pose = [...camera.position, camera.yaw, camera.pitch, camera.fov, aspect];
      if (boxes && key && pose.every((v, j) => v === key[j])) return;
      const start = performance.now();
      boxes ??= mixedBounds(geo,at=>sides.get(at));
      const owners = primaryRegions(boxes, camera, aspect);
      device.queue.writeBuffer(buffer, 0, owners);
      key = pose;
      stats.mixedProofMs += performance.now() - start;
      stats.mixedProofUploads++;
      stats.mixedProofCells = owners.reduce((n, i) => n + Number(i >= 0), 0);
    },
  };
}
