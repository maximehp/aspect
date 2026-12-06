// Certify continuous camera regions from the same ordered, packed shapes used
// by trace(). The table depends on aspect ratio and pose, never pixel density.
const cells = 32;
export const regionSide = cells;

const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

export function primaryBounds(geo, count) {
  if (!Number.isInteger(count) || count <= 0 || count * 44 > geo.length) return [];
  const boxes = [];
  for (let i = 0; i < count; i++) {
    const at = (k, low) =>
      Array.from(
        { length: 3 },
        (_, j) => geo[44 * i + k + j] + (low === undefined ? 0 : geo[44 * i + low + j]),
      );
    const c = at(0, 32),
      shape = geo.subarray(44 * i);
    let lo,
      hi,
      axis = -1;
    if (!shape[3] && shape[27]) {
      axis = shape[35];
      const dimensions = [axis, shape[24], shape[28]];
      if (dimensions.some((k) => !Number.isInteger(k) || k < 0 || k > 2) || new Set(dimensions).size !== 3)
        return [];
      lo = c.slice();
      hi = c.slice();
      for (const k of [24, 28]) {
        const dimension = shape[k],
          low = k + 12;
        lo[dimension] = shape[k + 1] + shape[low + 1];
        hi[dimension] = shape[k + 2] + shape[low + 2];
      }
    } else {
      let extent;
      if (shape[3]) {
        const axes = [at(4, 24), at(8, 28), at(12, 36)],
          half = at(16, 40);
        if (half.some((v) => v < 0)) return [];
        if (axes.some((v, j) => axes.some((w, k) => Math.abs(dot(v, w) - Number(j === k)) > 1e-8))) return [];
        extent = c.map((_, k) => axes.reduce((sum, v, j) => sum + Math.abs(v[k]) * half[j], 0));
      } else {
        const u = at(4, 24),
          v = at(8, 28),
          n = at(12, 16);
        const a = cross(v, n),
          b = cross(n, u),
          det = dot(u, a);
        if (Math.abs(det) < 1e-8 || Math.hypot(...u) * Math.hypot(...v) > 2 * Math.abs(det)) return [];
        extent = a.map((x, k) => (Math.abs(x) + Math.abs(b[k])) / Math.abs(det));
      }
      lo = c.map((x, k) => x - extent[k]);
      hi = c.map((x, k) => x + extent[k]);
    }
    if (![...lo, ...hi].every(Number.isFinite) || lo.some((v, i) => v > hi[i])) return [];
    boxes.push({ lo, hi, axis });
  }
  return boxes;
}

// For a positive ray parameter t, the possible coordinates are enclosed by
// eye + [dLo,dHi]*t. Intersect the six necessary half-line inequalities.
function earliest(box, dLo, dHi) {
  let near = 0,
    far = Infinity;
  for (let k = 0; k < 3; k++) {
    const lo = box.lo[k], hi = box.hi[k];
    if (dHi[k] > 0) near = Math.max(near, lo / dHi[k]);
    else if (dHi[k] < 0) far = Math.min(far, lo / dHi[k]);
    else if (lo > 0) return Infinity;
    if (dLo[k] < 0) near = Math.max(near, hi / dLo[k]);
    else if (dLo[k] > 0) far = Math.min(far, hi / dLo[k]);
    else if (hi < 0) return Infinity;
    if (far < near) return Infinity;
  }
  return near;
}

export function primaryRegions(boxes, camera, aspect) {
  const owners = new Int32Array(cells * cells).fill(-1);
  const eye = camera.position,
    { yaw, pitch, fov } = camera;
  if (![...eye, yaw, pitch, fov, aspect].every(Number.isFinite)) return owners;
  const radius = Math.tan(fov / 2);
  if (!boxes.length || !(radius > 0 && radius <= 2 && aspect > 0 && aspect <= 4)) return owners;
  let scale = Math.max(1, ...eye.map(Math.abs));
  for (const b of boxes) scale = Math.max(scale, ...b.lo.map(Math.abs), ...b.hi.map(Math.abs));
  if (!(scale <= 1024)) return owners;
  // The leaf shader uses 8e-6 guards around float intersections. Limit the
  // depth/conditioning of fast hits and enlarge every intervening shape.
  const relative = boxes.map(({ lo, hi, localPadding, onlyPlane }) => {
    const magnitude = localPadding ? Math.max(1, ...eye.map(Math.abs), ...lo.map(Math.abs), ...hi.map(Math.abs)) : scale;
    const pad = 0.002 * magnitude;
    return { pad, magnitude,
      lo: lo.map((v, k) => onlyPlane !== undefined && k !== onlyPlane ? -Infinity : v - pad - eye[k]),
      hi: hi.map((v, k) => onlyPlane !== undefined && k !== onlyPlane ? Infinity : v + pad - eye[k]),
    };
  });
  const c = Math.cos(yaw),
    s = Math.sin(yaw),
    v = Math.cos(pitch),
    t = Math.sin(pitch);
  const f = [s * v, t, -c * v],
    right = [c, 0, s],
    up = [-s * t, v, c * t];
  const extent = f.map((_, k) => ((Math.abs(right[k]) * aspect + Math.abs(up[k])) * radius) / cells);
  const entry = new Float64Array(boxes.length);
  function ownerAt(x, y, size) {
    const u = ((2 * x + size) / cells - 1) * radius * aspect,
      w = (1 - (2 * y + size) / cells) * radius;
    const reach = extent.map(v => v * size + 2e-6);
    const mid = f.map((a, k) => a + right[k] * u + up[k] * w);
    const dLo = mid.map((a, k) => a - reach[k]),
      dHi = mid.map((a, k) => a + reach[k]);
    let first = -1,
      next = Infinity;
    for (let i = 0; i < boxes.length; i++) {
      entry[i] = earliest(relative[i], dLo, dHi);
      if (!Number.isFinite(entry[i])) continue;
      if (first < 0 || entry[i] < entry[first]) {
        if (first >= 0) next = entry[first];
        first = i;
      } else next = Math.min(next, entry[i]);
    }
    if (first < 0) return -1;
    const b = boxes[first],
      k = b.axis;
    if (k < 0 || dLo[k] * dHi[k] <= 0 || Math.min(Math.abs(dLo[k]), Math.abs(dHi[k])) < 0.04) return -1;
    const delta = b.lo[k] - eye[k],
      t0 = delta / dLo[k],
      t1 = delta / dHi[k];
    const near = Math.min(t0, t1),
      far = Math.max(t0, t1);
    const {pad, magnitude} = relative[first];
    if (near <= pad || far > 16 * magnitude || far + pad >= next) return -1;
    let covered = true;
    for (let j = 0; j < 3; j++)
      if (j !== k) {
        const a = dLo[j] * near,
          z = dLo[j] * far,
          h = dHi[j] * near,
          q = dHi[j] * far;
        if (eye[j] + Math.min(a, z) <= b.lo[j] + pad || eye[j] + Math.max(h, q) >= b.hi[j] - pad)
          covered = false;
      }
    return covered ? first : -1;
  }
  // A continuous proof for a larger rectangle covers all the nested cells.
  // Subdivide only the ambiguous rectangles. Leaves retain exhaustive fallback.
  function cover(x, y, size) {
    const owner = ownerAt(x, y, size);
    if (size === 1 || owner >= 0) {
      for (let j = y; j < y + size; j++) owners.fill(owner, j * cells + x, j * cells + x + size);
      return;
    }
    const half = size / 2;
    for (let j = y; j < y + size; j += half)
      for (let i = x; i < x + size; i += half) cover(i, j, half);
  }
  for (let y = 0; y < cells; y += 4)
    for (let x = 0; x < cells; x += 4) cover(x, y, 4);
  return owners;
}

export function primaryRegionShader(shader) {
  // Only the eye ray enters the certified interval. Light visibility and
  // arbitrary field/audit queries continue to use the exhaustive trace.
  const signature = 'fn trace(origin:vec3f,ray:Ray,skip:i32,end:f32,anchor:bool,keys:PointKey)->Hit {';
  const pixel = 'fn pixelAt(ix:vec2u)->Audit {';
  const eye = 'let h=trace(view.eye.xyz,d,-1,INF,false,PointKey());';
  const display = 'let a=pixelAt(vec2u(p.xy));';
  const functionBody = (head) => {
    const start = shader.indexOf(head);
    const end = shader.indexOf('\n}', start);
    return start < 0 || end < 0 ? '' : shader.slice(start, end + 2);
  };
  const trace = functionBody(signature),
    evaluate = functionBody(pixel);
  const loop = 'for(var i=0u;i<u32(bank[0].y);i++){';
  if (!trace.includes(loop) || !evaluate.includes(eye) || !shader.includes(display)) return shader;
  // Keep the full leaf arithmetic even for a single certified face. Metal can
  // select different rounding when only the time and normal expressions remain.
  const limited = trace
    .replace('fn trace(', 'fn traceRange(')
    .replace('keys:PointKey)', 'keys:PointKey,begin:u32,stop:u32)')
    .replace(loop, 'for(var i=begin;i<stop;i++){');
  const displayPixel = evaluate
    .replace('fn pixelAt(', 'fn displayPixel(')
    .replace(eye, 'let h=primaryHit(ix,d);');
  return (
    shader.replace(display, 'let a=displayPixel(vec2u(p.xy));') +
    `
  @group(0) @binding(5) var<storage,read> certified:array<i32>;
  ${limited}
  fn primaryOwnerCell(ix:vec2u)->i32 {
    let sample8=8u*ix+vec2u(vec2i(4)+subpixel);
    let cell=sample8*${cells}u/(8u*view.size.xy);
    return certified[cell.y*${cells}u+cell.x];
  }
  fn primaryHit(ix:vec2u,ray:Ray)->Hit {
    let owner=primaryOwnerCell(ix);
    if(owner>=0){return traceRange(view.eye.xyz,ray,-1,INF,false,PointKey(),u32(owner),u32(owner)+1u);}
    return trace(view.eye.xyz,ray,-1,INF,false,PointKey());
  }
  ${displayPixel}`
  );
}
