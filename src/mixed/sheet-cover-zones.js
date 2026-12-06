// Read the merged sheet geometry in an immutable program. Unknown packet
// encodings keep their original coverage test.
const calls = /if \(sheetCovers\(l,p,((?:vec3f\([^()]*\),?){4})\)\)\{return 0\.;\}/g;
export function sheetCoverLayout(shader) {
  return [...shader.matchAll(calls)]
    .map(([statement, args]) => ({
      statement,
      args,
      vertices: [...args.matchAll(/vec3f\(([^()]*)\)/g)].map((m) => m[1].split(',').map(Number)),
    }))
    .filter(
      (c) => c.vertices.length === 4 && c.vertices.every((p) => p.length === 3 && p.every(Number.isFinite)),
    );
}
const sub = (a, b) => a.map((x, k) => x - b[k]);
const dot = (a, b) => a.reduce((s, x, k) => s + x * b[k], 0);
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
function constantCoverage(vertices, source, points) {
  const n = cross(sub(vertices[1], vertices[0]), sub(vertices[3], vertices[0]));
  const h = points.map((p) => dot(n, sub(vertices[0], p)));
  const z = source.map((q) => dot(n, sub(q, vertices[0])));
  const extent = Math.max(1, ...[...vertices, ...points, ...source].flat().map(Math.abs));
  const norm = Math.hypot(...n);
  if (!norm) return -1;
  const guard = 0.00001 * norm * extent;
  const states = [];
  for (const sign of [-1, 1]) {
    if (Math.max(...h.map((v) => sign * v)) < -guard) continue;
    if (Math.min(...z.map((v) => sign * v)) < -guard) {
      states.push(0);
      continue;
    }
    let certain = Math.min(...z.map((v) => sign * v)) > guard && Math.min(...h.map((v) => sign * v)) > guard;
    let excluded = false;
    for (let i = 0; i < 4; i++) {
      const a = vertices[i],
        e = sub(vertices[(i + 1) % 4], a);
      const length = Math.hypot(...e);
      const reach = Math.max(1, ...points.map((p) => Math.hypot(...sub(a, p))));
      const err = 0.00002 * length * reach * extent;
      for (const q of source) {
        // det(a-p,e,q-p) is affine in p. Its extrema lie at bounding
        // vertices. Keep the original normalized tolerance and float guard.
        const sides = points.map((p) => sign * dot(cross(sub(a, p), e), sub(q, p)));
        if (Math.max(...sides) < -err) excluded = true;
        if (Math.min(...sides) <= err) certain = false;
      }
    }
    states.push(excluded ? 0 : certain ? 1 : -1);
  }
  return states.length && states.every((v) => v === states[0]) ? states[0] : -1;
}
export function compileSheetCovers(shapes, layout, bank, put, data, header) {
  if (!layout.covers.length) return;
  const base = data.length / 4;
  data[4 * header + 2] = base;
  const stats = { absent: 0, covered: 0, unresolved: 0 };
  const rows = shapes.map(() => put(0, 0, 0, 0));
  for (const s of shapes) {
    const margin = 0.0001 * Math.max(1, ...s.lo.map(Math.abs), ...s.hi.map(Math.abs)) + Math.max(0, -s.r);
    const lo = s.lo.map((v) => Math.fround(v - margin)),
      hi = s.hi.map((v) => Math.fround(v + margin));
    const points = Array.from({ length: 8 }, (_, i) => lo.map((x, k) => ((i >> k) & 1 ? hi[k] : x)));
    const bounds = put(...lo, 0);
    put(...hi, 0);
    data[4 * rows[s.i]] = bounds;
    data[4 * rows[s.i] + 1] = data.length / 4;
    const values = [];
    for (let j = 0; j < layout.paths; j++) {
      const [lamp, mirror, gate] = bank.subarray(4 * (layout.base + j));
      const light = shapes[lamp],
        u = sub(light.v[1], light.v[0]).map((x) => 0.5 * Math.fround(x)),
        v = sub(light.v[3], light.v[0]).map((x) => 0.5 * Math.fround(x));
      const corners = [
        [-1, -1],
        [-1, 1],
        [1, -1],
        [1, 1],
      ].map(([a, b]) => light.c.map((c, k) => c + a * u[k] + b * v[k]));
      for (const c of layout.covers) {
        const state = mirror >= 0 || gate > 0 ? -1 : constantCoverage(c.vertices, corners, points);
        values.push(state);
        if (mirror < 0 && gate <= 0) stats[state < 0 ? 'unresolved' : state ? 'covered' : 'absent']++;
      }
    }
    for (let i = 0; i < values.length; i += 4)
      put(...Array.from({ length: 4 }, (_, j) => values[i + j] ?? -1));
  }
  return stats;
}
export function sheetCoverShader(source, layout, header) {
  for (const [j, c] of layout.covers.entries()) {
    source = source.replace(
      c.statement,
      `if (settledSheetCover(l,p,owner,zonePath,${j},${c.args})){return 0.;}`,
    );
  }
  return (
    source +
    `
    fn settledSheetCover(l:Light,p:vec3f,owner:i32,path:i32,idx:i32,a:vec3f,b:vec3f,c:vec3f,d:vec3f)->bool{
      if(owner>=0 && path>=0){
        let h=vec2i(zones[i32(zones[${header}].z)+owner].xy);
        if(all(p>=zones[h.x].xyz) && all(p<=zones[h.x+1].xyz)){
          let k=path*${layout.covers.length}+idx;let state=zones[h.y+k/4][k%4];
          if(state>=0.){return state>0.;}
        }
      }
      return sheetCovers(l,p,a,b,c,d);
    }`
  );
}
