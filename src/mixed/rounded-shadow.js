// A convex support polyhedron for finite-area shadow integration. Its face
// planes touch the exact rounded body. All ordinary rays use the true fillet.
import { add, at, cross, dot, frame, scale, sub, unit } from './geometry.js';
import { square, split } from '../aperture-partition.js';

function hull(planes, templates) {
  const verts = [],
    faces = [],
    edges = new Map();
  for (let i = 0; i < planes.length; i++)
    for (let j = 0; j < i; j++)
      for (let k = 0; k < j; k++) {
        const [a, b, c] = [planes[i], planes[j], planes[k]];
        const bc = cross(b.n, c.n),
          det = dot(a.n, bc);
        if (Math.abs(det) < 1e-9) continue;
        const p = scale(
          add(add(scale(bc, a.h), scale(cross(c.n, a.n), b.h)), scale(cross(a.n, b.n), c.h)),
          1 / det,
        );
        if (
          planes.some((f) => dot(f.n, p) - f.h > 1e-9) ||
          verts.some((q) => Math.hypot(...sub(p, q)) < 1e-8)
        )
          continue;
        verts.push(p);
      }
  if (verts.length < 4) return null;
  for (const { n, h } of planes) {
    const ids = verts
      .map((p, i) => [i, p])
      .filter(([, p]) => Math.abs(dot(n, p) - h) < 2e-9)
      .map(([i]) => i);
    if (ids.length < 3) continue;
    const c = scale(ids.map((i) => verts[i]).reduce(add), 1 / ids.length),
      [u, v] = frame(n);
    const angle = (i) => Math.atan2(dot(v, sub(verts[i], c)), dot(u, sub(verts[i], c)));
    ids.sort((a, b) => angle(a) - angle(b));
    const fi = faces.length;
    faces.push({ n, h });
    for (let i = 0; i < ids.length; i++) {
      const a = ids[i],
        b = ids[(i + 1) % ids.length],
        key = Math.min(a, b) + ',' + Math.max(a, b);
      if (edges.has(key)) edges.get(key).right = fi;
      else edges.set(key, { a: verts[a], b: verts[b], left: fi, right: -1 });
    }
  }
  if ([...edges.values()].some((e) => e.right < 0)) throw Error('Open rounded shadow hull.');
  const bounds = [0, 1, 2].map((k) => [
    Math.min(...verts.map((v) => v[k])),
    Math.max(...verts.map((v) => v[k])),
  ]);
  const ordered = [...edges.values()];
  const adjacency = ordered.map(e => e.left + ',' + e.right).join('/');
  if (!templates.has(adjacency)) templates.set(adjacency, new Map());
  return { verts, faces, edges: ordered, bounds, silhouettes: templates.get(adjacency) };
}
export const roundedShadowKey=(s,radius)=>JSON.stringify([s.center,s.axes,s.halfSize,radius]);
export function roundedShadows(s, mirrors, templates = new Map()) {
  const planes = [];
  for (let x = -1; x <= 1; x++)
    for (let y = -1; y <= 1; y++)
      for (let z = -1; z <= 1; z++) {
        if (!x && !y && !z) continue;
        const local = unit([x, y, z]),
          n = s.axes.reduce((a, b, i) => at(a, b, local[i]), [0, 0, 0]);
        const h =
          dot(n, s.center) +
          s.fillet +
          local.reduce((a, b, i) => a + Math.abs(b) * (s.halfSize[i] - s.fillet), 0);
        planes.push({ n, h });
      }
  const full = hull(planes, templates),
    folds = {};
  for (const m of mirrors) {
    folds[m.index] = [-1, 1].map((sign) => {
      const n = scale(m.n, -sign),
        h = dot(n, m.center);
      if (full.verts.every((p) => dot(n, p) <= h + 1e-12)) return full;
      if (full.verts.every((p) => dot(n, p) >= h - 1e-12)) return null;
      return hull([...planes, { n, h }], templates);
    });
  }
  return { full, folds };
}
// At a fixed source the cut of each body face against its finite extent
// is immutable. The receiver only chooses which of those faces it sees.
const sourceFaces=new WeakMap();
function registeredFaces(hull,light){
  let bySource=sourceFaces.get(hull);
  if(!bySource){bySource=new WeakMap();sourceFaces.set(hull,bySource);}
  let rows=bySource.get(light);
  if(!rows){
    rows=hull.faces.map(({n,h})=>{
      const normal=scale(n,-1),a=dot(normal,light.axisU),b=dot(normal,light.axisV),c=dot(normal,light.center)+h;
      return {n,depth:h+1e-12,a,b,c,full:c-Math.abs(a)-Math.abs(b)>=0,empty:c+Math.abs(a)+Math.abs(b)<0};
    });
    bySource.set(light,rows);
  }
  return rows;
}
// Parallel convex bodies often share their complete ordered set of face
// normals. At one receiver those normals have identical projections even
// when the supporting plane offsets and finite light masks differ.
const normalFamilies=new WeakMap(),familyByHull=new WeakMap();
function faceProjections(hull,eye){
  let family=familyByHull.get(hull);
  if(!family){
    const topology=hull.silhouettes??=new Map();
    let all=normalFamilies.get(topology);if(!all){all=new Map();normalFamilies.set(topology,all);}
    const key=hull.faces.map(f=>f.n.join(',')).join('/');
    if(!all.has(key))all.set(key,{normals:hull.faces.map(f=>f.n),values:new Float64Array(hull.faces.length)});
    family=all.get(key);familyByHull.set(hull,family);
  }
  if(family.x!==eye[0] || family.y!==eye[1] || family.z!==eye[2]){
    for(let i=0;i<family.normals.length;i++)family.values[i]=dot(family.normals[i],eye);
    family.x=eye[0];family.y=eye[1];family.z=eye[2];
  }
  return family.values;
}
// The shadow volume is bounded by the eye-facing planes and the extruded
// silhouette edges. Intersect their half-spaces with the finite source.
export function roundedMask(hull, eye, light, base = square) {
  if (!hull) return null;
  // Enclose the pencil to a small emitter inside a widened ray slab.
  const delta = sub(light.center, eye),
    dist2 = dot(delta, delta);
  const radius = light.size ?? light.axisLengthSum ?? Math.hypot(...light.axisU) + Math.hypot(...light.axisV);
  if (radius * radius < 0.04 * dist2) {
    const far = Math.sqrt(
      hull.bounds.reduce((a, [lo, hi], k) => a + Math.max((lo - eye[k]) ** 2, (hi - eye[k]) ** 2), 0),
    );
    const width = (far * radius) / (Math.sqrt(dist2) - radius) + 1e-9;
    let lo = 0,
      hi = 1 + radius / Math.sqrt(dist2);
    for (let k = 0; k < 3; k++) {
      const a = hull.bounds[k][0] - width - eye[k],
        b = hull.bounds[k][1] + width - eye[k];
      if (delta[k] === 0) {
        if (a > 0 || b < 0) return null;
        continue;
      }
      const u = a / delta[k],
        v = b / delta[k];
      lo = Math.max(lo, Math.min(u, v));
      hi = Math.min(hi, Math.max(u, v));
      if (lo > hi) return null;
    }
  }
  let poly = base,
    flags = 0;
  const faces=registeredFaces(hull,light),heights=faceProjections(hull,eye);
  for(let i=0;i<faces.length;i++){
    const f=faces[i];if(heights[i]<=f.depth)continue;
    flags|=1<<i;
    if(f.empty)return null;
    if(!f.full){
      poly=split(poly,f.a,f.b,f.c,1e-12*(Math.abs(f.a)+Math.abs(f.b)+Math.abs(f.c)),false)[0];
      if(poly.length<3)return null;
    }
  }
  // The ordered silhouette edge indices depend only on face sidedness and
  // adjacency. Recompute the world cone and every optical weight per body.
  const cache = hull.silhouettes ??= new Map();
  let silhouette = cache.get(flags);
  if (!silhouette) {
    silhouette = [];
    hull.edges.forEach((e, i) => {
      const sign = ((flags >>> e.right) & 1) - ((flags >>> e.left) & 1);
      if (sign) silhouette.push(sign * (i + 1));
    });
    if (cache.size < 256) cache.set(flags, silhouette);
  }
  for (const index of silhouette) {
    const e = hull.edges[Math.abs(index) - 1];
    const ax=e.a[0]-eye[0],ay=e.a[1]-eye[1],az=e.a[2]-eye[2];
    const bx=e.b[0]-eye[0],by=e.b[1]-eye[1],bz=e.b[2]-eye[2];
    const sign=Math.sign(index),x=sign*(ay*bz-az*by),y=sign*(az*bx-ax*bz),z=sign*(ax*by-ay*bx);
    const u=light.axisU,v=light.axisV,q=light.center;
    const a=x*u[0]+y*u[1]+z*u[2],b=x*v[0]+y*v[1]+z*v[2];
    const c=(x*q[0]+y*q[1]+z*q[2])-(x*eye[0]+y*eye[1]+z*eye[2]);
    if(c-Math.abs(a)-Math.abs(b)>=0)continue;
    if(c+Math.abs(a)+Math.abs(b)<0)return null;
    poly=split(poly,a,b,c,1e-12*(Math.abs(a)+Math.abs(b)+Math.abs(c)),false)[0];
    if(poly.length<3)return null;
  }
  return poly;
}
