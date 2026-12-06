import {physicalApertureShapes,prepareRoundAperture,roundProgramAt,roundFraction} from './round-aperture.js';
import { paneTransmission } from '../optical-operations.js';
export { paneTransmission };
// The finite source subtends a spherical polygon. An ideal planar reflector
// unfolds it into a virtual polygon, gated by the physical reflector edges.
import {
  square,
  split,
  projectedFootprint,
  partitionReceiver,
} from '../aperture-partition.js';
import { glazedEnclosures, exteriorDomains, enclosedReflector, enclosedPoint } from './glazed-enclosures.js';
import {registrationCell} from './registration-cells.js';
import { roundedMask } from './rounded-shadow.js';
import {
  add,
  at,
  cross,
  dot,
  face,
  frame,
  mediumLength,
  reflectPoint,
  scale,
  span,
  sub,
  unit,
} from './geometry.js';
function cone(f, p) {
  const offset = dot(f.n, sub(f.center, p));
  if (Math.abs(offset) < 1e-11) return null;
  const sign = Math.sign(offset);
  return [
    { normal: scale(f.n, sign), origin: f.center },
    ...f.vertices.map((a, i) => ({
      normal: scale(cross(sub(a, p), sub(f.vertices[(i + 1) % f.vertices.length], p)), sign),
      origin: p,
    })),
  ];
}
const circle = Array.from({ length: 24 }, (_, i) => {
  const a = (i * Math.PI) / 12;
  return [Math.cos(a), Math.sin(a)];
});
function outline(ball, p) {
  const delta = sub(ball.center, p),
    r = ball.radius,
    d2 = dot(delta, delta);
  if (d2 <= r * r) return null;
  const n = unit(delta),
    [u, v] = frame(n),
    c = at(p, delta, 1 - (r * r) / d2);
  const h = r * Math.sqrt(1 - (r * r) / d2);
  const vertices = circle.map(([x, y]) => at(at(c, u, h * x), v, h * y));
  // The cone needs only face()'s center and normal. Keep both expressions
  // intact, including their rounding for a nearly edge-on silhouette.
  return {
    vertices,
    center: scale(vertices.reduce(add), 1 / vertices.length),
    n: unit(cross(sub(vertices[1], vertices[0]), sub(vertices[2], vertices[1]))),
  };
}
function source(f) {
  const axisU = scale(sub(f.vertices[1], f.vertices[0]), 0.5);
  const axisV = scale(sub(f.vertices[3], f.vertices[0]), 0.5);
  return {
    center: f.center,
    axisU, axisV,
    axisLengthSum: Math.hypot(...axisU) + Math.hypot(...axisV),
    n: f.n,
    le: f.le,
  };
}
function reflectedFace(f, m) {
  if (f.fillet) return { ...f, unfold: m };
  if (f.radius) return { ...f, center: reflectPoint(f.center, m) };
  return face(f.vertices.map((p) => reflectPoint(p, m)).reverse(), f.m, { le: f.le, index: f.index });
}
// Two disjoint faces in the plane of a window cannot block a ray through one
// another. Classify this once in authored precision. Re-clipping their shared
// edges on the GPU otherwise creates narrow polygons with spurious boundaries.
export function disjointOnSheet(a, b) {
  if (!b.vertices) return false;
  const magnitude = Math.max(1, ...a.vertices.flat().map(Math.abs), ...b.vertices.flat().map(Math.abs));
  const roundoff = 16 * Number.EPSILON * magnitude;
  if (b.vertices.some((q) => Math.abs(dot(a.n, sub(q, a.center))) > roundoff)) return false;
  const separates = (face, other) =>
    face.sides.some((normal, i) =>
      other.vertices.every((q) => dot(normal, sub(q, face.vertices[i])) <= roundoff),
    );
  return separates(a, b) || separates(b, a);
}

const roundedGates=new WeakMap(),roundedScenes=new WeakMap();
export function hasRoundedGate(g){
  return roundedScenes.get(g)?.admitted??false;
}
function bindRoundedGate(g,path,lamp,shapes){
  if(!shapes || !g.shapes.some(s=>s.fillet))return;
  const key=lamp.index+'/'+path.pane.index,cache=roundedScenes.get(g);
  if(cache.fields.has(key)){
    roundedGates.set(path.blockers,{g,field:cache.fields.get(key),source:path.source,gate:path.pane});return;
  }
  const field=new Map(),source=shapes[lamp.index],gate=shapes[path.pane.index];
  for(const s of shapes)if(!s.r && s.kind===0){
    for(const sign of [1,-1]){
      const response=prepareRoundAperture(s,scale(s.n,sign),source,gate,shapes);
      if(response)field.set((s.i+1)*sign,response);
    }
  }
  if(field.size)cache.admitted=true;
  cache.fields.set(key,field);roundedGates.set(path.blockers,{g,field,source:path.source,gate:path.pane});
}
export function apertures(g) {
  const paths = [], boxes=glazedEnclosures(g);
  if(!roundedScenes.has(g) && g.panes?.length && g.shapes.some(s=>s.fillet))roundedScenes.set(g,{shapes:physicalApertureShapes(g),fields:new Map()});
  const rounded=roundedScenes.get(g)?.shapes;
  for (const lamp of g.lamps) {
    const physicalSource = source(lamp);
    const blockers=g.shapes.filter(f=>f!==lamp),enclosures=exteriorDomains(boxes,lamp);
    paths.push({source:physicalSource,owner:lamp.index,blockers,
      ...(enclosures.length?{enclosures,enclosureBlockers:blockers}:{})});
    for (const pane of g.panes ?? []){
      const path={
        source: physicalSource,
        owner: lamp.index,
        pane,
        blockers: g.shapes.filter((f) => f !== lamp && f !== pane && !disjointOnSheet(pane, f)),
      };
      bindRoundedGate(g,path,lamp,rounded);paths.push(path);
    }
    for (const mirror of g.mirrors) {
      if (dot(mirror.n, sub(lamp.center, mirror.center)) === 0) continue;
      const virtual = reflectedFace(lamp, mirror);
      const back = g.shapes.filter((f) => f !== lamp && f !== mirror).map((f) => reflectedFace(f, mirror));
      paths.push({
        source: source(virtual),
        owner: lamp.index,
        mirror,
        back,
        ...(enclosedReflector(enclosures, mirror) ? { sealedReflection: back } : {}),
        blockers: g.shapes.filter((f) => f !== mirror),
      });
    }
  }
  return paths;
}
// All reflected blockers on this leg see the same unfolded source. Keep
// its exact transformed axes once for the lifetime of the source and mirror.
const foldedLights=new WeakMap();
function unfoldedLight(s,m){
  let mirrors=foldedLights.get(s);
  if(!mirrors){mirrors=new WeakMap();foldedLights.set(s,mirrors);}
  if(!mirrors.has(m)){
    const refl=v=>at(v,m.n,-2*dot(v,m.n));
    mirrors.set(m,{center:reflectPoint(s.center,m),axisU:refl(s.axisU),axisV:refl(s.axisV)});
  }
  return mirrors.get(m);
}
function mask(f, p, s, plane, cones) {
  if (f.fillet) {
    const m = f.unfold,
      sign = plane && (m ? -plane.sign : plane.sign);
    const hull = plane ? f.shadow.folds[plane.mirror.index][Number(sign > 0)] : f.shadow.full;
    if (!hull) return null;
    if (!m) return roundedMask(hull, p, s);
    return roundedMask(hull,reflectPoint(p,m),unfoldedLight(s,m));
  }
  if (f.radius && (!plane || plane.sign * dot(plane.mirror.n, sub(p, plane.mirror.center)) >= 0)) {
    const inward = sub(f.center, p),
      distance = Math.hypot(...inward),
      tolerance = 2e-14 * Math.max(1, f.radius);
    if (distance - f.radius < -tolerance) return square;
    if (Math.abs(distance - f.radius) <= tolerance) {
      // At contact the inward hemisphere still crosses the dielectric. Its
      // direct aperture is the intersection with the sphere's tangent plane.
      const uv = split(
        square,
        dot(inward, s.axisU),
        dot(inward, s.axisV),
        dot(inward, sub(s.center, p)),
        0,
        false,
      )[0];
      return uv.length >= 3 ? uv : null;
    }
  }
  if (cones?.has(f)) {
    const geometry = cones.get(f);
    return geometry && projectedFootprint(s, geometry);
  }
  const poly = f.radius ? outline(f, p) : f;
  if (!poly) return null;
  const planes = cone(poly, p);
  cones?.set(f, planes);
  if (!planes) return null;
  // Clip the blocker itself at the fold before projecting the corresponding half-shadow.
  if (plane) {
    const { mirror, sign } = plane;
    const dist = (q) => sign * dot(mirror.n, sub(q, mirror.center));
    const vertices = poly.vertices,
      clipped = [];
    for (let i = 0; i < vertices.length; i++) {
      const a = vertices[i],
        b = vertices[(i + 1) % vertices.length],
        da = dist(a),
        db = dist(b);
      if (da >= 0) clipped.push(a);
      if (da * db < 0) clipped.push(at(a, sub(b, a), da / (da - db)));
    }
    if (clipped.length < 3) return null;
    if (clipped.length !== vertices.length || vertices.some((q) => dist(q) < 0)) {
      const o = cone({ ...poly, vertices: clipped }, p);
      return o && projectedFootprint(s, o);
    }
  }
  return projectedFootprint(s, planes);
}
const registrationBounds=new WeakMap();
function sourcePencil(source,eye,aperture){
  const delta=sub(source.center,eye);
  const corners=aperture.map(([u,v])=>at(at(delta,source.axisU,u),source.axisV,v));
  const inner=scale(corners.reduce(add),1/corners.length),planes=[];
  function plane(normal,origin){
    const length=Math.hypot(...normal);
    if(length<1e-10)return;
    const n=scale(normal,1/length),h=dot(n,origin);
    planes.push([n[0],n[1],n[2],h-1e-8*(1+Math.hypot(...origin)+source.axisLengthSum)]);
  }
  plane(source.n,source.center);
  for(let i=0;i<corners.length;i++){
    let n=cross(corners[i],corners[(i+1)%corners.length]);
    if(dot(n,inner)<0)n=scale(n,-1);
    plane(n,eye);
  }
  return planes;
}
function outsidePencil(body,planes){
  let box=registrationBounds.get(body);
  if(!box){
    if(body.fillet)box=body.shadow.full.bounds;
    else if(body.radius)box=body.center.map(c=>[c-body.radius,c+body.radius]);
    else box=[0,1,2].map(k=>[Math.min(...body.vertices.map(p=>p[k])),Math.max(...body.vertices.map(p=>p[k]))]);
    registrationBounds.set(body,box);
  }
  for(const [x,y,z,h] of planes)
    if(x*box[0][Number(x>0)]+y*box[1][Number(y>0)]+z*box[2][Number(z>0)]<h)return true;
  return false;
}
// The retained drive records which paths reached the mask partition. A new
// body can affect one of those paths only if the same compiler would include
// its projected footprint. Strictly empty masks certify unchanged operands.
export function changedMaskMayReach(path,receiver,p,n,lobe,body) {
  if(body===receiver)return false;
  const s=path.source,m=path.mirror;
  const side=m && Math.sign(dot(m.n,sub(p,m.center)));
  const cell=path.pane && !m && registrationCell(path,receiver,p,n);
  if(cell && (cell.dark || !cell.candidates.includes(body)))return false;
  let aperture=m?mask(m,p,s):path.pane?mask(path.pane,p,s):square;
  if(!aperture)return false;
  const delta=sub(s.center,p);
  aperture=split(aperture,dot(n,s.axisU),dot(n,s.axisV),dot(n,delta),0,false)[0];
  if(lobe)aperture=split(aperture,lobe.map(s.axisU)[2],lobe.map(s.axisV)[2],lobe.map(delta)[2],0,false)[0];
  if(aperture.length<3)return false;
  // All later lit polygons lie inside this aperture. A strict separating
  // edge excludes a change even when the new mask meets the source square.
  function separates(a,b){
    return a.some((p,i)=>{
      const q=a[(i+1)%a.length],x=p[1]-q[1],y=q[0]-p[0],h=x*p[0]+y*p[1];
      return b.every(v=>x*v[0]+y*v[1]<h-1e-10*(1+Math.abs(x)+Math.abs(y)));
    });
  }
  const meets=uv=>uv && !separates(uv,aperture) && !separates(aperture,uv);
  if(m){
    const back=path.back.find(f=>f.index===body.index);
    return !!(meets(mask(body,p,s,{mirror:m,sign:side})) || (back && meets(mask(back,p,s,{mirror:m,sign:-side}))));
  }
  if(path.pane && outsidePencil(body,sourcePencil(s,p,aperture)))return false;
  return !!meets(mask(body,p,s));
}
let sourceIntegral;
export function installSourceIntegral(integrate){sourceIntegral=integrate;}
function cellIntegral(cells,s,delta,n,lobe){
  let fraction = 0;
  const corners=cells.length>2?new Map():null;
  function direction(point) {
    const previous=corners?.get(point);
    if(previous)return previous;
    const [u,v]=point;
    let x=delta[0]+s.axisU[0]*u+s.axisV[0]*v;
    let y=delta[1]+s.axisU[1]*u+s.axisV[1]*v;
    let z=delta[2]+s.axisU[2]*u+s.axisV[2]*v;
    if(lobe)[x,y,z]=lobe.map([x,y,z]);
    const length=Math.sqrt(x*x+y*y+z*z);
    const d=[x/length,y/length,z/length];
    corners?.set(point,d);return d;
  }
  for (const cell of cells) {
    if (!cell.lit) continue;
    const dirs = cell.uv.map(direction);
    if (!n) {
      let omega = 0;
      for (let i = 1; i + 1 < dirs.length; i++) {
        const a = dirs[0],
          b = dirs[i],
          c = dirs[i + 1];
        omega += 2 * Math.atan2(dot(a, cross(b, c)), 1 + dot(a, b) + dot(b, c) + dot(c, a));
      }
      fraction += Math.abs(omega) / (4 * Math.PI);
      continue;
    }
    let area = 0;
    for (let i = 0; i < dirs.length; i++) {
      const a = dirs[i],
        b = dirs[(i + 1) % dirs.length],
        axis = cross(a, b),
        l = Math.sqrt(dot(axis, axis));
      if (l) area += ((lobe ? axis[2] : dot(n, axis)) * Math.atan2(l, dot(a, b))) / l;
    }
    fraction += (Math.abs(area) * (lobe?.magnitude ?? 1)) / (2 * Math.PI);
  }
  return fraction;
}
export function apertureValue(g, paths, p, n, owner, lobe, ignoreRegion, witness) {
  let value = [0, 0, 0];
  // A cone depends on this exact receiver and blocker. Its intersection with
  // the source square is shared only by branches of the same physical lamp.
  const cones = paths.length > 1 && g.lamps?.length > 1 ? new Map() : null;
  let previousSource, footprints;
  function directMask(f, s) {
    if (footprints?.has(f)) return footprints.get(f);
    const polygon = mask(f, p, s, null, cones);
    footprints?.set(f, polygon);
    return polygon;
  }
  let index=-1;
  pathLoop: for (const path of paths) {
    index++;let masked=0;
    const s = path.source,
      delta = sub(s.center, p),
      cos = n ? dot(n, delta) : 0;
    if (dot(s.n, delta) >= 0 || (n && cos + Math.abs(dot(n, s.axisU)) + Math.abs(dot(n, s.axisV)) <= 0))
      continue;
    if(path.enclosures && path.enclosureBlockers===path.blockers && path.enclosures.some(b=>enclosedPoint(b,p,n,g.shapes[owner])))continue;
    if (path.sealedReflection && path.sealedReflection === path.back) continue;
    const m = path.mirror,
      side = m && Math.sign(dot(m.n, sub(p, m.center)));
    if (m && (m.index === owner || side * dot(m.n, sub(s.center, m.center)) >= 0)) continue;
    if (!m && s !== previousSource) {
      previousSource = s;
      footprints = paths.length > 1 && g.panes?.length ? new Map() : null;
    }
    let fraction;
    const bound=n && !lobe && !m && !ignoreRegion && path.pane && roundedGates.get(path.blockers);
    const body=bound && g.shapes[owner];
    const physical=body?.vertices && bound.g===g && bound.gate===path.pane && bound.source.center===s.center &&
      bound.source.axisU===s.axisU && bound.source.axisV===s.axisV &&
      Math.abs(Math.abs(dot(n,body.n))-1)<1e-12 &&
      roundProgramAt(bound.field.get((owner+1)*Math.sign(dot(n,body.n))),p);
    if(physical){
      // A named material hit can arrive from the float32 packed plane.
      // Evaluate its chart on the actual authored carrier, including for
      // the next bounce. Chart membership already checks the finite face.
      const q=at(p,body.n,-dot(body.n,sub(p,body.center)));
      fraction=roundFraction(physical,q);
      if(witness)for(const f of path.blockers)masked|=witness.blocker(f.index);
    }else{
      let aperture = m ? mask(m, p, s) : path.pane ? directMask(path.pane, s) : square;
      if (!aperture) continue;
      if (n) aperture = split(aperture, dot(n, s.axisU), dot(n, s.axisV), cos, 0, false)[0];
      if (aperture.length < 3) continue;
      if (lobe) {
        aperture = split(aperture, lobe.map(s.axisU)[2], lobe.map(s.axisV)[2], lobe.map(delta)[2], 0, false)[0];
        if (aperture.length < 3) continue;
      }
      const masks = [],mutable=witness?[]:null;
      // A shared convex pencil encloses every surviving finite-source
      // segment. Bodies strictly beyond a supporting plane have an empty
      // intersection with every lit cell, including cells created by later
      // masks. The remaining masks keep the packet's order and arithmetic.
      const cell=registrationCell(path,g.shapes[owner],p,n,ignoreRegion);
      if(cell?.dark)continue;
      const pencil=!m && path.pane?sourcePencil(s,p,aperture):null;
      for (const f of cell?.candidates??path.blockers) {
        if ((f.index === owner && !f.radius) || (ignoreRegion && f.region === ignoreRegion)) continue;
        if(pencil && outsidePencil(f,pencil))continue;
        const uv = m ? mask(f, p, s, { mirror: m, sign: side }) : directMask(f, s);
        if (uv === square) {witness?.hard(f.index);continue pathLoop;}
        if (uv) {masks.push(uv);if(witness)mutable.push(witness.blocker(f.index));}
      }
      if (m)
        for (const f of path.back) {
          const uv = mask(f, p, s, { mirror: m, sign: -side });
          if (uv === square) {witness?.hard(f.index);continue pathLoop;}
          if (uv) {masks.push(uv);if(witness)mutable.push(witness.blocker(f.index));}
        }
      const integrated=!lobe && sourceIntegral?sourceIntegral(s,delta,n,aperture,masks,mutable):null;
      if(integrated){
        fraction=integrated.fraction;masked=integrated.masked;
      }else{
        const cells=masks.length
          ? partitionReceiver(masks,[{lit:true,uv:aperture}],true,mutable?i=>{masked|=mutable[i];}:undefined)
          : [{lit:true,uv:aperture}];
        fraction=cellIntegral(cells,s,delta,n,lobe);
      }
    }
    witness?.exposed(index,masked);
    if (fraction === 0) continue;
    // Chord to the aperture centroid approximates attenuation across its finite extent.
    const len = Math.sqrt(dot(delta, delta)),
      dir = scale(delta, 1 / len),
      ext = [0, 0, 0];
    const segments = [[p, dir, len]];
    if (m) {
      const t = dot(sub(m.center, p), m.n) / dot(dir, m.n),
        hit = at(p, dir, t);
      segments[0][2] = t;
      segments.push([hit, at(dir, m.n, -2 * dot(dir, m.n)), len - t]);
    }
    for (const r of g.regions)
      for (const [start, d, length] of segments) {
        const v = span(r, start, d, length);
        if (v) {
          const chord = r.displacedBy ? mediumLength(r, start, d, v) : v[1] - v[0];
          for (let k = 0; k < 3; k++) ext[k] += chord * r.sigma[k];
        }
      }
    const pane = path.pane;
    const T = pane ? paneTransmission(dot(dir, pane.n), pane.m.ior) : 1;
    for (let k = 0; k < 3; k++)
      value[k] +=
        (pane ? T * pane.m.transmittance[k] : 1) *
        fraction *
        s.le[k] *
        (m ? m.m.reflectance[k] : 1) *
        Math.exp(-ext[k]);
  }
  return value;
}
