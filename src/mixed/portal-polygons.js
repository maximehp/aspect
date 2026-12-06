import {storeContourCorners,contourCornerShader} from './contour-corners.js';
import {sheetOverlapExpressions,sheetOverlapShader} from './sheet-overlap-expressions.js';
import {compileShadowInteriors,shadowInteriorShader} from './shadow-interiors.js';
import {compileSections,storeSections,sectionShader} from './silhouette-sections.js';
import {hullVariants,storeHullVariants} from './hull-variants.js';
import {contourProgram,contourShader} from './convex-contours.js';
import {receiverOverlapTable,overlapSectionShader} from './receiver-overlaps.js';
import {affineSupport,constantSupport,rectangleSupports,supportedClip,portalSupports,receiverEvent} from './silhouette-support.js';
// A planar pane parallel to a rectangular emitter projects to a rectangle in
// emitter coordinates. Compile the ordered silhouette cuts over receiver boxes.
// The GPU checks the four input vertex enclosures once for the whole aperture.
// This admits the control's actual rounded vertices and cyclic ordering.
const dot = (a, b) => a.reduce((s, x, k) => s + x * b[k], 0);
const sub = (a, b) => a.map((x, k) => x - b[k]);
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const prod = (a, b) => {
  const terms = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]];
  return [Math.min(...terms), Math.max(...terms)];
};
const signed = (a, sign) => (sign > 0 ? a : [-a[1], -a[0]]);
function corners(lo, hi) {
  return Array.from({ length: 8 }, (_, i) => lo.map((v, k) => ((i >> k) & 1 ? hi[k] : v)));
}
function coordinateAxis(axis) {
  const nz = axis.flatMap((x, i) => (x !== 0 ? [i] : []));
  return nz.length === 1 ? nz[0] : -1;
}
export function portalCornerBounds(points, gate, lamp, axes) {
  const { u, v, w, du, dv } = axes;
  const vertices = [];
  for (const [su, sv] of [
    [-1, -1],
    [1, -1],
    [1, 1],
    [-1, 1],
  ]) {
    const gu = su * du < 0 ? gate.lo[u] : gate.hi[u];
    const gv = sv * dv < 0 ? gate.lo[v] : gate.hi[v];
    const q = points.map((p) => {
      const t = (lamp.c[w] - p[w]) / (gate.c[w] - p[w]);
      if (!(t > 1) || t > 1e6) return null;
      return [(p[u] + (gu - p[u]) * t - lamp.c[u]) / du, (p[v] + (gv - p[v]) * t - lamp.c[v]) / dv];
    });
    if (q.some((p) => !p)) return null;
    vertices.push(
      [0, 1].map((k) => {
        const values = q.map((p) => Math.max(-1, Math.min(1, p[k])));
        // The shader tests these same float32 endpoints before using the proof.
        return [Math.fround(Math.min(...values) - 0.00005), Math.fround(Math.max(...values) + 0.00005)];
      }),
    );
  }
  return vertices[0][0][1] < vertices[1][0][0] && vertices[0][1][1] < vertices[3][1][0] ? vertices : null;
}
function facePlane(f, lamp, axes) {
  return [-f[axes.u] * axes.du, -f[axes.v] * axes.dv, f[3] - dot(f.slice(0, 3), lamp.c)].map((x) => [x, x]);
}
function edgePlane(edge, sign, points, lamp, axes, support=false) {
  // Each projected line coefficient is affine in the receiver, including
  // dot(cross(a-p,b-p),lamp-p). Bound rounding in the original two differences,
  // cross and dot, even for almost collinear endpoints.
  const ranges = [
    [Infinity, -Infinity],
    [Infinity, -Infinity],
    [Infinity, -Infinity],
  ];
  const lines=support?[]:null;
  const aMax = [0, 0, 0],
    bMax = [0, 0, 0],
    deltaMax = [0, 0, 0];
  for (const p of points) {
    const a = sub(edge.a, p),
      b = sub(edge.b, p),
      n = cross(a, b),
      delta = sub(lamp.c, p);
    const line = [n[axes.u] * axes.du, n[axes.v] * axes.dv, dot(n, delta)];
    if(lines)lines.push(line.map(v=>v*sign));
    for (let k = 0; k < 3; k++) {
      aMax[k] = Math.max(aMax[k], Math.abs(a[k]));
      bMax[k] = Math.max(bMax[k], Math.abs(b[k]));
      deltaMax[k] = Math.max(deltaMax[k], Math.abs(delta[k]));
      const t = sign * line[k];
      ranges[k][0] = Math.min(ranges[k][0], t);
      ranges[k][1] = Math.max(ranges[k][1], t);
    }
  }
  const magnitude = aMax.map(
    (_, k) => aMax[(k + 1) % 3] * bMax[(k + 2) % 3] + aMax[(k + 2) % 3] * bMax[(k + 1) % 3],
  );
  const error = [
    magnitude[axes.u] * Math.abs(axes.du),
    magnitude[axes.v] * Math.abs(axes.dv),
    dot(magnitude, deltaMax),
  ];
  const intervals=ranges.map(([a, b], k) => [a - 2e-6 * (1 + error[k]), b + 2e-6 * (1 + error[k])]);
  if(lines)intervals.support=affineSupport(lines,2e-6*(3.02+1.01*(error[0]+error[1])+error[2])+
    1e-6*(1+intervals.reduce((v,r)=>v+1.01*Math.max(...r.map(Math.abs)),0)));
  if(lines)intervals.support.world={a:edge.a,b:edge.b,sign,points,lamp,axes};
  return intervals;
}
// Keep the packet's face and silhouette order. The chart compiler may work on
// either side of a face plane, so the caller supplies the sidedness word.
export function contourPlanes(body, points, lamp, axes, flags) {
  const planes=[];
  for(const [i,f] of body.faces.entries()){
    if(!((flags>>>i)&1))continue;
    const line=facePlane(f,lamp,axes);
    const guard=2e-6*(1+lamp.c.reduce((s,x,k)=>s+Math.abs(f[k]*x),Math.abs(f[3])));
    line.support=constantSupport(line.map(r=>r[0]),guard+1e-6*(1+line.reduce((s,r)=>s+1.01*Math.abs(r[0]),0)));
    line[2]=[line[2][0]-guard,line[2][1]+guard];
    planes.push({line,face:body.faceStart+i,edge:0});
  }
  for(const e of body.edges){
    const sign=((flags>>>e.right)&1)-((flags>>>e.left)&1);
    if(sign)planes.push({line:edgePlane(e,sign,points,lamp,axes,true),edge:sign*(e.address+1),face:0});
  }
  return planes;
}
export function clipInstruction(vertices, line, tighten) {
  const distances = vertices.map((v) => {
    const [x,y]=v;
    const a = prod(x, line[0]),
      b = prod(y, line[1]),
      c = line[2];
    const mag = Math.max(...a.map(Math.abs)) + Math.max(...b.map(Math.abs)) + Math.max(...c.map(Math.abs));
    const err = 1e-6 * (1 + mag);
    const bounds=[a[0] + b[0] + c[0] - err, a[1] + b[1] + c[1] + err];
    return tighten?tighten(v,bounds):bounds;
  });
  if (distances.some(([lo, hi]) => lo <= 0 && hi >= 0)) return null;
  const inside = distances.map((d) => d[0] > 0);
  if (inside.every(Boolean)) return { vertices };
  if (inside.every((x) => !x)) return { vertices: [] };
  const next = [],
    starts = [];
  for (let i = 0; i < vertices.length; i++) {
    starts[i] = next.length;
    const j = (i + 1) % vertices.length;
    if (inside[i]) next.push(vertices[i]);
    if (inside[i] === inside[j]) continue;
    const da = signed(distances[i], inside[i] ? 1 : -1),
      db = signed(distances[j], inside[j] ? 1 : -1);
    const t = [Math.max(0, da[0] / (da[0] + db[1]) - 1e-6), Math.min(1, da[1] / (da[1] + db[0]) + 1e-6)];
    next.push(
      vertices[i].map(([a, b], k) => {
        const [c, d] = vertices[j][k];
        const low = Math.min(...t.map((w) => (1 - w) * a + w * c)) - 2e-6;
        const high = Math.max(...t.map((w) => (1 - w) * b + w * d)) + 2e-6;
        return [low, high];
      }),
    );
  }
  return { vertices: next, inside, starts };
}
// After a topology event the exact corner sequence can be unknown. Carry a
// convex outer bound through the remaining ordered terms. A plane which is
// positive throughout that polygon is an identity for every possible sequence.
function remainingTerms(body, points, input, lamp, axes, faceStart, edgeStart, faceFlags) {
  const x = [input[0][0][0], input[2][0][1]],
    y = [input[0][1][0], input[2][1][1]];
  let region = [
    [x[0], y[0]],
    [x[1], y[0]],
    [x[1], y[1]],
    [x[0], y[1]],
  ];
  const ops = [],
    flags = [];
  function active(range, condition) {
    if (!region.length) return false;
    const mid = range.map(([a, b]) => (a + b) / 2),
      rad = range.map(([a, b]) => (b - a) / 2);
    const uncertainty =
      rad[0] * Math.max(...x.map(Math.abs)) + rad[1] * Math.max(...y.map(Math.abs)) + rad[2];
    const scale = 1 + Math.abs(mid[0]) + Math.abs(mid[1]) + Math.abs(mid[2]);
    const guard = uncertainty + 0.00002 * scale;
    const z = region.map((q) => mid[0] * q[0] + mid[1] * q[1] + mid[2]);
    if (Math.min(...z) > guard) return false;
    if (!condition) {
      // Expand to allow for the control's float32 interpolation and for the
      // rounded vertices of later cuts. The division is only used at prepare.
      const next = [];
      for (let i = 0; i < z.length; i++) {
        const j = (i + 1) % z.length;
        const a = z[i] + guard,
          b = z[j] + guard;
        if (a >= 0) next.push(region[i]);
        if (a < 0 !== b < 0) {
          const t = a / (a - b);
          next.push(region[i].map((v, k) => v + t * (region[j][k] - v)));
        }
      }
      region = next;
    }
    return true;
  }
  for (const [i, f] of body.faces.entries()) {
    const h = points.map((p) => dot(f.slice(0, 3), p) - f[3]);
    const guard =
      2e-6 *
      (1 + Math.abs(f[3]) + Math.max(...points.map((p) => p.reduce((s, x, k) => s + Math.abs(x * f[k]), 0))));
    const flag = faceFlags?.[i] ?? (Math.max(...h) < 1e-7 - guard ? 0 : Math.min(...h) > 1e-7 + guard ? 1 : -1);
    flags.push(flag);
    if (flag === 0) continue;
    const line = facePlane(f, lamp, axes);
    const err = 2e-6 * (1 + lamp.c.reduce((s, x, k) => s + Math.abs(f[k] * x), Math.abs(f[3])));
    line[2][0] -= err;
    line[2][1] += err;
    if (active(line, flag < 0) && i >= faceStart) ops.push([0, body.faceStart + i, flag < 0 ? -1 : 1, 0]);
  }
  for (const [i, e] of body.edges.entries()) {
    const left = flags[e.left],
      right = flags[e.right];
    if (left >= 0 && left === right) continue;
    const uncertain = left < 0 || right < 0,
      signs =
        left < 0 && right < 0 ? [1, -1] : [uncertain ? (left === 0 || right === 1 ? 1 : -1) : right - left];
    let needed = false;
    for (const sign of signs) if (active(edgePlane(e, sign, points, lamp, axes), uncertain)) needed = true;
    if (needed && i >= edgeStart)
      ops.push([e.address + 1, uncertain ? 0 : signs[0], body.faceStart + e.left, body.faceStart + e.right]);
  }
  return region.length ? ops : null;
}
export const projectiveClip=(vertices,line)=>supportedClip(clipInstruction,vertices,line);
export function orderedHullExpression(body, points, input, lamp, axes, clipStep = clipInstruction, faceFlags, observe, sections=false) {
  const flags = [],
    ops = [];
  const supported=clipStep===projectiveClip;
  let vertices = supported?(input[0].support?input:rectangleSupports(input)):input,
    offsets = [0, 1, 2, 3];
  function step(line, edge, face, uncertain) {
    const clip = clipStep(vertices, line);
    if (!clip || vertices.length > 15){
      if(observe)for(const vertex of vertices)observe(vertex,line);
      return false;
    }
    if (uncertain && clip.vertices !== vertices) return false;
    if (clip.inside) {
      const masks = offsets.map((offset) =>
        clip.inside.reduce((m, _, i) => m + (Number(clip.inside[(offset + i) % vertices.length]) << i), 0),
      );
      ops.push([edge, face, ...masks]);
      offsets = offsets.map((offset) => clip.starts[offset] % clip.vertices.length);
    }
    vertices = clip.vertices;
    return true;
  }
  const rest = (face, edge) => {
    const tail = remainingTerms(body, points, input, lamp, axes, face, edge,faceFlags);
    if(!tail)return {ops:[],empty:true};
    if(!supported)return {ops,tail};
    const lineFor=term=>{
      if(term[0]>0){
        if(term[1]===0)return null;
        const edge=body.edges.find(e=>e.address===term[0]-1);
        return edgePlane(edge,term[1],points,lamp,axes,true);
      }
      if(term[2]<0)return null;
      const f=body.faces[term[1]-body.faceStart];
      const line=facePlane(f,lamp,axes);
      const error=2e-6*(1+lamp.c.reduce((s,x,k)=>s+Math.abs(f[k]*x),Math.abs(f[3])));
      line.support=constantSupport(line.map(x=>x[0]),error+1e-6*(1+line.reduce((s,r)=>s+1.01*Math.abs(r[0]),0)));
      line[2]=[line[2][0]-error,line[2][1]+error];
      return line;
    };
    const variants=hullVariants(vertices,offsets,tail,lineFor);
    const section=sections?compileSections(vertices,offsets,tail,lineFor):null;
    return {ops,tail,variants,section};
  };
  for (const [i, f] of body.faces.entries()) {
    const h = points.map((p) => dot(f.slice(0, 3), p) - f[3]);
    const guard =
      2e-6 *
      (1 + Math.abs(f[3]) + Math.max(...points.map((p) => p.reduce((s, x, k) => s + Math.abs(x * f[k]), 0))));
    if (faceFlags?.[i]===0 || (faceFlags?.[i]===undefined && Math.max(...h) < 1e-7 - guard)) {
      flags.push(0);
      continue;
    }
    const uncertain = faceFlags?.[i]!==1 && Math.min(...h) <= 1e-7 + guard;
    flags.push(uncertain ? -1 : 1);
    const line = facePlane(f, lamp, axes);
    const guardC = 2e-6 * (1 + lamp.c.reduce((s, x, k) => s + Math.abs(f[k] * x), Math.abs(f[3])));
    line[2][0] -= guardC;
    line[2][1] += guardC;
    if(supported)line.support=constantSupport(line.map(r=>(r[0]+r[1])/2),guardC+
      1e-6*(1+line.reduce((v,r)=>v+1.01*Math.max(...r.map(Math.abs)),0)));
    if (!step(line, 0, body.faceStart + i, uncertain)) return rest(i, 0);
    if (!vertices.length) return { ops: [], empty: true };
  }
  for (const [i, e] of body.edges.entries()) {
    const left = flags[e.left],
      right = flags[e.right];
    if (left === right && left >= 0) continue;
    const uncertain = left < 0 || right < 0;
    if (left < 0 && right < 0) return rest(body.faces.length, i);
    const sign = uncertain ? (left === 0 || right === 1 ? 1 : -1) : right - left;
    if (!step(edgePlane(e, sign, points, lamp, axes,supported), sign * (e.address + 1), 0, uncertain))
      return rest(body.faces.length, i);
    if (!vertices.length) return { ops: [], empty: true };
  }
  return { ops, complete: true };
}
// A convex sheet can exclude all source rays or contain all four input
// enclosures. Test each edge in the original order, including source depth.
function sheetRelation(sheet, points, input, lamp, axes) {
  const heights = points.map((p) => dot(sheet.n, sub(sheet.c, p)));
  const guard = 1e-5 * (1 + Math.max(...points.map((p) => Math.hypot(...sub(sheet.c, p)))));
  const sign = Math.min(...heights) > guard ? 1 : Math.max(...heights) < -guard ? -1 : 0;
  if (!sign) return 0;
  const plane = [sheet.n[axes.u] * axes.du, sheet.n[axes.v] * axes.dv, dot(sheet.n, sub(lamp.c, sheet.c))];
  const errors = plane.map((x) => 1e-5 * (1 + Math.abs(x) + Math.hypot(...lamp.c)));
  const depth = plane.map((x, k) => [sign * x - errors[k], sign * x + errors[k]]);
  const supported=Boolean(input[0].support);
  if(supported)depth.support=constantSupport(depth.map(r=>(r[0]+r[1])/2),errors.reduce((a,b)=>a+b,0));
  const cut=supported?projectiveClip:clipInstruction;
  let poly = input;
  for (let i = -1; i < 4; i++) {
    const line =
      i < 0 ? depth : edgePlane({ a: sheet.v[i], b: sheet.v[(i + 1) % 4] }, sign, points, lamp, axes,supported);
    const next = cut(poly, line);
    if (!next) {
      // Membership of at least one corner is unknown. Other unchanged
      // halfspaces may still separate the entire rectangle below.
      let separated = false;
      for (let j = i + 1; j < 4; j++) {
        const e = edgePlane({ a: sheet.v[j], b: sheet.v[(j + 1) % 4] }, sign, points, lamp, axes,supported);
        if (cut(poly, e)?.vertices.length === 0) {
          separated = true;
          break;
        }
      }
      return separated ? -1 : 0;
    }
    if (!next.vertices.length) return -1;
    poly = next.vertices;
  }
  return poly === input ? 1 : 0;
}

// Classify the local light rectangle used by the packet's broad-phase test.
// Its center and extent vary within the gate corner intervals. A fixed return
// over that entire set can be compiled into the blocker instruction.
function classifyPortalSupport(s,points,input,lamp,axes) {
  const x0=input[0][0],x1=input[2][0],y0=input[0][1],y1=input[2][1];
  const radiusMin=Math.abs(axes.du)*Math.max(0,(x1[0]-x0[1])/2)+Math.abs(axes.dv)*Math.max(0,(y1[0]-y0[1])/2);
  const centers=[x0.map((v,k)=>(v+x1[k])/2),y0.map((v,k)=>(v+y1[k])/2)];
  const maxDistance=Math.max(...points.flatMap(p=>centers[0].flatMap(x=>centers[1].map(y=>{
    const q=sub(lamp.c,p);q[axes.u]+=x*axes.du;q[axes.v]+=y*axes.dv;return Math.hypot(...q);
  }))));
  if(s.r<0){
    const guard=.00002*(1+maxDistance+Math.abs(axes.du)+Math.abs(axes.dv));
    return radiusMin>.2*maxDistance+guard?0:null;
  }
  if(s.r>0)return null;
  const h=points.map(p=>dot(s.n,sub(s.c,p))),sign=Math.sign(h[0]);
  if(h.some(x=>x*sign<.00002))return null;
  const a=sign*s.n[axes.u]*axes.du,b=sign*s.n[axes.v]*axes.dv,c=sign*dot(s.n,sub(lamp.c,s.c));
  const planes=[[a,b,c].map(x=>[x,x]),...s.v.map((v,i)=>edgePlane({a:v,b:s.v[(i+1)%4]},sign,points,lamp,axes))];
  let partial=false;
  for(const line of planes){
    const eps=.00002*(1+line.reduce((v,r)=>v+Math.max(...r.map(Math.abs)),0));
    const ranges=input.map(q=>{
      const x=prod(q[0],line[0]),y=prod(q[1],line[1]);
      return [x[0]+y[0]+line[2][0]-eps,x[1]+y[1]+line[2][1]+eps];
    });
    if(ranges.every(r=>r[1]<0))return -1;
    if(ranges.every(r=>r[0]<=0))return null;
    if(ranges.some(r=>r[1]<0))partial=true;
  }
  return partial?0:null;
}

function sheetProgram(s,points,input,lamp,axes){
  const heights=points.map(p=>dot(s.n,sub(s.c,p)));
  const err=1e-5*(1+Math.max(...points.map(p=>Math.hypot(...sub(s.c,p)))));
  const sign=Math.min(...heights)>err?1:Math.max(...heights)<-err?-1:0;
  if(!sign)return null;
  const z=sign*dot(s.n,sub(lamp.c,s.c)),a=sign*s.n[axes.u]*axes.du,b=sign*s.n[axes.v]*axes.dv;
  const guard=4e-6*(1+Math.abs(a)+Math.abs(b)+dot(s.n.map(Math.abs),sub(lamp.c,s.c).map(Math.abs)));
  if(z+Math.abs(a)+Math.abs(b)<2e-7-guard)return {ops:[],empty:true};
  if(z+Math.abs(a)+Math.abs(b)<=2e-7+guard)return null;
  const depth=[a,b,z].map(x=>[x-guard,x+guard]);depth.support=constantSupport([a,b,z],guard);
  const terms=[[-1,s.i,sign,0],...s.v.map((_,i)=>[-2-i,s.i,sign,0])];
  const planes=[depth,...s.v.map((a,i)=>edgePlane({a,b:s.v[(i+1)%4]},sign,points,lamp,axes,true))];
  let vertices=input,offsets=[0,1,2,3];
  const ops=[];
  for(let i=0;i<terms.length;i++){
    const cut=projectiveClip(vertices,planes[i]);
    if(!cut){
      const tail=terms.slice(i);
      const variants=hullVariants(vertices,offsets,tail,t=>planes[-t[0]-1],32);
      return {ops,tail,variants};
    }
    if(!cut.vertices.length)return {ops:[],empty:true};
    if(cut.inside){
      const masks=offsets.map(start=>cut.inside.reduce((mask,_,j)=>
        mask|(Number(cut.inside[(start+j)%vertices.length])<<j),0));
      // The negative second operand names a sheet. Five is its depth
      // plane, one through four its authored edges, with the side in the sign.
      ops.push([sign*(i===0?5:i),-1-s.i,...masks]);
      offsets=offsets.map(start=>cut.starts[start]%cut.vertices.length);
    }
    vertices=cut.vertices;
  }
  return {ops,complete:true,vertices,offsets};
}
export function compilePortalPolygons(shapes, paths, put, data, root, candidates = false, depthLimit = 6, contours=false, sections=false, interiors=false) {
  const start = performance.now(),
    cache = new Map(), overlapCache=new Map(), contourCache=new Map(),tapes=new Map(),variantNodes=new Map(),sectionCache=new Map();
  const cornerPrograms=new Map(),sheetPairs=new Map();
  const stats = {
    charts: 0,
    cells: 0,
    hullExpressions: 0,
    distinctPrograms: 0,
    culledSheetRelations: 0,
    coveredApertures: 0,
    completeShadows: 0,
    excludedShadows: 0,
    prefixes: 0,
  };
  const headers = shapes.flatMap(() => paths.map(() => put(-1, 0, 0, 0)));
  data[4 * root] = headers[0];
  const bodies = shapes.filter((s) => s.r < 0 && s.faces.length <= 32);
  if (!bodies.length) return stats;
  function save(program, contour=-1) {
    let variant=contours?-1:storeHullVariants(program.variants,put,data,stats,variantNodes);
    if(sections)variant=storeSections(program.section,variant,put,data,sectionCache,stats);
    const tapeKey=JSON.stringify([program.ops,program.tail]);
    let tape=tapes.get(tapeKey);
    if(tape===undefined){
      tape=data.length/4;
      for(const [edge,face,...masks] of program.ops){put(edge,face,0,0);put(...masks);}
      for(const term of program.tail??[])put(...term);
      tapes.set(tapeKey,tape);
    }
    const corners=candidates && !contours && !program.empty ? storeContourCorners(program.ops,put,cornerPrograms,stats) : -1;
    const values=[corners>=0?-1-corners:program.ops.length,program.tail?.length??0,contours?contour:variant,program.empty?-1:tape];
    const key=values.join();
    if(cache.has(key))return cache.get(key);
    const loc=put(...values);cache.set(key,loc);
    return loc;
  }
  function sidedPrograms(body,points,input,lamp,axes,fallback){
    const varying=[];
    const fixed=body.faces.map((f,i)=>{
      const values=points.map(p=>dot(f.slice(0,3),p)-f[3]-1e-7);
      const err=2e-6*(1+Math.abs(f[3])+Math.max(...points.map(p=>Math.abs(f[0]*p[0])+Math.abs(f[1]*p[1])+Math.abs(f[2]*p[2]))));
      if(Math.max(...values)<-err)return 0;
      if(Math.min(...values)>err)return 1;
      varying.push(i);return -1;
    });
    if(!varying.length || varying.length>3)return fallback;
    const leaves=[];
    for(let bits=0;bits<(1<<varying.length);bits++){
      const flags=fixed.slice();varying.forEach((face,k)=>flags[face]=(bits>>k)&1);
      leaves.push(save(orderedHullExpression(body,points,input,lamp,axes,projectiveClip,flags,null,sections)));
    }
    if(leaves.every(x=>x===leaves[0]))return leaves[0];
    const key='faces/'+body.faceStart+'/'+varying.join()+'/'+leaves.join();
    if(cache.has(key))return cache.get(key);
    const start=put(varying.length,0,0,0);
    put(...[0,1,2,3].map(k=>body.faceStart+(varying[k]??0)));
    for(let i=0;i<leaves.length;i+=4)put(...[0,1,2,3].map(k=>leaves[i+k]??fallback));
    const code=-2-start;cache.set(key,code);
    stats.sidedHullRegions=(stats.sidedHullRegions??0)+leaves.length;
    return code;
  }
  for (const [j, { lamp: id, mirror, gate: g }] of paths.entries()) {
    if (mirror >= 0 || g < 0) continue;
    const gate = shapes[g],
      lamp = shapes[id];
    const U = sub(lamp.v[1], lamp.v[0]),
      V = sub(lamp.v[3], lamp.v[0]);
    const u = coordinateAxis(U),
      v = coordinateAxis(V),
      w = coordinateAxis(gate.n);
    if (
      Math.min(u, v, w) < 0 ||
      new Set([u, v, w]).size !== 3 ||
      coordinateAxis(lamp.n) !== w ||
      gate.v.some(
        (p) =>
          p[w] !== gate.c[w] ||
          ![gate.lo[u], gate.hi[u]].includes(p[u]) ||
          ![gate.lo[v], gate.hi[v]].includes(p[v]),
      )
    )
      continue;
    const axes = { u, v, w, du: Math.fround(U[u]) / 2, dv: Math.fround(V[v]) / 2 };
    for (const r of shapes) {
      if (r.r || r.emissive || ![0, 2].includes(r.kind) || r.i === g) continue;
      const lo = r.lo.map((x) => Math.fround(x - 0.00002)),
        hi = r.hi.map((x) => Math.fround(x + 0.00002));
      // Admit only rays crossing the pane strictly before the source.
      if ((hi[w] - gate.c[w]) * (lo[w] - gate.c[w]) <= 0 && hi[w] - lo[w] < 0.001) continue;
      function build(lo, hi, depth, domain=null, events=0) {
        const axis = hi.reduce((best, _, k) => (hi[k] - lo[k] > hi[best] - lo[best] ? k : best), 0);
        const distance = Math.min(Math.abs(lo[w] - gate.c[w]), Math.abs(hi[w] - gate.c[w]));
        if (depth < depthLimit && hi[axis] - lo[axis] > Math.max(0.08, 0.17 * distance)) {
          const split = Math.fround((lo[axis] + hi[axis]) / 2),
            left = hi.slice(),
            right = lo.slice();
          left[axis] = split;
          right[axis] = split;
          const a = build(lo, left, depth + 1),
            b = build(right, hi, depth + 1);
          return a < 0 && b < 0 ? -1 : put(a, b, split, axis);
        }
        const points = corners(lo, hi),
          input = portalCornerBounds(points, gate, lamp, axes);
        if (!input) return -1;
        const supports=portalSupports(points,gate,lamp,axes,input);
        const axial=coordinateAxis(r.n);
        const allowSplit=candidates && !contours && axial>=0 && events<1;
        let best=null;
        if(allowSplit && !domain){
          const a=(axial+1)%3,b=(axial+2)%3;
          domain=[[0,0],[1,0],[1,1],[0,1]].map(([x,y])=>{const p=r.c.slice();p[a]=x?hi[a]:lo[a];p[b]=y?hi[b]:lo[b];return p;});
        }
        function observe(vertex,cut){
          const plane=receiverEvent(vertex,cut,lo,hi);if(!plane)return;
          const values=domain.map(p=>dot(plane.slice(0,3),p)+plane[3]);
          const score=Math.min(Math.max(...values),-Math.min(...values));
          if(score>.025 && (!best||score>best.score))best={plane,values,score};
        }
        const refs=bodies.map(b=>orderedHullExpression(b,points,supports.input,lamp,axes,projectiveClip,undefined,allowSplit?observe:null,sections && !allowSplit));
        if(best){
          const polygons=[[],[]];
          for(let i=0;i<domain.length;i++){
            const j=(i+1)%domain.length,p=domain[i],q=domain[j],a=best.values[i],b=best.values[j];
            if(a<=0)polygons[0].push(p);if(a>=0)polygons[1].push(p);
            if(a*b<0){const e=p.map((x,k)=>x+(q[k]-x)*a/(a-b));for(const poly of polygons)poly.push(e);}
          }
          if(polygons.every(p=>p.length>=3)){
            const roots=polygons.map(poly=>{
              const lower=lo.map((x,k)=>k===axial?x:Math.max(x,Math.fround(Math.min(...poly.map(p=>p[k]))-.0001)));
              const upper=hi.map((x,k)=>k===axial?x:Math.min(x,Math.fround(Math.max(...poly.map(p=>p[k]))+.0001)));
              return build(lower,upper,depth,poly,events+1);
            });
            stats.receiverIncidenceSplits=(stats.receiverIncidenceSplits??0)+1;
            const plane=put(...best.plane);
            return put(roots[0],roots[1],plane,3);
          }
        }
        if (refs.every((p) => p === null)) return -1;
        const low = put(...input[0].flat()),
          high = put(...input[2].flat());
        const check=put(-1,-1,0,0);
        if(supports.rows.some(Boolean)){
          const root=data.length/4;data[4*check]=root;
          for(const row of supports.rows){put(...(row?.A??[0,0,0,0]));put(...(row?.B??[0,0,0,0]));put(row?.allowed??-1,row?.dim??0,0,0);}
        }
        const coreDirectory=candidates?put(-1,-1,0,0):-1;
        const schedule = candidates ? put(0, 0, 0, 0) : -1;
        const entries = Array.from({ length: Math.ceil(shapes.length / 4) }, () => put(-1, -1, -1, -1));
        refs.forEach((p, i) => {
          if (p === null) return;
          const fallback=save(p,contours && !p.empty ? contourProgram(bodies[i],points,lamp,axes,put,data,contourCache,stats) : -1);
          data[4 * entries[0] + bodies[i].i] = !contours&&!p.empty?sidedPrograms(bodies[i],points,supports.input,lamp,axes,fallback):fallback;
          if (p.complete) stats.completeShadows++;
          else if (p.empty) stats.excludedShadows++;
          else stats.prefixes++;
          stats.hullExpressions++;
        });
        if (candidates) {
          const ids = [], fixedClasses=new Set(),sheets=new Map();
          let cover = false;
          for (const shape of shapes) {
            if (shape.i === r.i || shape.i === id || shape.i === g) continue;
            // The gate table is authoritative for coincident glazing pieces.
            if (paths[j].ignored?.[shape.i]) continue;
            if (
              !shape.r &&
              r.n.every((n, k) => Math.abs(n) === Math.abs(shape.n[k])) &&
              r.n.some((n) => Math.abs(n) === 1) &&
              dot(r.n, sub(shape.c, r.c)) === 0
            )
              continue;
            const relation = shape.r ? 0 : sheetRelation(shape, points, supports.input, lamp, axes);
            if (relation < 0) {
              stats.culledSheetRelations++;
              continue;
            }
            if (relation > 0) {
              cover = true;
              break;
            }
            if(!contours && !shape.r){
              const program=sheetProgram(shape,points,supports.input,lamp,axes);
              if(program){
                data[4*entries[0]+shape.i]=save(program);
                stats.sheetFootprintRegions=(stats.sheetFootprintRegions??0)+1;
                if(program.complete)stats.completeSheetContours=(stats.completeSheetContours??0)+1;
                if(program.ops.length)stats.fixedSheetCuts=(stats.fixedSheetCuts??0)+program.ops.length;
                if(program.complete)sheets.set(shape.i,program);
              }
            }
            const state=classifyPortalSupport(shape,points,input,lamp,axes);
            stats.classificationProofs=(stats.classificationProofs??0)+1;
            if(state===-1){stats.culledSheetRelations++;continue;}
            if(state===0){fixedClasses.add(shape.i);stats.preparedBlockerClasses=(stats.preparedBlockerClasses??0)+1;}
            ids.push(shape.i);
          }
          const addr = put(-1, -1, -1, -1);
          for (let i = 4; i < ids.length; i += 4) put(-1, -1, -1, -1);
          ids.forEach((id, k) => {
            data[4 * addr + k] = fixedClasses.has(id)?-2-id:id;
          });
          data[4 * schedule] = ids.length;
          data[4 * schedule + 1] = addr;
          data[4 * schedule + 2] = Number(cover);
          data[4 * schedule + 3] = cover ? -1 : receiverOverlapTable(shapes,ids,points,lamp,axes,put,data,overlapCache,stats);
          if(!cover)data[4*coreDirectory+1]=sheetOverlapExpressions(shapes,ids,sheets,points,input,lamp,axes,put,sheetPairs,stats);
          if(!cover && interiors)data[4*coreDirectory]=compileShadowInteriors(shapes,ids,points,input,lamp,axes,put,data,stats);
          // A clipped horizon need not have the canonical four corners.
          // Separators for a strictly expanded source rectangle apply to
          // every subset that passes its two-coordinate enclosure check.
          const rect=[[0,0],[1,0],[1,1],[0,1]].map(c=>c.map((k,d)=>{
            const x=k?input[2][d][1]+.0004:input[0][d][0]-.0004;
            return [x-.00001,x+.00001];
          }));
          const broad=[];
          let full=false;
          for(const s of shapes){
            if(s.i===r.i || s.i===id || s.i===g || paths[j].ignored?.[s.i])continue;
            if(!s.r && r.n.every((v,k)=>Math.abs(v)===Math.abs(s.n[k])) &&
               r.n.some(v=>Math.abs(v)===1) && dot(r.n,sub(s.c,r.c))===0)continue;
            const relation=s.r?0:sheetRelation(s,points,rect,lamp,axes);
            if(relation<0)continue;
            if(relation>0){full=true;break;}
            broad.push(s.i);
          }
          const key='aperture/'+Number(full)+'/'+broad.join();
          if(!cache.has(key)){
            const header=put(broad.length,0,Number(full),0);
            data[4*header+1]=data.length/4;
            for(let i=0;i<broad.length;i+=4)put(...[0,1,2,3].map(k=>broad[i+k]??-1));
            cache.set(key,header);
          }
          data[4*check+1]=cache.get(key);
          stats.generalApertureSchedules=(stats.generalApertureSchedules??0)+1;
          if (cover) stats.coveredApertures++;
        }
        stats.cells++;
        return put(low, high, entries[0], -1);
      }
      const node = build(lo, hi, 0);
      if (node < 0) continue;
      const bounds = put(...lo, 0);
      put(...hi, 0);
      const h = 4 * headers[r.i * paths.length + j];
      data[h] = node;
      data[h + 1] = bounds;
      stats.charts++;
    }
  }
  stats.distinctPrograms = cache.size;
  stats.ms = performance.now() - start;
  return stats;
}

export function portalPolygonShader(source, paths, root, candidates = false, contours=false, sectionExpressions=false, interiors=false) {
  const start = 'var total=0;var vertices=0;';
  const body = 'filletMask(l,p,s,mirror,fold,side,poly);';
  if (!source.includes(start) || !source.includes(body)) throw Error('Unknown portal polygon operator');
  if (candidates) {
    const loop = source.match(
      /for\(var leg=0;leg<=i32\(mirror>=0\);leg\+\+\)\{\s*for\(var i=0;i<(\d+);i\+\+\)\{/,
    );
    if (!loop) throw Error('Unknown aperture candidate loop');
    source = source.replace(
      loop[0],
      `var candidateCount=${loop[1]};var candidateList=-1;
      if(polygonRefs>=0 || apertureSchedule>=0){
        let schedule=vec3i(zones[select(apertureSchedule,polygonRefs-1,polygonRefs>=0)].xyz);
        if(schedule.z>0){return 0.;}candidateCount=schedule.x;candidateList=schedule.y;}
      for(var leg=0;leg<=i32(mirror>=0);leg++){
        for(var candidate=0;candidate<candidateCount;candidate++){
          var i=candidate;var preparedClass=false;if(candidateList>=0){i=i32(zones[candidateList+candidate/4][candidate%4]);if(i< -1){i=-2-i;preparedClass=true;}}`,
    );
  }
  if(!contours)source=source.replace('if(!prepared){if(inside==(*poly).n){return;}',
    'if(!prepared){if(inside==(*poly).n){keptContour=true;return;}');
  if(interiors)source=shadowInteriorShader(source);
  if(candidates && !contours && source.includes('if(hidden){continue;}'))source=sheetOverlapShader(source);
  if(candidates)source=source.replace('if(mirror<0){\n        let state=classify(local,p,i);', 'if(mirror<0 && !preparedClass){\n        let state=classify(local,p,i);');
  const sections=candidates && source.includes('fn separateShadows(');
  if(sections){
    source=source.replace('if(cell<0){return false;}let word=', 'if(separateSections(a,b)){return true;}if(cell<0){return false;}let word=')
      +overlapSectionShader(Number(source.match(/var candidateCount=(\d+);/)[1]));
  }
  const sig=source.match(/fn aperture\([^{}]*\)->f32\{/)[0];source=source.replace(sig,sig+'polygonRefs=-1;');
  const head='let s=shapes[id];var c=s.center.xyz;var n=s.normal.xyz;';
  if(!source.includes(head))throw Error('Missing shadow footprint shape');
  return (
    source.replace(start,'locatePortalPolygon(p,owner,zonePath,&base);'+start)
      .replace(head,head+`if(fold==0 && polygonRefs>=0 && s.center.w<=0.){
        var program=i32(zones[polygonRefs+id/4][id%4]);
        if(program< -1){
          let start=-2-program;let n=i32(zones[start].x);let tests=vec4i(zones[start+1]);var bits=0;
          for(var j=0;j<n;j++){let f=bank[tests[j]];bits|=i32(dot(f.xyz,p)>f.w+1e-7)<<u32(j);}
          program=i32(zones[start+2+bits/4][bits%4]);
        }
        if(program>=0){if(readPortalPolygon(program,l,p,poly)){return;}}
      }`)
      .replace('let prepared=mask<16u;', 'let fixed=mask>=65536u;let prepared=mask<16u;')
      .replaceAll('if(!prepared){', 'if(!prepared && !fixed){')
      .replace(
        '}else{corner=val[i]>=0;',
        ` }else if(fixed){
        corner=(mask&(1u<<u32(i)))!=0u;
        crossing=corner!=((mask&(1u<<u32(j)))!=0u);
        if((mask&0x80000000u)!=0u){crossing=(mask&(1u<<u32(15+i)))!=0u;}
      }else{corner=val[i]>=0;`,
      ) +
    `
    var<private> apertureSchedule:i32=-1;var<private> keptContour:bool;
    var<private> polygonRefs:i32;
    var<private> polygonStart:i32;
    fn locatePortalPolygon(p:vec3f,owner:i32,path:i32,base:ptr<function,Poly>){
      polygonRefs=-1;apertureSchedule=-1;${sections?'overlapReceiver=p;':''}
      if(owner<0 || path<0 || (*base).n<3){return;}
      let h=vec2i(zones[i32(zones[${root}].y)+owner*${paths}+path].xy);
      if(h.x<0 || any(p<zones[h.y].xyz) || any(p>zones[h.y+1].xyz)){return;}
      var node=h.x;
      loop{
        let row=zones[node];let axis=i32(row.w);
        if(axis<0){
          let a=zones[i32(row.x)];let b=zones[i32(row.y)];
          ${candidates?`let desc=vec2i(zones[i32(row.y)+1].xy);
          if(desc.y>=0){
            var accepted=true;
            for(var i=0;i<(*base).n;i++){let q=(*base).p[i];
              accepted=accepted && all(q>=a.xz-.00015) && all(q<=b.yw+.00015);}
            if(accepted){apertureSchedule=desc.y;}
          }`:''}
          if((*base).n!=4){return;}
          var first=-1;
          for(var i=0;i<4;i++){
            let q=(*base).p[i];
            let left=q.x>=a.x && q.x<=a.y;let right=q.x>=b.x && q.x<=b.y;
            let bottom=q.y>=a.z && q.y<=a.w;let top=q.y>=b.z && q.y<=b.w;
            if(!(left||right) || !(top||bottom)){return;}
            let corner=select(i32(right),3-i32(right),top);
            if(i==0){first=corner;}else if(corner!=(first+i)%4){return;}
          }
          let checks=i32(zones[i32(row.y)+1].x);
          if(checks>=0){
            let world=vec4f(p,1);
            for(var j=0;j<4;j++){
              let h=zones[checks+3*j+2];if(h.x<0.){continue;}
              let a=dot(zones[checks+3*j],world);let b=dot(zones[checks+3*j+1],world);
              let i=(j+4-first)%4;let k=i32(h.y);
              if(max(abs(a*(*base).p[i][k]+b),abs(a*(*base).p[(i+1)%4][k]+b))>h.x){return;}
            }
          }
          polygonStart=first;polygonRefs=i32(row.z);return;
        }
        if(axis==3){node=select(i32(row.y),i32(row.x),dot(zones[i32(row.z)],vec4f(p,1))<0.);}
        else{node=select(i32(row.y),i32(row.x),p[axis]<row.z);}if(node<0){return;}
      }
    }
    fn readPortalPolygon(at:i32,l:Light,p:vec3f,poly:ptr<function,Poly>)->bool{
      let program=vec4i(zones[at]);var count=program.x;var start=0;var variant=program.z;
      ${candidates && !contours?`if(count<0){let corners=-1-count;count=i32(zones[corners].x);if(COMPILED_CONTOUR_CORNERS && evaluateContourCorners(corners,l,p,poly)){start=count;}}`:''}
      ${contours?'let outline=preparedContour(program.z,l,p,poly);':''}if(program.w<0){(*poly).n=0;return true;}

      let prefix=${contours?'select(count,0,outline)':'count'};
      let total=prefix+${contours?'select(program.y,4,outline)':'program.y'};
      for(var termIndex=start;termIndex<total && (*poly).n>=3;termIndex++){
        var plane:vec3f;var tailMask=16u;var unchangedNext=-1;
        if(termIndex<prefix){
        let i=termIndex;let desc=vec2i(zones[program.w+2*i].xy);tailMask=65536u+u32(zones[program.w+1+2*i][polygonStart]);
        if(desc.y<0){plane=fixedSheetPlane(desc,l,p);}else if(desc.x==0){
          let f=bank[desc.y];plane=vec3f(-dot(f.xyz,l.u),-dot(f.xyz,l.v),f.w-dot(f.xyz,l.c));
        }else{
          let address=abs(desc.x)-1;let a=bank[address];let b=bank[address+1];
          plane=line(l,cross(a.xyz-p,b.xyz-p)*f32(sign(desc.x)),p);
        }
        }else{
        ${sectionExpressions?`if(termIndex==prefix && variant< -1){
          let h=-2-variant;let used=drawSections(h,program.w+2*count,l,p,poly);
          if(used>0){variant=-1;termIndex+=used-1;continue;}variant=i32(zones[h+2].x);
        }`:''}
        let i=termIndex-prefix;
        let term=vec4i(zones[program.w+2*count+i]);
        ${contours?'if(outline){plane=contourPlane[i];}else ':''}if(term.x<0){
          let s=shapes[term.y];
          if(term.x== -1){plane=line(l,s.normal.xyz*f32(term.z),s.center.xyz);}
          else{let e=-2-term.x;plane=line(l,cross(s.vertices[e].xyz-p,s.vertices[(e+1)%4].xyz-p)*f32(term.z),p);}
        }else if(term.x==0){
          let f=bank[term.y];if(term.z<0 && dot(f.xyz,p)<=f.w+1e-7){continue;}
          plane=vec3f(-dot(f.xyz,l.u),-dot(f.xyz,l.v),f.w-dot(f.xyz,l.c));
        }else{
          var side=term.y;
          if(side==0){
            let left=bank[term.z];let right=bank[term.w];
            side=i32(dot(right.xyz,p)>right.w+1e-7)-i32(dot(left.xyz,p)>left.w+1e-7);
            if(side==0){continue;}
          }
          let a=bank[term.x-1];let b=bank[term.x];
          plane=line(l,cross(a.xyz-p,b.xyz-p)*f32(side),p);
        }
        ${!contours?`if(variant>=0){
          let head=vec4i(zones[variant]);let offset=i32(zones[variant+1][polygonStart]);var state=0;var valid=(*poly).n==head.x;
          if(head.y== -2){
            if(valid){unchangedNext=i32(zones[head.w].w);}
            variant=-1;
          }else{
          for(var h=0;h<2;h++){
            let corner=head[1+h];if(corner<0){break;}
            let q=(*poly).p[(corner+head.x-offset)%head.x];
            let z=dot(plane,vec3f(q,1));if(z!=0. && abs(z)<1e-15){valid=false;}
            state+=(1+i32(sign(z)))*select(1,3,h==1);
          }
          if(valid){
            let action=vec4i(zones[head.w+state]);variant=action.w;
            if(action.z== -2){(*poly).n=0;break;}if(action.z<0){continue;}
            let shift=u32(offset);let n=u32(head.x);let bits=(1u<<n)-1u;
            let a=u32(action.x);let b=u32(action.y);
            let keep=((a>>shift)|(a<<(n-shift)))&bits;let crosses=((b>>shift)|(b<<(n-shift)))&bits;
            tailMask=0x80000000u|keep|(crosses<<15u);
          }else{variant=-1;}
          }
        }` : ''}
        }keptContour=false;zoneCut(poly,plane,tailMask);
        if(unchangedNext>=0 && keptContour){variant=unchangedNext;}
      }return true;
    }
    fn fixedSheetPlane(row:vec2i,l:Light,p:vec3f)->vec3f{
      let s=shapes[-1-row.y];let side=f32(sign(row.x));let edge=abs(row.x)-1;
      if(edge==4){return line(l,s.normal.xyz*side,s.center.xyz);}
      return line(l,cross(s.vertices[edge].xyz-p,s.vertices[(edge+1)%4].xyz-p)*side,p);
    }`+(candidates && !contours?contourCornerShader(Number(source.match(/struct Poly \{p:array<vec2f,(\d+)>/)[1])):'')+(contours?contourShader():'')+(sectionExpressions?sectionShader():'')
  );
}
