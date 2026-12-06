import {materialSegments} from './material-pages.js';
import {pencilMedia,compileSegmentPencils} from './segment-pencils.js';
import {directionalWeights} from './directional-weights.js';
import {prepareDonorMemberships} from './donor-membership-device.js';
import {planarSourceField} from './material-source-cones.js';
import {compileWholeView,prepareWholeRegionField} from './whole-view.js';
import {loadMaterialPackage} from './material-package.js';
import {flatFilletRegions,flatFilletHit} from './view-flat-fillets.js';
import {prepareViewRaster,rasterGeometryWords,wholeViewRaster} from './view-raster.js';
import {sphereContours,sphereContourWGSL} from './view-sphere.js';
import {viewMediumRegions} from './view-medium-spans.js';
import {terminalProjection} from './terminal-projection.js';
import {compileFacetChords,facetChordShader,prepareFacetField} from './facet-chords.js';
import {composeInterfaceRegions,composedInterfaceShader} from './view-interface-regions.js';
import { compileDustLineRegions } from './dust-line-regions.js';
import { compileBundleDust, mediumBundleCells, compileDielectricView, prepareBundleGeometry } from './view-dielectric.js';
import { terminalPaneShader } from './view-pane.js';
import { viewLightExpressions } from './view-penumbrae.js';
import { compileViewDust, viewDustShader } from './view-dust.js';
// A ray in the continuous view is F + x R + y V, -1 <= x,y <= 1.
// A sheet edge projects to a line. Reciprocal sheet depth is also linear
// in these coordinates, including after unfolding a plane reflection.
const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0);
const sub = (a, b) => a.map((x, i) => x - b[i]);
const scale = (a, s) => a.map((x) => x * s);
const add = (a, b) => a.map((x, i) => x + b[i]);
const reflect = (a, n) => sub(a, scale(n, 2 * dot(a, n)));
const at = (l, p) => l[0] * p[0] + l[1] * p[1] + l[2];
const normalLine = (l) => {
  const m = Math.hypot(l[0], l[1]);
  return m > 1e-12 ? l.map((x) => Math.fround(x / m)) : [0, 0, Math.sign(l[2])];
};
const extent = (values) => [Math.min(...values), Math.max(...values)];
function bounds(line,poly) {
  let lo=Infinity,hi=-Infinity;
  for(const p of poly){
    const v=at(line,p);
    lo=Math.min(lo,v);hi=Math.max(hi,v);
  }
  return [lo,hi];
}
const worldCorners = (lo, hi) =>
  Array.from({ length: 8 }, (_, i) => lo.map((v, k) => ((i >> k) & 1 ? hi[k] : v)));
const turn = (a, b, c) => (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
function hull(points) {
  const ordered = points.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  function chain(list) {
    const out = [];
    for (const p of list) {
      while (out.length > 1 && turn(out.at(-2), out.at(-1), p) <= 0) out.pop();
      out.push(p);
    }
    return out.slice(0, -1);
  }
  return [...chain(ordered), ...chain(ordered.reverse())];
}
function clip(poly, line) {
  const pos = [],
    neg = [];
  for (let i = 0; i < poly.length; i++) {
    const a = poly[i],
      b = poly[(i + 1) % poly.length],
      u = at(line, a),
      v = at(line, b);
    if (u >= 0) pos.push(a);
    if (u <= 0) neg.push(a);
    if (u * v < 0) {
      const t = u / (u - v),
        p = a.map((x, k) => x + (b[k] - x) * t);
      pos.push(p);
      neg.push(p);
    }
  }
  return [neg, pos];
}
function sheets(geo, bank) {
  return Array.from({ length: geo.length / 44 }, (_, i) => {
    const s = geo.subarray(44 * i),
      read = (k) => Array.from(s.subarray(k, k + 3));
    const c = read(0),
      n = read(4),
      r = s[3],
      v = [8, 12, 16, 20].map(read);
    const sides = v.map((_, j) => Array.from(bank.subarray(4 * (s[34] + j), 4 * (s[34] + j) + 3)));
    const size = c.map((_, k) =>
      r > 0 ? r : v.slice(0, 3).reduce((a, t, j) => a + Math.abs(t[k]) * s[11 + 4 * j], 0),
    );
    const vertices = r ? worldCorners(sub(c, size), add(c, size)) : v;
    return { i, c, n, r, v, half:[s[11],s[15],s[19]], sides, vertices, kind: s[7], eta: bank[4 * s[31] + 3], medium: s[35], contacts: s[37] };
  });
}
function perspective(camera, aspect) {
  const { yaw, pitch, fov } = camera,
    c = Math.cos(yaw),
    s = Math.sin(yaw),
    h = Math.cos(pitch),
    t = Math.sin(pitch),
    radius = Math.tan(fov / 2);
  return {
    eye: camera.position.map(Math.fround),
    f: [s * h, t, -c * h],
    r: scale([c, 0, s], aspect * radius),
    v: scale([s * t, -h, -c * t], radius),
  };
}
function project(s, view) {
  const { eye, r, v, f } = view,
    coeff = (n) => [dot(n, r), dot(n, v), dot(n, f)];
  const depths = s.vertices.map((q) => dot(sub(q, eye), f));
  if (Math.max(...depths) < -1e-4) return null;
  if (!s.r) {
    const h = dot(s.n, sub(s.c, eye));
    if (Math.abs(h) < 1e-6) return { id: s.i, edges: [], uncertain: true, depth: [0, Infinity] };
    const depth = coeff(scale(s.n, 1 / h));
    const edges = s.v.map((q, j) => {
      const side = s.sides[j];
      return normalLine(coeff(add(side, scale(s.n, (dot(sub(eye, q), side) + 2e-7) / h))));
    });
    return { id: s.i, edges: [normalLine(depth), ...edges], inverse: depth };
  }
  const [lo, hi] = extent(depths),
    edges = [];
  if (lo > 1e-4) {
    const outline = hull(
      s.vertices.map((q, j) => {
        const a = sub(q, eye);
        return [dot(a, r) / (dot(r, r) * depths[j]), dot(a, v) / (dot(v, v) * depths[j])];
      }),
    );
    for (let i = 0; i < outline.length; i++) {
      const a = outline[i],
        b = outline[(i + 1) % outline.length];
      edges.push(normalLine([a[1] - b[1], b[0] - a[0], b[1] * a[0] - a[1] * b[0]]));
    }
  }
  return {
    id: s.i,
    edges,
    curved: true,
    depth: [1 / Math.max(hi + 0.0001, 0.0001), lo > 0.0001 ? 1 / (lo - 0.0001) : Infinity],
  };
}
const screen = [
  [-1, -1],
  [1, -1],
  [1, 1],
  [-1, 1],
];
// Guard strips around projected edges and depth ties retain the packet's
// original float32 contact conventions. Only the strip executes the fallback.
function cameraDepthBounds(poly, objects, near) {
  const nearRange = near ? bounds(near, poly) : null;
  const start = nearRange?.[0] > 0 ? 1 / nearRange[1] : 0;
  let end = Infinity;
  for (const o of objects) {
    if (!o?.inverse || o.edges.some((l) => bounds(l, poly)[0] < 0.0001)) continue;
    const [a, b] = bounds(o.inverse, poly);
    if (a <= 0 || b > 10000) continue;
    if (near && bounds(sub(near, o.inverse), poly)[0] < 0.0001 * Math.max(1, b)) continue;
    end = Math.min(end, 1 / a);
  }
  return [start - 0.001 * (1 + start), end + 0.001 * (1 + end)];
}
function partition(objects, near, makeLeaf, put, stats, domain, record, rasterized) {
  // The staged shader resolves an uncertain boundary band at the ray.
  // A rasterized expression needs the actual edge on the continuous film.
  const guard = rasterized?0:2e-5;
  // A child is a convex subset of its parent. Carry forward only the
  // supports that could still cut a descendant. The extra clearance
  // covers accumulated double-precision intersection error on the film.
  const prepared=objects.map(s=>{
    const planes=near && s.inverse?[...s.edges,normalLine(sub(near,s.inverse))]:s.edges;
    const tests=planes.map(line=>{
      const outer=[line[0],line[1],Math.fround(line[2]+guard)];
      const inner=rasterized?outer:[line[0],line[1],Math.fround(line[2]-guard)];
      return {inner,outer,clearance:1e-10*(1+Math.abs(inner[0])+Math.abs(inner[1])+Math.abs(inner[2]))};
    });
    return {s,tests};
  });
  function visit(poly, candidates, depth) {
    const remaining = [];
    for (const {s,tests} of candidates) {
      let full=true,best=null,outside=false;
      const unresolved=[];
      for(const test of tests){
        const {inner,outer}=test;
        const outerRange=bounds(outer,poly);
        if(outerRange[1]<=1e-12){outside=true;break;}
        const innerRange=inner===outer?outerRange:bounds(inner,poly);
        if(innerRange[0]>test.clearance)continue;
        unresolved.push(test);
        if(innerRange[0]>=-1e-12)continue;
        full=false;
        const innerScore=Math.min(innerRange[1],-innerRange[0]);
        if(innerScore>1e-12 && (!best || innerScore>best.score))best={score:innerScore,line:inner};
        if(inner!==outer){
          const score=Math.min(outerRange[1],-outerRange[0]);
          if(score>1e-12 && (!best || score>best.score))best={score,line:outer};
        }
      }
      if (outside) continue;
      const range = s.inverse ? bounds(s.inverse, poly) : s.depth;
      if (range[1] <= 0) continue;
      // A solid crossing the reflected/transmitted near plane needs its
      // physical exit and contact convention. An uncut conic cannot own it.
      if (near && !s.inverse && range[0] > bounds(near, poly)[1] + 1e-5) continue;
      remaining.push({ s, tests:unresolved, full: full && !s.curved && !s.uncertain, range, best });
    }
    const live = remaining.filter(
      (a) =>
        !remaining.some((b) => {
          if (!b.full || b === a) return false;
          if(b.s.behind?.has(a.s.id))return true;
          if (b.range[0] > a.range[1] + 0.00001 * Math.max(1, Math.abs(b.range[0]))) return true;
          if (!a.s.inverse || !b.s.inverse) return false;
          const diff = sub(b.s.inverse, a.s.inverse);
          if (diff.every((x) => x === 0)) return b.s.id < a.s.id && a.full;
          return (
            bounds(diff, poly)[0] > 1e-6 * Math.max(1, ...a.range.map(Math.abs), ...b.range.map(Math.abs))
          );
        }),
    );
    if (!live.length) return makeLeaf(-1, -1, poly);
    if (live.length === 1 && !(rasterized && live[0].best)) {
      // A single remaining silhouette owns its covered subset. Its other
      // side sees empty space. Evaluate only that authored shape's coverage.
      return makeLeaf(live[0].s.id, live[0].full ? -1 : -3, poly);
    }
    let best = null;
    for (const a of live) if (a.best && (!best || a.best.score > best.score)) best = a.best;
    if (!best) {
      for (const a of live)
        for (const b of live) {
          if (a === b || !a.full || !b.full) continue;
          const line = normalLine(sub(a.s.inverse, b.s.inverse)),
            [lo, hi] = bounds(line, poly);
          const penetration = Math.min(-lo, hi);
          if (penetration > Math.max(guard, 1e-12, best?.score ?? 0))
            best = { line, score: penetration };
        }
    }
    if (best && depth < 80 && stats.splits < 32000) {
      stats.visibilityPolygonClips++;
      const [minus, plus] = clip(poly, best.line);
      if (minus.length >= 3 && plus.length >= 3) {
        stats.splits++;
        const left = visit(minus, live, depth + 1),
          right = visit(plus, live, depth + 1);
        if (left === right) return left;
        const node = put(...best.line, right);
        put(left, 0, 0, 0);
        return node;
      }
    }
    // Where all remaining sheets cover the cell, their reciprocal depths
    // are affine. The depth order is fixed once their crossing lines have
    // been split. Adjacent faces touching at an edge still differ throughout
    // the interior, even when their conservative depth intervals overlap.
    if (rasterized && !best && live.every(a => a.full && a.s.inverse)) {
      const mid = poly.reduce((p,q) => [p[0]+q[0]/poly.length,p[1]+q[1]/poly.length], [0,0]);
      let winner = live[0];
      for (const a of live.slice(1))
        if (at(a.s.inverse,mid) > at(winner.s.inverse,mid)) winner = a;
      stats.orderedSheetRegions = (stats.orderedSheetRegions ?? 0) + 1;
      return makeLeaf(winner.s.id, -1, poly);
    }
    // A known rear plane and one bounded foreground solid need only the
    // two analytic depth expressions on this cell. The sphere's conic
    // separates its visible part from the exposed background.
    if (live.length === 2) {
      const rear = live.find((a) => a.full),
        solid = live.find((a) => a.s.curved);
      if (rear && solid) return makeLeaf(rear.s.id, solid.s.id, poly);
    }
    for (const a of live) record(a.s.id,poly);
    return makeLeaf(-2, -1, poly);
  }
  return visit(domain, prepared, 0);
}
// Signed support in the actual projection hull used by project(). Reflection
// changes the observer's side of a plane, never these scene-space intervals.
export function prepareSheetOrders(geo,bank,layout,work={},domains){
  const shapes=sheets(geo,bank);
  let vertexTests=0;
  const supports=shapes.map(s=>{
    if(s.r)return null;
    return shapes.map(a=>{
      const h=a.vertices.map(p=>dot(s.n,sub(p,s.c)));vertexTests+=h.length;
      return [Math.min(...h),Math.max(...h)];
    });
  });
  const boxes=shapes.map(s=>s.c.map((_,k)=>{
    const [lo,hi]=extent(s.vertices.map(p=>p[k]));return [lo-.0004,hi+.0004];
  }));
  // The whole-view raster consumes owner pairs. Its terminal drawing reads
  // these complete source charts in receiver coordinates for either side.
  const paths=Array.from({length:layout?.paths??0},(_,j)=>{
    const addr=4*(layout.base+j),lamp=bank[addr],mirror=bank[addr+1];
    return {lamp,mirror:shapes[mirror]};
  }).filter(path=>!path.mirror || !domains?.folded.has(path.lamp+'/'+path.mirror.i));
  const materialFaces=new Set();
  for(const s of shapes){
    const at=4*geo[44*s.i+32],surface={r:s.r,nd:bank[at+2]};
    if(s.kind===0 && !s.r && !s.contacts && (bank[at]<0 || paths.every(l=>planarSourceField(surface,l))))materialFaces.add(s.i);
  }
  return {shapes,supports,vertexTests,boxes,bundleGeometry:prepareBundleGeometry(shapes,boxes),materialFaces,chords:prepareFacetField(shapes,bank,layout,work)};
}
function viewClassificationStats(){
  return {
    splits: 0,
    charts: 0,
    planeExpressions: 0,
    solidExpressions: 0,
    fallbackExpressions: 0,
    knownDustSpans: 0,
    uncertainDustSpans: 0,
    dustRegions: 0,
    materialPrograms: 0,
    penumbraTerms: 0,
    viewMaterialSplits: 0,
    visibilityPolygonClips: 0,
    dustDepthExclusions: 0,
    dustPolygonClips: 0,
    shadowRegionClips: 0,
    materialZoneTests: 0,
    interfaceCharts: 0,
    planarGlassCharts: 0,
    interfaceLeafPairs: 0,
    interfaceRegionClips: 0,
    interiorChordPrograms: 0,
    interiorChordTests: 0,
    projectedShapes: 0,
    dielectricBundles: 0,
    bundleShapeTests: 0,
    bundleDustTests: 0,
    bundleDustPolygonClips: 0,
    bundlePolygonClips: 0,
  };
}
export function compileViewRegions(geo, bank, camera, aspect, layout, zones, phaseCache, onlyVisibility=false, pencils=false) {
  const orders=phaseCache?.sheetOrders;
  const start = performance.now(),
    shapes = orders?.shapes??sheets(geo, bank),
    view = perspective(camera, aspect);
  const mediumCells=layout && !onlyVisibility && !pencils ? mediumBundleCells(bank,layout) : [];
  const data = [],
    expressions = [],
    cache = new Map(),
    roots = new Map(),
    lights = new Map();
  const put = (...row) => {
    const i = data.length / 4;
    data.push(...row);
    return i;
  };
  const stats = viewClassificationStats();
  const sphereProgram=sphereContours(view,put,stats);
  const mediumProgram=viewMediumRegions(shapes,bank,layout,put,stats);
  put(-1, -1, 0, 0);
  const chartHeaders = shapes.map(() => put(-1, -1, 0, 0));
  const pencilHeader=pencils?put(-1,-1,0,0):-1;
  const phases=pencils?(phaseCache??={}):null;
  if(pencils)phases.pencilMedia??=pencilMedia(bank,layout);
  const phaseStart=data.length;
  const phaseTable=data.length/4;
  data[2]=phaseTable;
  if(onlyVisibility){
    data[3]=-1;
  }else if(phaseCache?.words){
    data[3]=phaseCache.lineRoot;
    if(pencils)data[4*pencilHeader]=phases.surfacePencils;
    data.length+=phaseCache.words.length;
  }else{
    const stamp=performance.now();
    const headers=shapes.map(()=>put(-1,-1,0,0));
    compileFacetChords(shapes,bank,layout,headers,put,data,stats);
    data[3]=pencils?-1:compileDustLineRegions(bank,layout,put,data);
    if(pencils){
      phases.surfacePencils=compileSegmentPencils(shapes,phases.pencilMedia,put,data,stats);
      data[4*pencilHeader]=phases.surfacePencils;
    }
    if(phaseCache)phaseCache.lineRoot=data[3];
    const groups=new Map();
    for(const s of shapes.filter(s=>[1,3,4].includes(s.kind))){
      const key=s.kind===3?'medium/'+s.medium:'surface/'+s.i;
      if(!groups.has(key))groups.set(key,[]);
      groups.get(key).push(s);
    }
    const axis=(k,sign=1)=>[0,1,2].map(i=>i===k?sign:0);
    if(!pencils)for(const group of groups.values()){
      const values=group.flatMap(s=>s.vertices);
      const box=axis(0).map((_,k)=>extent(values.map(p=>p[k])));
      const eye=box.map(([a,b])=>Math.fround((a+b)/2));
      const spread=box.map(([a,b],k)=>Math.fround(Math.max(eye[k]-a,b-eye[k])+0.0001));
      const header=put(...eye,0);put(...spread,0);
      const views=Array.from({length:6},()=>put(-1,0,0,0));
      for(const s of group)data[4*headers[s.i]]=header;
      for(const [index,at]of views.entries()){
        const k=index>>1,f=axis(k,index%2?-1:1);
        const view={eye,spread,f,r:axis((k+1)%3),v:axis((k+2)%3),domain:screen};
        data[4*at]=compileViewDust(bank,layout,view,put,data,stats,()=>[0,Infinity],group[0].kind===3?5:2);
      }
    }
    stats.phasePreparationMs=performance.now()-stamp;
    if(phaseCache)phaseCache.words=Float32Array.from(data.slice(phaseStart));
  }
  const phaseEnd=data.length;
  if(pencils)data[4*pencilHeader+1]=compileSegmentPencils(shapes,phases.pencilMedia,put,data,stats,view.eye);
  stats.phaseBytes=(phaseEnd-phaseStart)*4;
  function chart(cameraView, gate = -1, domain=screen, history=[]) {
    // A repeating unfolded line family can reference an earlier chart. For
    // an unbounded family retain the packet's full continuation when the
    // compiled float-address table approaches its allocation budget.
    if(data.length/4>2000000){stats.uncompiledViewDomains=(stats.uncompiledViewDomains??0)+1;return -1;}
    stats.projectedShapes += shapes.length;
    const objects = shapes.map((s) => project(s, cameraView));
    // A sheet which covers this region precedes every point of a body
    // separated from the virtual eye by its supporting plane. Independent
    // forward-depth bounds lose this relation at an oblique angle.
    for(const s of shapes){
      const proj=objects[s.i];if(!proj?.inverse)continue;
      const height=dot(s.n,sub(cameraView.eye,s.c));
      const tolerance=.0001*(1+Math.abs(height)+Math.max(...s.c.map(Math.abs)));
      if(Math.abs(height)<=tolerance)continue;
      proj.behind=new Set();
      for(const a of shapes){
        if(a===s || !objects[a.i])continue;
        stats.planeOrderTests=(stats.planeOrderTests??0)+1;
        const support=orders?.supports[s.i][a.i];
        if(support)stats.preparedOrderReads=(stats.preparedOrderReads??0)+1;
        if(support?(height>0?support[1]< -tolerance:support[0]>tolerance):
          a.vertices.every(p=>Math.sign(height)*dot(s.n,sub(p,s.c))< -tolerance)){
          proj.behind.add(a.i);
          stats.planeOrderExclusions=(stats.planeOrderExclusions??0)+1;
        }
      }
    }
    const near = gate >= 0 ? objects[gate]?.inverse : null;
    if (gate >= 0 && !near) return -1;
    const family=[gate,cameraView.eye,cameraView.r,cameraView.v,cameraView.f].join(':');
    for(const parent of history){
      if(parent.family!==family)continue;
      if(parent.domain.every((a,i)=>domain.every(p=>turn(a,parent.domain[(i+1)%parent.domain.length],p)>=0)))return parent.header;
    }
    const key=family+':'+domain.join();
    if (roots.has(key)) return roots.get(key);
    stats.charts++;
    if (gate >= 0) {
      stats.interfaceCharts++;
      if (shapes[gate].kind === 4) stats.planarGlassCharts++;
    }
    const interfaces=new Map();
    function record(id,poly) {
      if(id<0 || ![1,3,4].includes(shapes[id].kind) || shapes[id].r<0)return;
      if(!interfaces.has(id))interfaces.set(id,[]);
      for(const q of poly)interfaces.get(id).push(q);
    }
    const filletOverlay=flatFilletRegions(cameraView,shapes[gate],clip,put,stats);
    function leaf(owner, solid, poly, depth = 0) {
      if(depth===0){record(owner,poly);record(solid,poly);}
      let light = -1;
      const materialField=onlyVisibility && orders?.materialFaces.has(owner);
      if(depth!==5 && solid===-1 && materialField)stats.worldMaterialLeaves=(stats.worldMaterialLeaves??0)+1;
      if (!materialField && depth!==5 && zones && owner >= 0 && solid === -1 && !shapes[owner].r && shapes[owner].kind === 0) {
        const response = viewLightExpressions(shapes[owner], cameraView, poly, zones, layout.paths, stats);
        if (response?.best && depth < 4 && stats.viewMaterialSplits < 6000) {
          stats.shadowRegionClips++;
          const [a, b] = clip(poly, response.best.line);
          if (a.length >= 3 && b.length >= 3) {
            stats.viewMaterialSplits++;
            const left = leaf(owner, solid, a, depth + 1),
              right = leaf(owner, solid, b, depth + 1);
            if (left === right) return left;
            const node = put(...response.best.line, right);
            put(left, 0, 0, 0);
            return node;
          }
        }
        if (response?.nodes.some((n) => n >= 0)) {
          const key = response.nodes.join();
          if (!lights.has(key)) {
            light = data.length / 4;
            for (let i = 0; i < layout.paths; i += 4)
              put(...Array.from({ length: 4 }, (_, k) => response.nodes[i + k] ?? -1));
            stats.penumbraTerms += response.nodes.filter((n) => n >= 0 && zones[n * 4] >= 2).length;
            stats.materialPrograms++;
            lights.set(key, light);
          } else light = lights.get(key);
        }
      }
      const passive=id=>id===-1 || (id>=0 && !shapes[id].contacts && [0,2].includes(shapes[id].kind));
      const terminal=passive(owner) && (solid===-3 || solid<=-5 || passive(solid));
      const plane=owner>=0 && solid===-1 && !shapes[owner].r;
      const span=terminal && plane && depth!==5 ? mediumProgram(shapes[owner],cameraView,poly,shapes[gate]) : -1;
      const ball=gate<0 && depth!==5 && solid>=0 ? sphereProgram(shapes[owner],shapes[solid]) : -1;
      const tag = [owner, solid, light, span,ball].join();
      // Two unresolved leaves can contain different curved silhouettes.
      // Retain their separating edge until the continuation compiler assigns
      // their actual drawings.
      const shared = !onlyVisibility || owner !== -2;
      if (shared && cache.has(tag)) return cache.get(tag);
      const index = expressions.length / 4;
      expressions.push(owner, solid, ball>=0?-1-ball:terminal?2+span:0, light);
      const node = put(index, 0, 0, -1);
      if (shared) cache.set(tag, node);
      if (owner === -2) stats.fallbackExpressions++;
      else if (solid >= 0) stats.solidExpressions++;
      else if (owner >= 0) stats.planeExpressions++;
      return node;
    }
    const root = partition(
      objects.filter((o) => o && o.id !== gate),
      near,
      (owner,solid,poly)=>{
        const original=leaf(owner,solid,poly);
        const body=solid===-3?shapes[owner]:shapes[solid];
        if(!body || body.r>=0)return original;
        return filletOverlay(body,solid===-3?null:shapes[owner],poly,original,
          (id,face,patch)=>leaf(id,face,patch,5));
      },
      put,
      stats, domain, record, onlyVisibility,
    );
    const limits = (poly) => cameraDepthBounds(poly, objects, near);
    const reach =
      gate < 0 ? 0 : Math.max(...shapes[gate].vertices.map((p) => Math.hypot(...sub(p, cameraView.eye))));
    const dust = onlyVisibility || pencils?-1:compileViewDust(bank, layout, { ...cameraView, reach, domain }, put, data, stats, limits);
    const routes=shapes.map(()=>put(-1,-1,-1,0));
    const header = put(root, dust, routes[0], 0);
    roots.set(key, header);
    for(const [id,points] of interfaces){
      const s=shapes[id];
      let region=hull(points);
      if(region.length<3)continue;
      // Enclose the actual angular patch, including float32 decisions in
      // the parent classifier and projection of a previous interface.
      const pad=0.0002*(1+history.length);
      region=hull(region.flatMap(([x,y])=>[[-pad,-pad],[-pad,pad],[pad,-pad],[pad,pad]].map(([u,v])=>[x+u,y+v])));
      for(const f of [[1,0,1],[-1,0,1],[0,1,1],[0,-1,1]])region=clip(region,f)[1];
      if(region.length<3)continue;
      if(s.kind===3){
        const outline=objects[id]?.edges??[];
        for(const l of outline)region=clip(region,[l[0],l[1],l[2]+pad])[1];
        if(region.length<3 || !(s.eta>0))continue;
        const expr=(a,b)=>leaf(a,b,region,5);
        const dustFor=mode=>{
          if(onlyVisibility || pencils)return -1;
          const result=compileBundleDust({cells:mediumCells,gate:s,view:cameraView,eta:s.eta,mode,domain:region,put,clip,stats});
          for(const [at,root] of result.roots)data[4*at]=root;
          return result.head;
        };
        const bundle=(mode)=>{
          stats.dielectricBundles++;
          const root=compileDielectricView({shapes,gate:s,view:cameraView,eta:s.eta,mode,domain:region,orders,
            put,clip,makeLeaf:expr,stats});
          return put(root,-1,-1,0);
        };
        const base=4*routes[id];
        data[base]=bundle('reflect');
        if(s.r===0){
          data[base+1]=bundle('transmit');
        }else if(data[4*chartHeaders[id]+2]>0){
          const chord=expr(id,data[4*chartHeaders[id]+3]);
          const onward=shapes.map(()=>put(-1,-1,-1,0));
          const outer=bundle('exit');
          data[4*onward[id]+1]=outer;
          data[4*onward[id]+3]=2;
          data[base+1]=put(chord,dustFor('enter'),onward[0],0);
          data[base+3]=1;
        }
        if(!onlyVisibility)data[base+2]=composeInterfaceRegions(data,expressions,data[base],data[base+1],region,put,stats);
        continue;
      }
      const mirror={eye:add(s.c,reflect(sub(cameraView.eye,s.c),s.n)),r:reflect(cameraView.r,s.n),
        v:reflect(cameraView.v,s.n),f:reflect(cameraView.f,s.n)};
      const next=[...history,{family,domain,header}];
      const child=v=>chart(v,id,region,next);
      const base=4*routes[id];
      data[base]=child(mirror);
      if(s.kind===4){data[base+1]=child(cameraView);
        if(!onlyVisibility)data[base+2]=composeInterfaceRegions(data,expressions,data[base],data[base+1],region,put,stats);}
      if(gate<0){data[4*chartHeaders[id]]=data[base];data[4*chartHeaders[id]+1]=data[base+1];}
    }
    return header;
  }
  // An inward chord from a spherical dielectric stays inside the ball to
  // its next boundary. Retain every overlapping or touching neighbour.
  for (const s of shapes) {
    if (s.r <= 0 || s.kind !== 3) continue;
    stats.interiorChordTests += shapes.length - 1;
    const padding = 1e-4 * Math.max(1, s.r, ...s.c.map(Math.abs));
    const near = shapes.filter(
      (t) =>
        t !== s &&
        [0, 1, 2].every((k) => {
          const [lo, hi] = extent(t.vertices.map((v) => v[k]));
          return lo <= s.c[k] + s.r + padding && hi >= s.c[k] - s.r - padding;
        }),
    );
    if (near.length > 1) continue;
    stats.interiorChordPrograms++;
    const h = 4 * chartHeaders[s.i];
    data[h + 2] = 1;
    data[h + 3] = near[0]?.i ?? -1;
  }
  const first = chart(view);
  data[0] = first;
  data[1] = data.length / 4;
  const regions=new Float32Array(data.length);
  regions.set(data.slice(0,phaseStart));
  regions.set(phaseCache?.words??data.slice(phaseStart,phaseEnd),phaseStart);
  regions.set(data.slice(phaseEnd),phaseEnd);
  const programs=Float32Array.from(expressions);
  const raster=prepareViewRaster(regions,programs,first,shapes);stats.visibleRegionPolygons=raster.length;
  const words = new Float32Array(regions.length + programs.length);
  words.set(regions);
  words.set(programs, regions.length);
  return {
    words,
    regions,
    programs,raster,
    phaseStart,phaseEnd,
    stats: {
      ...stats,
      expressions: expressions.length / 4,
      bytes: words.byteLength,
      ms: performance.now() - start,
    },
  };
}

export function viewRegionShader(source) {
  const first = source.match(/fn first\(p:vec3f,d:vec3f,owner:i32\)->Hit\{[\s\S]*?\n\}/)?.[0];
  const count = first?.match(/for\(var i=0;i<(\d+);i\+\+\)\{/)?.[1];
  if (
    !count ||
    ![
      'fn cameraTileStamp()',
      'var L=radiance(view.eye.xyz,d);',
      'struct Branch {p:vec3f,d:vec3f,w:vec3f,owner:i32}',
      'let h=first(q.p,q.d,q.owner);',
      'stack[pending]=Branch(q.p,ld,lw,h.id);',
      'Branch(eye,dir,vec3f(1),-1)',
    ].every((marker) => source.includes(marker))
  )
    return source;
  const search = first
    .replace('fn first(', 'fn firstRange(')
    .replace('owner:i32)', 'owner:i32,low:i32,high:i32)')
    .replace(
      'for(var i=0;i<' + count + ';i++){',
      `let pair=low<0;
      for(var j=select(low,0,pair);j<select(high,2,pair);j++){
        let i=select(j,select(-low-1,high,j==1),pair);`,
    );
  let s = source.replace(
    first,
    search +
      `
    fn first(p:vec3f,d:vec3f,owner:i32)->Hit{return firstRange(p,d,owner,0,${count});}
    @group(0) @binding(5) var<storage,read> viewRegions:array<vec4f>;
    fn viewExpression(uv:vec2f,root:i32)->vec2i{
      terminalSpan=-1;viewTerminal=false;viewLightProgram=-1;if(root<0){return vec2i(-2,-1);}var node=i32(viewRegions[root].x);
      loop{
        let row=viewRegions[node];
        if(row.w<0.){let expr=vec4i(viewRegions[i32(viewRegions[0].y+row.x)]);viewLightOwner=expr.x;viewLightProgram=expr.w;viewTerminal=expr.z>0;terminalSpan=expr.z-2;if(expr.z<0){return sphereRegion(expr,uv);}return expr.xy;}
        node=select(i32(viewRegions[node+1].x),i32(row.w),dot(row.xyz,vec3f(uv,1))>=0.);
      }
      return vec2i(-2,-1);
    }
    fn regionHit(p:vec3f,d:vec3f,owner:i32,expression:vec2i)->Hit{
      let id=expression.x;let other=expression.y;
      ${source.includes('fn bodyNormal(')?flatFilletHit:''}
      if(other== -4){
        let s=shapes[id];let off=p-s.center.xyz;let k=cross(off,d);
        let t=-sqrt(s.center.w*s.center.w-dot(k,k))-dot(off,d);
        let n=normalize(p+d*t-s.center.xyz);
        return Hit(id,t,n,i32(dot(n,d)>0));
      }
      if(id== -1){
        if(owner>=0 && shapes[max(0,owner)].pad0.y!=0.){return firstRange(p,d,owner,0,0);}
        return Hit(-1,inf,vec3f(0),0);
      }
      if(id>=0 && other== -3){return firstRange(p,d,owner,id,id+1);}
      if(id<0){return first(p,d,owner);}
      if(other>=0){return firstRange(p,d,owner,-1-min(id,other),max(id,other));}
      let shape=shapes[id];
      if(shape.center.w==0. && shape.pad0.y==0. && (owner<0 || shapes[max(0,owner)].pad0.y==0.)){
        let n=shape.normal.xyz;let den=dot(n,d);let t=dot(n,shape.center.xyz-p)/den;
        if(t>eps && abs(den)>1e-9){return Hit(id,t,n,i32(den>0.));}
        return first(p,d,owner);
      }
      return firstRange(p,d,owner,id,id+1);
    }
    fn filmPosition(pixel:vec2u,off:vec2f)->vec2f{return 2.*(vec2f(pixel)+.5+off)/vec2f(view.size.xy)-1.;}
    var<private> terminalSpan:i32;var<private> cameraFirstHit:Hit;var<private> viewTerminal:bool;var<private> viewLightOwner:i32;var<private> viewLightProgram:i32;var<private> filmUV:vec2f;var<private> hasViewProgram:bool;`,
  );
  s = s
    .replace('@workgroup_size(4,4) fn cameraSamples', '@workgroup_size(4,CAMERA_SAMPLE_Y) fn cameraSamples')
    .replace(
      '@compute @workgroup_size(4,4) fn classifyCameraPixel',
      'override CAMERA_SAMPLE_Y:u32=4u;\n@compute @workgroup_size(4,4) fn classifyCameraPixel',
    )
    .replace(
      /(fn classifyCameraPixel[\s\S]*?)let h=first\(view.eye.xyz,d,-1\);/,
      '$1let h=regionHit(view.eye.xyz,d,-1,viewExpression(filmPosition(pixel,v),i32(viewRegions[0].x)));',
    )
    .replace(
      'var L=radiance(view.eye.xyz,d);',
      'hasViewProgram=true;filmUV=filmPosition(pixel,off);var L=radiance(view.eye.xyz,d);',
    )
    .replace(
      'struct Branch {p:vec3f,d:vec3f,w:vec3f,owner:i32}',
      'struct Branch {p:vec3f,d:vec3f,w:vec3f,owner:i32,chart:i32}',
    )
    .replace(
      'Branch(eye,dir,vec3f(1),-1)',
      'Branch(eye,dir,vec3f(1),-1,select(-1,i32(viewRegions[0].x),hasViewProgram))',
    )
    .replace(
      'let h=first(q.p,q.d,q.owner);',
      `let primary=q.owner<0 && hasViewProgram;
      let beam=q.chart;var drawing=viewExpression(filmUV,beam);
      if(beam<0 && q.owner>=0){
        let shape=shapes[q.owner];let prog=viewRegions[1+q.owner].zw;
        if(prog.x>0. && dot(q.p-shape.center.xyz,q.d)< -eps &&
          abs(distance(q.p,shape.center.xyz)-shape.center.w)<1e-5*max(1.,shape.center.w)){
          drawing=vec2i(q.owner,i32(prog.y));
        }
      }
      facetMedia=-1;
      if(drawing.x== -2 && q.owner>=0){
        let exit=facetExit(q.p,q.d,q.owner);if(exit>=0){drawing=vec2i(exit,-1);}
      }
      let h=regionHit(q.p,q.d,q.owner,drawing);if(primary){cameraFirstHit=h;}q.chart=-1;`,
    )
    .replace(
      'q.w*=mat.xyz;q.d=reflect(q.d,h.n);',
      'q.w*=mat.xyz;q.d=reflect(q.d,h.n);if(beam>=0 && viewRegions[beam].z>=0.){q.chart=i32(viewRegions[i32(viewRegions[beam].z)+h.id].x);}',
    )
    .replace(
      'let smallR=max(rw.x',
      'var roots=vec2i(-1);if(beam>=0 && viewRegions[beam].z>=0.){roots=vec2i(viewRegions[i32(viewRegions[beam].z)+h.id].xy);}let smallR=max(rw.x',
    )
    .replace(
      'stack[pending]=Branch(q.p,ld,lw,h.id);pending++;q.w=sw;q.d=sd;',
      'stack[pending]=Branch(q.p,ld,lw,h.id,select(roots.x,roots.y,smallR));pending++;q.w=sw;q.d=sd;q.chart=select(roots.y,roots.x,smallR);',
    )
    .replace(
      '}else{q.w=lw;q.d=ld;}\n      }\n      else if(kind==3)',
      '}else{q.w=lw;q.d=ld;q.chart=select(roots.x,roots.y,smallR);}\n      }\n      else if(kind==3)',
    )
    .replace(
      'let hit=first(p,d,-1);',
      'var hit:Hit;if(hasViewProgram){hit=cameraFirstHit;}else{hit=first(p,d,-1);}',
    )
    .replaceAll('Branch(q.p,ld,lw,h.id)', 'Branch(q.p,ld,lw,h.id,-1)');
  // The auxiliary fragment entry is not used by the checked camera projector.
  // Its callers cannot supply a continuous film position.
  s=terminalPaneShader(viewDustShader(s));
  s=s.replace('else if(kind==3){', `else if(kind==3){
        var roots=vec2i(-1);
        if(beam>=0 && viewRegions[beam].z>=0.){
          let entry=vec4i(viewRegions[i32(viewRegions[beam].z)+h.id]);
          if(entry.w==0 || entry.w==h.side+1){roots=entry.xy;}
        }`)
    .replace('q.d=reflected;\n        }','q.d=reflected;q.chart=roots.x;\n        }')
    .replace('Branch(q.p,ld,lw,h.id,-1,-2,-1);pending++;}', 'Branch(q.p,ld,lw,h.id,select(roots.x,roots.y,R<=T),-2,-1);pending++;}')
    .replace('q.w=sw;q.d=sd;\n', 'q.w=sw;q.d=sd;q.chart=select(roots.y,roots.x,R<=T);\n')
    .replace('}else{q.w=lw;q.d=ld;}\n        }', '}else{q.w=lw;q.d=ld;q.chart=select(roots.x,roots.y,R<=T); }\n        }');
  return directionalWeights(terminalProjection(composedInterfaceShader(s)+facetChordShader+sphereContourWGSL));
}

export function residentViewRegions(device, layout, displaced,domains,pencils=false) {
  const allocate = (size) =>
    device.createBuffer({ size, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC });
  const hash = async (words) =>
    Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256', words)), (b) =>
      b.toString(16).padStart(2, '0'),
    ).join('');
  let phaseCache={},phaseResident,raster,materialLoad;
  let materialBuffer=displaced?allocate(16):null,materialOwner,materialBytes=0,materialIdentity;
  let buffer = allocate(16),
    geometry,
    bank,
    key,
    table,
    identity;
  const stats = { viewRegionBuilds: 0, viewRegionUploads: 0, viewUploadBytes:0, phaseUploads:0, phaseCopyBytes:0 };
  let priorRegionField,materialBindingChanged=false;
  function uploadMaterial(segments,total){
    const limit=device.limits.maxStorageBufferBindingSize;
    if(total>limit)throw Error('Material field exceeds device storage limit: '+total);
    const grow=materialBuffer.size<total;
    const keep=materialOwner===phaseCache;
    if(grow){
      const next=allocate(Math.min(limit,Math.min(2**Math.ceil(Math.log2(total)),Math.ceil(total/(32*1024*1024))*32*1024*1024)));
      if(keep && materialBytes){
        const e=device.createCommandEncoder();e.copyBufferToBuffer(materialBuffer,0,next,0,materialBytes);
        device.queue.submit([e.finish()]);stats.materialCopyBytes=(stats.materialCopyBytes??0)+materialBytes;
      }
      materialBuffer.destroy();materialBuffer=next;materialBindingChanged=true;
    }
    const offset=keep?materialBytes:0;
    if(total>offset){
      for(const {offset:start,words} of segments){
        const skip=Math.max(0,offset-start);
        if(words.byteLength<=skip)continue;
        device.queue.writeBuffer(materialBuffer,start+skip,words.buffer,words.byteOffset+skip,words.byteLength-skip);
        stats.materialUploadBytes=(stats.materialUploadBytes??0)+words.byteLength-skip;
      }
      materialIdentity=segments.length===1?hash(segments[0].words):Promise.all(segments.map(async ({offset,words})=>
        [offset,words.byteLength,await hash(words)])).then(directory=>hash(new TextEncoder().encode(JSON.stringify(directory))));
    }
    if(!total && !keep)materialIdentity=hash(new Uint8Array());
    materialOwner=phaseCache;materialBytes=total;
    return grow;
  }
  function publishWindows(){
    if(!phaseCache.receiverWindows?.terms.size || !device.queue)return;
    const segments=materialSegments(phaseCache.materialApertures),last=segments.at(-1);
    uploadMaterial(segments,last.offset+last.words.byteLength);
  }
  // Only these two immutable BSP arrays cross the classification checkpoint.
  // The downstream overlays and drawing expressions have their own lifetimes.
  // Retain at most two small classifications per frozen scene and zone table.
  function classify(camera,aspect,zones,cameraKey){
    if(!displaced || pencils)return compileViewRegions(geometry,bank,camera,aspect,layout,zones,phaseCache,Boolean(displaced),pencils);
    let views=phaseCache.visibilityViews;
    if(!views || views.zones!==zones)views=phaseCache.visibilityViews={zones,recent:[]};
    const index=views.recent.findIndex(v=>v.key===cameraKey);
    if(index>=0){
      const [hit]=views.recent.splice(index,1);views.recent.push(hit);
      return {regions:hit.regions,programs:hit.programs,stats:{...viewClassificationStats(),reusedViewClassification:1,
        bytes:hit.regions.byteLength+hit.programs.byteLength,expressions:hit.programs.length/4}};
    }
    const result=compileViewRegions(geometry,bank,camera,aspect,layout,zones,phaseCache,true);
    const {regions,programs}=result;
    if(regions.byteLength+programs.byteLength<=1024*1024){
      if(views.recent.length===2)views.recent.shift();
      views.recent.push({key:cameraKey,regions,programs});
    }
    return result;
  }
  function invalidateField(){
    priorRegionField=phaseCache.regionTransport??priorRegionField;
    phaseCache={};key=null;materialLoad=undefined;
    for(const name of ['Digest','Bytes','Charts','Error','Ms'])delete stats['materialPackage'+name];
  }
  return {
    stats,
    get raster(){return raster;},
    get materialBuffer(){return materialBuffer;},
    get buffer() {
      return buffer;
    },
    get identity() {
      return identity;
    },
    prepareRegionField(authoredScene,frozenMemberships){
      if(!displaced)return;
      if(phaseCache.regionTransport && authoredScene!==phaseCache.authoredScene)invalidateField();
      phaseCache.authoredScene=authoredScene;phaseCache.materialLimit=device.limits?.maxStorageBufferBindingSize;
      if(phaseCache.regionTransport)return phaseCache.regionTransport;
      const work={};
      if(frozenMemberships){
        // Only RGB rows were written. The tetrahedron planes, grid and
        // row addresses defining every membership are identical.
        phaseCache.donorPartitions=frozenMemberships.partitions;
        phaseCache.donorReady=frozenMemberships.ready;
        work.reusedDonorPartitions=phaseCache.donorPartitions.size;
      }else phaseCache.donorReady=prepareDonorMemberships(device,bank,layout,phaseCache,work).catch(error=>{
        work.donorPreparationFallback=String(error);
      });
      phaseCache.sheetOrders??=prepareSheetOrders(geometry,bank,layout,work,domains);
      const field=prepareWholeRegionField(geometry,bank,layout,displaced,phaseCache,work,priorRegionField,domains);
      field.sheetOrders=phaseCache.sheetOrders;field.donorPartitions=phaseCache.donorPartitions??=new Map();
      publishWindows();stats.regionFieldSetup=work;priorRegionField=undefined;return field;
    },
    get regionField(){return phaseCache.regionTransport;},
    get fieldReady(){return phaseCache.donorReady;},
    get packetWords(){return {geo:geometry,bank};},
    installMaterial(field,program,zoneIdentity){
      const owner=phaseCache,start=performance.now();
      materialLoad=zoneIdentity.then(({zoneTableSHA256})=>loadMaterialPackage(field,program,zoneTableSHA256,
        device.limits.maxStorageBufferBindingSize)).then(material=>{
        if(owner!==phaseCache)return;
        if(material){
          owner.materialApertures=material;
          if(owner.regionTransport)owner.regionTransport.receiverDrawings=owner.receiverWindows?.publish(material)?.drawings;
          materialOwner=undefined;publishWindows();
          stats.materialPackageDigest=material.digest;
          stats.materialPackageBytes=material.bytes??material.store.data.byteLength;stats.materialPackageCharts=material.roots.size;
        }
      }).catch(error=>{
        if(owner===phaseCache)stats.materialPackageError=String(error);
      }).finally(()=>{
        if(owner===phaseCache){stats.materialPackageMs=performance.now()-start;materialLoad=undefined;}
      });
    },
    get materialReady(){return materialLoad;},
    writeGeometry(start, words, length) {
      if (!geometry || geometry.length !== length) geometry = new Float32Array(length);
      geometry.set(words, start);
      invalidateField();
    },
    writeBank(start, words, length) {
      if (!bank || bank.length !== length) {
        const next = new Float32Array(length);
        if (bank) next.set(bank.subarray(0, length));
        bank = next;
      }
      bank.set(words, start);
      invalidateField();
    },
    prepare(camera, aspect, zones) {
      const cameraKey = [...camera.position, camera.yaw, camera.pitch, camera.fov, aspect].join();
      if (key === cameraKey && table === zones) {
        if(displaced)stats.poseOpticalOperations={};
        return false;
      }
      const result = classify(camera,aspect,zones,cameraKey);
      if(displaced){
        const shapes=phaseCache.sheetOrders?.shapes??sheets(geometry,bank);
        const partitions=wholeViewRaster(result.regions,result.programs,result.regions[0],shapes);
        const primary=wholeViewRaster(result.regions,result.programs,result.regions[0],shapes,false);
        const whole=compileWholeView(geometry,bank,layout,displaced,camera,aspect,partitions,zones,domains,primary,phaseCache,true);
        uploadMaterial(whole.materialSegments,whole.stats.fieldMaterialBytes);
        const pose=whole.pose;
        if(pose.bytes>device.limits.maxStorageBufferBindingSize)
          throw Error('Prepared drawing expressions need '+pose.bytes+' bytes, device storage binding allows '+device.limits.maxStorageBufferBindingSize);
        raster={layers:whole.layers,layerPrograms:whole.stats.layerPrograms};const resized=buffer.size<pose.bytes;
        if(resized){buffer.destroy();buffer=allocate(pose.bytes);}
        if(whole.pairPreparation)Object.assign(raster,{pairPreparation:whole.pairPreparation,expressionBuffer:buffer});
        for(const {offset,words} of pose.segments){
          for(let i=0;i<words.byteLength;i+=16*1024*1024){
            device.queue.writeBuffer(buffer,offset+i,words.buffer,words.byteOffset+i,Math.min(16*1024*1024,words.byteLength-i));
          }
          stats.viewUploadBytes+=words.byteLength;
        }
        const poseIdentity=(async()=>{
          if(pose.segments.length===1)return hash(pose.segments[0].words);
          const directory=[];
          for(const {offset,words} of pose.segments)directory.push([offset,words.byteLength,await hash(words)]);
          return hash(new TextEncoder().encode(JSON.stringify(directory)));
        })();
        identity=Promise.all([hash(result.regions),poseIdentity,hash(rasterGeometryWords(whole.regions)),...whole.layers.map(hash),materialIdentity])
          .then(([viewRegionSHA256,viewExpressionsSHA256,rasterPolygonSHA256,regionMeshSHA256,dustMeshSHA256,reflectedDustSHA256,transmittedDustSHA256,exteriorDustSHA256,materialExpressionsSHA256])=>
            ({viewRegionSHA256,viewExpressionsSHA256,viewOperandsSHA256:viewExpressionsSHA256,rasterPolygonSHA256,regionMeshSHA256,dustMeshSHA256,reflectedDustSHA256,transmittedDustSHA256,exteriorDustSHA256,materialExpressionsSHA256}));
        stats.viewRegionBuilds++;stats.viewRegionUploads++;
        stats.viewRegionGeometry=result.stats;stats.regionPreparationMs=whole.timings;stats.wholeView=whole.stats;stats.poseOpticalOperations=whole.stats;
        key=cameraKey;table=zones;const rebind=resized || materialBindingChanged;materialBindingChanged=false;return rebind;
      }
      raster=result.raster;
      const resized = buffer.size < result.words.byteLength;
      const reuse=phaseResident===phaseCache;
      const front=4*result.phaseStart,back=4*result.phaseEnd;
      if (resized) {
        const next=allocate(Math.min(device.limits.maxStorageBufferBindingSize,2**Math.ceil(Math.log2(result.words.byteLength))));
        if(reuse && back>front){
          const e=device.createCommandEncoder();e.copyBufferToBuffer(buffer,front,next,front,back-front);device.queue.submit([e.finish()]);
          stats.phaseCopyBytes+=back-front;
        }
        buffer.destroy();buffer=next;
      }
      if(reuse){
        device.queue.writeBuffer(buffer,0,result.words.buffer,0,front);
        device.queue.writeBuffer(buffer,back,result.words.buffer,back);
        stats.viewUploadBytes+=front+result.words.byteLength-back;
      }else{
        device.queue.writeBuffer(buffer,0,result.words);
        stats.viewUploadBytes+=result.words.byteLength;stats.phaseUploads++;phaseResident=phaseCache;
      }
      identity = Promise.all([hash(result.regions), hash(result.words),hash(result.programs),hash(rasterGeometryWords(raster))]).then(
        ([viewRegionSHA256,viewExpressionsSHA256,viewOperandsSHA256,rasterPolygonSHA256]) =>
          ({viewRegionSHA256,viewExpressionsSHA256,viewOperandsSHA256,rasterPolygonSHA256}),
      );
      key = cameraKey;
      table = zones;
      stats.viewRegionBuilds++;
      stats.viewRegionUploads++;
      stats.viewRegionGeometry = result.stats;
      return resized;
    },
  };
}
