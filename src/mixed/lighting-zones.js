import {compileGateSupport,gateSupportShader} from './gate-support-regions.js';
import {compileSourceMediumRegions,sourceMediumShader} from './source-medium-regions.js';
import {compileSourceHorizons,horizonLookup,prepareSourceHorizons} from './source-horizons.js';
import {sheetCoverLayout,compileSheetCovers,sheetCoverShader} from './sheet-cover-zones.js';
import {compileGateSections,gateSectionShader} from './gate-sections.js';
import {compilePortalHullTerms,portalHullShader} from './portal-hull-terms.js';
import {mediumIntervalLayout,compileIntervalIndices,sharedMediumIntervals} from './medium-intervals.js';
import {compilePortalPolygons, portalPolygonShader} from './portal-polygons.js';
import {shadowPairDomains} from './shadow-pair-domains.js';
// A chart is in two world coordinates on an opaque planar receiver. Projecting
// the finite source's corners through the blocker vertices bounds its support.
// Inside a penumbra, source-corner/edge planes determine the ordered vertices
// of the visible polygon. Neither construction takes a camera or an image size.
const add = (a, b) => a.map((x, i) => x + b[i]),
  sub = (a, b) => a.map((x, i) => x - b[i]);
const mul = (a, s) => a.map((x) => x * s),
  dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0);
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const det = (a, b, c) => (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
const square = [
  [-1, -1],
  [1, -1],
  [1, 1],
  [-1, 1],
];
const empty = { mode: 'empty' },
  full = { mode: 'full' },
  unknown = { mode: 'unknown' };
const zero = { expression: 0 },
  clear = { expression: 1 },
  fallback = { expression: -1 };
const f3 = (v) => Array.from(v);
export function hull2(points) {
  const pts = [...points].sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  function half(list) {
    const s = [];
    for (const p of list) {
      while (s.length >= 2 && det(s.at(-2), s.at(-1), p) <= 0) s.pop();
      s.push(p);
    }
    return s.slice(0, -1);
  }
  return [...half(pts), ...half(pts.reverse())];
}
function edgeLines(poly) {
  return poly.map((p, i) => {
    const q = poly[(i + 1) % poly.length],
      x = p[1] - q[1],
      y = q[0] - p[0],
      len = Math.hypot(x, y);
    return [x / len, y / len, -(x * p[0] + y * p[1]) / len];
  });
}
const distance = (line, p) => line[0] * p[0] + line[1] * p[1] + line[2];
function interval(line, poly) {
  let low = Infinity,
    high = -Infinity;
  for (const p of poly) {
    const x = distance(line, p);
    low = Math.min(low, x);
    high = Math.max(high, x);
  }
  return [low, high];
}
// Preparation is synchronous. Keep an optional receipt at the underlying
// operations so new work caused by a later optical edit can be distinguished
// from merely projecting a resident field.
let preparationAudit;
function clip(poly, line, positive) {
  if (preparationAudit) preparationAudit.receiverCellClips++;
  const out = [];
  for (let i = 0; i < poly.length; i++) {
    const p = poly[i],
      q = poly[(i + 1) % poly.length],
      a = distance(line, p),
      b = distance(line, q);
    if (positive ? a >= 0 : a <= 0) out.push(p);
    if (a * b < 0) out.push(p.map((v, j) => v + ((q[j] - v) * a) / (a - b)));
  }
  return out;
}
export function lightingShape(geo, bank, i) {
  const s = geo.subarray(i * 44, (i + 1) * 44),
    read = (k) => f3(s.subarray(k, k + 3));
  const c = read(0),
    r = s[3],
    n = read(4),
    v = [8, 12, 16, 20].map(read);
  let vertices = v,
    faces,
    faceStart,
    edges;
  if (r < 0) {
    const addr = 4 * bank[4 * s[40]],
      [start, faceCount, edgeStart, edgeCount] = bank.slice(addr, addr + 4);
    faceStart = start;
    faces = Array.from({ length: faceCount }, (_, j) =>
      f3(bank.subarray(4 * (faceStart + j), 4 * (faceStart + j + 1))),
    );
    edges = Array.from({ length: edgeCount }, (_, j) => {
      const at = 4 * (edgeStart + 2 * j);
      return {
        a: f3(bank.subarray(at, at + 3)),
        b: f3(bank.subarray(at + 4, at + 7)),
        left: bank[at + 3],
        right: bank[at + 7],
        address: at / 4,
      };
    });
    vertices = [...new Map(edges.flatMap((e) => [e.a, e.b]).map((v) => [v.join(','), v])).values()];
  } else if (r > 0) {
    vertices = Array.from({ length: 8 }, (_, j) => c.map((x, k) => x + ((j >> k) & 1 ? 1 : -1) * r));
  }
  const lo = c.map((_, k) => Math.min(...vertices.map((p) => p[k]))),
    hi = c.map((_, k) => Math.max(...vertices.map((p) => p[k])));
  return {
    i,
    c,
    r,
    n,
    v,
    vertices,
    lo,
    hi,
    faces,
    faceStart,
    edges,
    kind: s[7],
    emissive: bank.subarray(4*s[27],4*s[27]+3).some(x=>x>0),
    nd: bank[4 * s[32] + 2],
    gateTable: s[38],
  };
}
function emitter(s) {
  const u = mul(sub(s.v[1], s.v[0]).map(Math.fround), 0.5),
    v = mul(sub(s.v[3], s.v[0]).map(Math.fround), 0.5);
  return { c: s.c, u, v, id: s.i, points: square.map(([x, y]) => add(s.c, add(mul(u, x), mul(v, y)))) };
}
function chartFor(s, l, portal = false) {
  if (s.r || s.kind !== 0 || s.nd !== 1) return null;
  const axis = s.n.findIndex(
    (x, k) =>
      Math.abs(x) === 1 && s.n.every((v, j) => j === k || v === 0) && s.v.every((p) => p[k] === s.c[k]),
  );
  if (axis < 0) return null;
  const a = (axis + 1) % 3,
    b = (axis + 2) % 3,
    plane = s.c[axis],
    uv = (p) => [p[a], p[b]];
  if (!s.v.every((p) => (p[a] === s.lo[a] || p[a] === s.hi[a]) && (p[b] === s.lo[b] || p[b] === s.hi[b])))
    return null;
  const poly = hull2(s.v.map(uv));
  if (poly.length !== 4) return null;
  const sep = l.points.map((p) => p[axis] - plane);
  const near = Math.min(...sep.map(Math.abs));
  if (Math.min(...sep) * Math.max(...sep) <= 0 || near <= (portal ? 0.002 : 8 * (Math.hypot(...l.u) + Math.hypot(...l.v))))
    return null;
  const pad = 0.0002 * Math.max(1, ...s.lo.map(Math.abs), ...s.hi.map(Math.abs));
  const line = (normal, at) => {
    const x = normal[a],
      y = normal[b],
      z = normal[axis] * (plane - at[axis]) - x * at[a] - y * at[b];
    const norm = Math.hypot(x, y);
    return norm > 1e-16 ? [x / norm, y / norm, z / norm] : [0, 0, z];
  };
  return { axis, a, b, plane, uv, poly, pad, line, s, l, side: Math.sign(sep[0]) };
}
// Signed depths and projected support for a convex body. The outer polygon
// encloses every finite-source projection. A single convex body's umbra is
// the intersection of its projections from the four source corners.
function shadow(chart, s) {
  if (preparationAudit) preparationAudit.shadowSupportConstructions++;
  const { axis, plane, side, uv, l, pad } = chart;
  const depth = s.vertices.map((p) => (p[axis] - plane) * side);
  const qdepth = l.points.map((p) => (p[axis] - plane) * side);
  const bounds = l.points.map((p) => p);
  if (
    s.lo.some(
      (x, k) =>
        x > Math.max(chart.s.hi[k], ...bounds.map((p) => p[k])) + pad ||
        s.hi[k] < Math.min(chart.s.lo[k], ...bounds.map((p) => p[k])) - pad,
    )
  )
    return { fixed: empty };
  if (Math.max(...depth) < -pad || Math.min(...depth) > Math.max(...qdepth) + pad) return { fixed: empty };
  if (!s.r && s.n.every((v, k) => Math.abs(v) === Math.abs(chart.s.n[k])) && s.c[axis] === plane)
    return { fixed: empty };
  if (Math.max(...depth) >= Math.min(...qdepth) - pad) return { body: s };
  const points = l.points.map((q) =>
    hull2(
      s.vertices.map((v) => {
        const t = (plane - q[axis]) / (v[axis] - q[axis]);
        return uv(add(q, mul(sub(v, q), t)));
      }),
    ),
  );
  if (points.some((p) => p.length < 3)) return { body: s };
  return {
    body: s,
    outer: edgeLines(hull2(points.flat())),
    inner: !s.r || s.r < 0 ? (Math.min(...depth) >= -1e-7 ? points.flatMap(edgeLines) : []) : [],
  };
}
function chooseSplit(list, line, poly, guard) {
  // Store the exact float32 line used by the device, and split with those
  // words on the host. Leave a guard around every uncertain decision.
  for (const shift of [guard, -guard]) {
    const f = [line[0], line[1], line[2] - shift].map(Math.fround);
    const [lo, hi] = interval(f, poly);
    if (lo < -guard * 0.03 && hi > guard * 0.03) {
      const score = Math.min(-lo, hi) / Math.max(-lo, hi);
      if (!list.best || score > list.best.score) list.best = { f, score };
    }
  }
}
function footprint(projected, chart, poly, cuts) {
  if (preparationAudit) preparationAudit.lightingBlockerTests++;
  if (projected.fixed) return projected.fixed;
  const { body: s, outer, inner } = projected,
    { pad, l } = chart;
  if (outer) {
    let complete = Boolean(inner?.length);
    for (const f of outer) {
      const [lo, hi] = interval(f, poly);
      if (hi < -pad) return empty;
      if (lo < pad) chooseSplit(cuts, f, poly, 2 * pad);
    }
    for (const f of inner ?? []) {
      const [lo, hi] = interval(f, poly);
      if (lo <= pad) complete = false;
      if (hi > -pad && lo < pad) chooseSplit(cuts, f, poly, 2 * pad);
    }
    if (complete) return full;
  }
  if (s.r > 0) return unknown;
  // Identify the original shader's active silhouette edges over the chart.
  const edges = [];
  if (s.r < 0) {
    let flags = 0,
      uncertain = false;
    for (let i = 0; i < s.faces.length; i++) {
      const face = s.faces[i],
        n = face.slice(0, 3),
        f = chart.line(n, mul(n, face[3] / dot(n, n)));
      const [lo, hi] = interval(f, poly);
      if (hi < -pad) continue;
      if (lo <= pad) {
        chooseSplit(cuts, f, poly, 2 * pad);
        uncertain = true;
        continue;
      }
      flags |= 1 << i;
      const depths = l.points.map((q) => face[3] - dot(n, q));
      if (Math.max(...depths) < -0.001) return empty;
      if (Math.min(...depths) < 0.001) uncertain = true;
    }
    if (uncertain) return unknown;
    for (const e of s.edges) {
      const sign = ((flags >>> e.right) & 1) - ((flags >>> e.left) & 1);
      if (sign) edges.push({ ...e, sign, kind: 1 });
    }
  } else {
    const f = chart.line(s.n, s.c),
      [lo, hi] = interval(f, poly);
    if (lo <= pad && hi >= -pad) {
      chooseSplit(cuts, f, poly, 2 * pad);
      return unknown;
    }
    const sign = hi < 0 ? 1 : -1;
    const depths = l.points.map((q) => sign * dot(s.n, sub(q, s.c)));
    if (Math.max(...depths) < -0.001) return empty;
    if (Math.min(...depths) < 0.001) return unknown;
    for (let j = 0; j < 4; j++)
      edges.push({ a: s.v[j], b: s.v[(j + 1) % 4], sign, kind: 0, address: 4 * s.i + j });
  }
  let partial,
    ambiguous = false;
  for (const e of edges) {
    let mask = 0,
      uncertain = false;
    for (let j = 0; j < 4; j++) {
      const normal = mul(cross(sub(e.b, e.a), sub(l.points[j], e.a)), -e.sign);
      const f = chart.line(normal, e.a),
        [lo, hi] = interval(f, poly);
      if (lo > pad) {
        mask |= 1 << j;
        continue;
      }
      if (hi < -pad) continue;
      uncertain = true;
      chooseSplit(cuts, f, poly, 2 * pad);
    }
    if (!uncertain && !mask) return empty;
    if (uncertain) {
      ambiguous = true;
      continue;
    }
    if (mask !== 15) {
      if (partial) ambiguous = true;
      partial = { mode: 'partial', kind: e.kind, address: e.address, sign: e.sign, mask };
    }
  }
  return ambiguous ? unknown : (partial ?? full);
}
// Every transmitted ray must cross the pane. The intersection of a
// body's four projections from the pane corners encloses no light from
// the pane. This zero also holds for a broad emitter beyond it.
function portalShadow(chart, body) {
  const { axis, plane, side, pad, l } = chart;
  const near = Math.min(...l.points.map(q=>(q[axis]-plane)*side));
  if (body.vertices.some(v=>{
    const depth=(v[axis]-plane)*side;
    return depth<=pad || depth>=near-pad;
  })) return null;
  const projection=shadow(chart,body);
  return projection.inner?.length ? projection.inner : null;
}
function portalLeaf(chart, umbrae, poly) {
  const cuts={};
  for (const lines of umbrae) {
    if (preparationAudit) preparationAudit.lightingBlockerTests++;
    const bounds=lines.map(f=>interval(f,poly));
    if (bounds.some(([,hi])=>hi < -chart.pad)) continue;
    if (bounds.every(([lo])=>lo>chart.pad)) return zero;
    for(let i=0;i<lines.length;i++){
      const [lo,hi]=bounds[i];
      if(lo<=chart.pad && hi>=-chart.pad)chooseSplit(cuts,lines[i],poly,2*chart.pad);
    }
  }
  return cuts.best ? {split:cuts.best.f} : fallback;
}
function solveZone(chart, gate, blockers, poly) {
  const gateCuts = {},
    cuts = {};
  const entry = gate ? footprint(gate, chart, poly, gateCuts) : full;
  if (entry.mode === 'empty') return zero;
  let active = entry.mode === 'partial' ? entry : null;
  let unresolved = entry.mode === 'unknown';
  for (const b of blockers) {
    const local = {};
    const response = footprint(b, chart, poly, local);
    if (response.mode === 'unknown' && local.best && (!cuts.best || local.best.score > cuts.best.score))
      cuts.best = local.best;
    if (response.mode === 'full') return zero;
    if (response.mode === 'partial') {
      if (active) unresolved = true;
      active = response;
    }
    if (response.mode === 'unknown') unresolved = true;
  }
  const best = (entry.mode === 'unknown' && gateCuts.best) || cuts.best;
  if (unresolved) return best ? { split: best.f } : fallback;
  if (!active) return clear;
  return { expression: entry === active ? 2 : 3, ...active };
}
export function zoneLayout(shader) {
  if (!shader.includes('var masks:array<Poly,3>') || !shader.includes('gate:i32)->f32{')) return null;
  const m = shader.match(/for\(var j=0;j<(\d+);j\+\+\)\{\s*let path=vec2i\(bank\[(\d+)\+j\]/);
  const n = shader.match(/fn first\([\s\S]*?for\(var i=0;i<(\d+);i\+\+\)/);
  if (!m || !n) return null;
  const medium = shader.match(
    /fn segment\([^{}]*\)->Segment\{[\s\S]*?for\(var j=0;j<(\d+);j\+\+\)\{\s*let base=i32\(bank\[(\d+)\+j\]\.x\);let sp=regionSpan/,
  );
  return {
    rounded: shader.includes('fn filletMask('),
    covers:sheetCoverLayout(shader),
    contourCapacity:Number(shader.match(/struct Poly \{p:array<vec2f,(\d+)>/)?.[1]??0),
    paths: Number(m[1]),
    base: Number(m[2]),
    shapes: Number(n[1]),
    spanAddresses: mediumIntervalLayout(shader,Number(medium?.[1] ?? 0)),
    mediumCount: Number(medium?.[1] ?? 0),
    mediumBase: Number(medium?.[2] ?? 0),
  };
}
// Prove the direct chord crosses just one homogeneous box. The exit-face
// ordering has linear event boundaries on a planar chart when the other
// endpoint is fixed. Test all vertices of the convex zone. Other dielectric
// regions must be disjoint from this entire bundle of rays.
function chartMedium(chart, regions) {
  const boxes = regions.filter((r) => r.box);
  if (boxes.length !== 1) return null;
  const box = boxes[0],
    others = regions.filter((r) => r !== box).map((r) => shadow(chart, r));
  return { box, others };
}
function mediumLeaf(chart, medium, poly) {
  if (preparationAudit) preparationAudit.mediumDomainTests++;
  if (!medium) return null;
  const { box, others } = medium,
    { pad, axis, a, b, l } = chart;
  if (others.some((s) => s.fixed !== empty && !s.outer?.some((line) => interval(line, poly)[1] < -pad)))
    return null;
  const points = poly.map((uv) => {
    const p = [0, 0, 0];
    p[axis] = chart.plane;
    p[a] = uv[0];
    p[b] = uv[1];
    return p;
  });
  const q = l.c,
    exits = [];
  let nearMask = 0;
  for (let k = 0; k < 3; k++) {
    if (points.some((p) => p[k] < box.lo[k] - pad || p[k] > box.hi[k] + pad)) return null;
    if (points.some((p) => p[k] < box.lo[k] + pad || p[k] > box.hi[k] - pad)) nearMask |= 1 << k;
    // Avoid the original parallel-ray branch and ill-conditioned ordering.
    if (
      points.some((p) => Math.abs(q[k] - p[k]) < pad) ||
      points.some((p) => (q[k] - p[k]) * (q[k] - points[0][k]) <= 0)
    )
      return null;
    const face = q[k] > points[0][k] ? box.hi[k] : box.lo[k];
    exits.push(points.map((p) => (face - p[k]) / (q[k] - p[k])));
  }
  const distances = points.map((p) => Math.hypot(...sub(q, p)));
  const k = exits.findIndex((ts, k) =>
    ts.every(
      (t, i) =>
        t < 1 - pad / distances[i] &&
        exits.every((other, j) => j === k || (other[i] - t) * distances[i] > pad),
    ),
  );
  return k < 0 ? null : { index: box.index, code: 8 * k + nearMask };
}
function media(bank, layout) {
  return Array.from({ length: layout.mediumCount }, (_, i) => {
    const base = bank[4 * (layout.mediumBase + i)],
      at = 4 * base,
      c = f3(bank.slice(at, at + 3)),
      h = f3(bank.slice(at + 4, at + 7));
    return {
      base,
      index: i,
      box: bank[at + 3] < 0 && bank[at + 11] === 0,
      r: 1,
      c,
      lo: sub(c, h),
      hi: add(c, h),
      vertices: Array.from({ length: 8 }, (_, j) => c.map((v, k) => v + ((j >> k) & 1 ? 1 : -1) * h[k])),
    };
  });
}
// Headers are indexed by the original receiver and source path. Each tree
// branches on a fixed plane in the material chart. Leaves contain either a
// zero, a full square, or the provenance of two penumbra intersections.
export function compileLightingZones(geo, bank, layout, maxLeaves = 768, portalDomains = true, pairDomains = false, hullTerms = false) {
  const contours=hullTerms==='contours',sections=hullTerms==='sections',sourceSpans=hullTerms==='source-spans',interiors=hullTerms==='interiors';if(contours||sections||sourceSpans||interiors)hullTerms='candidates';
  if (!layout.rounded) hullTerms = false;
  const start = performance.now(),
    N = layout.shapes,
    P = layout.paths;
  const data = [],
    put = (...v) => {
      const id = data.length / 4;
      data.push(...v);
      return id;
    };
  const stats = { charts: 0, nodes: 0, zero: 0, clear: 0, partial: 0, fallback: 0, medium: 0 };
  for (let i = 0; i < N * P; i++) put(-1, 0, 0, 0);
  for (const [u, v] of square) put(u, v, 0, 0);
  const regions = media(bank, layout);
  const shapes = Array.from({ length: N }, (_, i) => lightingShape(geo, bank, i));
  const hullRoot=hullTerms?put(-1,0,0,0):-1;
  if (pairDomains) {
    const headers=Array.from({length:P},()=>put(-1,0,0,0));
    for(let j=0;j<P;j++){
      const [id,mirror,pane]=bank.subarray(4*(layout.base+j),4*(layout.base+j)+3);
      if(mirror>=0 || pane<=0)continue;
      const proof=shadowPairDomains(shapes,shapes[pane-1]);
      if(!proof?.slabs.length)continue;
      const {axis,lo,hi,slabs}=proof;
      const rowWords=Math.ceil(N/16), header=headers[j]*4;
      const bounds=put(...lo,0);put(...hi,0);
      data[header]=data.length/4;data[header+1]=slabs.length;data[header+2]=axis;data[header+3]=bounds;
      const descriptors=slabs.map(()=>put(0,0,0,0));
      for(const [index,slab] of slabs.entries()){
        const bits=new Uint16Array(Math.ceil(N*rowWords/4)*4);
        for(const pair of slab.pairs){
          const a=Math.floor(pair/N),b=pair%N;
          bits[a*rowWords+(b>>4)]|=1<<(b&15);bits[b*rowWords+(a>>4)]|=1<<(a&15);
        }
        data[4*descriptors[index]]=slab.lower;data[4*descriptors[index]+1]=slab.upper;
        data[4*descriptors[index]+2]=data.length/4;
        for(let k=0;k<bits.length;k+=4)put(bits[k],bits[k+1],bits[k+2],bits[k+3]);
      }
      stats.shadowPairSlabs=(stats.shadowPairSlabs??0)+slabs.length;
    }
  }
  if(hullTerms){
    const paths=Array.from({length:P},(_,j)=>{const [lamp,mirror,pane]=bank.subarray(4*(layout.base+j));return {lamp,mirror,gate:pane-1};});
    stats.portalHull=compilePortalHullTerms(shapes,paths,put,data,hullRoot,hullTerms==='prefix');
    if((hullTerms==='ordered' || hullTerms==='candidates')){
      const root=put(-1,0,0,0);
      if(hullTerms==='candidates'){
        for(const path of paths)if(path.gate>=0)path.ignored=shapes.map(s=>bank[4*(shapes[path.gate].gateTable+s.i)]>0);
      }
      stats.portalPolygons=compilePortalPolygons(shapes,paths,put,data,root,hullTerms==='candidates',6,contours,sections,interiors);
      data[4*hullRoot+1]=data[4*root];
    }
  }
  for (let j = 0; j < P; j++) {
    const [id, mirror, pane] = bank.subarray(4 * (layout.base + j), 4 * (layout.base + j) + 3);
    if (mirror >= 0) continue;
    const light = emitter(shapes[id]),
      gateId = pane - 1;
    for (const receiver of shapes) {
      if (receiver.i === id) continue;
      const direct = chartFor(receiver, light);
      const portal = !direct && portalDomains && gateId >= 0 ?
        chartFor(receiver, emitter(shapes[gateId]), true) : null;
      const chart = direct ?? portal;
      if (!chart) continue;
      if (gateId === receiver.i) continue;
      const medium = portal ? null : chartMedium(chart, regions);
      const gate = !portal && gateId >= 0 ? shadow(chart, shapes[gateId]) : null;
      const blockers = shapes
        .filter(
          (s) =>
            s.i !== id &&
            s.i !== receiver.i &&
            s.i !== gateId &&
            !(gateId >= 0 && bank[4 * (shapes[gateId].gateTable + s.i)] > 0),
        )
        .map((s) => portal ? portalShadow(chart,s) : shadow(chart, s))
        .filter((s) => s && s.fixed !== empty);
      if (portal && blockers.length === 0) continue;
      const header = 4 * (receiver.i * P + j);
      const bounds = put(
        receiver.lo[chart.a],
        receiver.hi[chart.a],
        receiver.lo[chart.b],
        receiver.hi[chart.b],
      );
      data[header] = data.length / 4;
      data[header + 1] = chart.a;
      data[header + 2] = chart.b;
      data[header + 3] = bounds;
      const nodes = [{ poly: chart.poly, at: put(0, 0, 0, 0) }];
      put(0, 0, 0, 0);
      stats.charts++;
      for (let i = 0; i < nodes.length; i++) {
        // Bound the number of expressions, refining the largest unresolved area first.
        let best = i;
        for (let n = i + 1; n < nodes.length; n++) if (nodes[n].area > nodes[best].area) best = n;
        [nodes[i], nodes[best]] = [nodes[best], nodes[i]];
        const { poly, at } = nodes[i];
        let leaf = portal ? portalLeaf(chart,blockers,poly) : solveZone(chart, gate, blockers, poly);
        if (leaf.split && nodes.length + 2 <= 2 * maxLeaves - 1) {
          const a = clip(poly, leaf.split, true),
            b = clip(poly, leaf.split, false);
          if (a.length >= 3 && b.length >= 3) {
            const left = put(0, 0, 0, 0);
            put(0, 0, 0, 0);
            const right = put(0, 0, 0, 0);
            put(0, 0, 0, 0);
            for (let k = 0; k < 3; k++) data[4 * at + k] = leaf.split[k];
            data[4 * at + 3] = left;
            data[4 * at + 4] = right;
            const area = (q) => Math.abs(q.reduce((v, p, j) => v + det([0, 0], p, q[(j + 1) % q.length]), 0));
            nodes.push({ at: left, poly: a, area: area(a) }, { at: right, poly: b, area: area(b) });
            continue;
          }
        }
        if (leaf.split) leaf = fallback;
        if (portal && leaf.expression===0) stats.portalZero=(stats.portalZero??0)+1;
        stats[
          leaf.expression < 0
            ? 'fallback'
            : leaf.expression === 0
              ? 'zero'
              : leaf.expression === 1
                ? 'clear'
                : 'partial'
        ]++;
        data[4 * at + 3] = -1;
        data[4 * at] = leaf.expression;
        data[4 * at + 1] = leaf.kind ?? 0;
        data[4 * at + 2] = leaf.address ?? 0;
        data[4 * at + 4] = leaf.sign ?? 0;
        data[4 * at + 5] = leaf.mask ?? 0;
        const chord = leaf.expression > 0 ? mediumLeaf(chart, medium, poly) : null;
        if (chord) {
          data[4 * at + 6] = chord.index + 1;
          data[4 * at + 7] = chord.code;
          stats.medium++;
        }
      }
      stats.nodes += nodes.length;
    }
  }
  if((hullTerms==='ordered' || hullTerms==='candidates')){
    const headers=Array.from({length:P},()=>put(0,0,-1,-1));
    stats.gateSupportClips=0;stats.gateSupportLeaves=0;stats.gateSupportBranches=0;
    data[4*hullRoot+2]=headers[0];
    for(let j=0;j<P;j++){
      const [id,mirror,pane]=bank.subarray(4*(layout.base+j));
      if(mirror>=0 || pane<=0)continue;
      const glass=shapes[pane-1], light=emitter(shapes[id]);
      data[4*headers[j]+2]=compileGateSections(shapes[id],glass,put,data,shapes);
      data[4*headers[j]+3]=compileGateSupport(shapes[id],glass,shapes,put,data,stats);
      const height=light.points.map(q=>dot(glass.n,sub(q,glass.c)));
      const scale=Math.max(1,...light.points.flat().map(Math.abs),...glass.v.flat().map(Math.abs));
      const pad=8e-6*scale;
      const sign=Math.min(...height)>pad?1:Math.max(...height)<-pad?-1:0;
      data[4*headers[j]]=sign;
      data[4*headers[j]+1]=pad;
    }
  }
  if(hullTerms==='sided'){
    let sided=0;
    for(let j=0;j<P;j++){
      const [id,mirror,pane]=bank.subarray(4*(layout.base+j));
      if(mirror>=0 || pane<=0)continue;
      const glass=shapes[pane-1];
      for(const r of shapes){
        if(r.r || r.i===id || r.i===glass.i)continue;
        const distances=r.v.flatMap(p=>glass.v.map(q=>dot(r.n,sub(q,p))));
        const guard=.0002*Math.max(1,...r.lo.map(Math.abs),...r.hi.map(Math.abs),...glass.lo.map(Math.abs),...glass.hi.map(Math.abs));
        const flags=Math.max(...distances)<-guard?1:Math.min(...distances)>guard?2:0;
        if(flags){data[4*(r.i*P+j)+1]+=4*flags;sided++;}
      }
    }
    stats.portalHemisphereZeros=sided;
  }
  if((hullTerms==='ordered' || hullTerms==='candidates') && layout.spanAddresses)compileIntervalIndices(layout,bank,put,data,N*P);
  if(hullTerms==='candidates' && layout.covers?.length)stats.sheetCovers=compileSheetCovers(shapes,layout,bank,put,data,N*P+1);
  if(hullTerms==='candidates'){
    const paths=Array.from({length:P},(_,j)=>{const [lamp,mirror]=bank.subarray(4*(layout.base+j));return {lamp,mirror};});
    if(sourceSpans && layout.spanAddresses)stats.sourceMedia=compileSourceMediumRegions(bank,layout,shapes,paths,put,data,N*P+2);
    stats.horizons=compileSourceHorizons(shapes,paths,hullRoot,put,data);
  }
  const words = Float32Array.from(data);
  return { words, stats: { ...stats, bytes: words.byteLength, ms: performance.now() - start } };
}

// The finite-source corner mask was certified over a world-space receiver cell.
// Translate it into an ordered expression here. Instructions 0..3 are emitter
// corners. Instructions 4..7 interpolate along an identified emitter edge.
function orderedEdgeExpressions(shader) {
  const begin = shader.indexOf('fn cut(poly:ptr<function,Poly>,line:vec3f){');
  const end = shader.indexOf('struct Light', begin);
  if (begin < 0 || end < 0) return null;
  const src = shader.slice(begin, end);
  const capacity = src.match(/var out:array<vec2f,(\d+)>/)?.[1];
  if (!capacity || !src.includes('var val:array<f32,'+capacity+'>') || !src.includes('mix(a,b,val[i]/(val[i]-val[j]))'))
    return null;
  const programs=Array.from({length:16},(_,mask)=>{
    const ops=[];
    for(let i=0;i<4;i++){
      const next=(i+1)%4;
      if(mask&(1<<i)) ops.push(i);
      if(((mask>>i)^(mask>>next))&1) ops.push(i+4);
    }
    return ops.reduce((bits,op,j)=>bits+(op<<(3+3*j)),ops.length)+'u';
  });
  // One interpolation site preserves the original Metal rounding. The
  // prepared branch reads only fixed vertex instructions. The generic cut
  // alone determines membership and crossing from the query's signed values.
  return shader.slice(0,begin)+`fn cut(poly:ptr<function,Poly>,line:vec3f){zoneCut(poly,line,16u);}
    fn zoneCut(poly:ptr<function,Poly>,line:vec3f,mask:u32){
    if((*poly).n<3){return;}
    let prepared=mask<16u;
    var inside=0;var val:array<f32,${capacity}>;
    for(var i=0;i<(*poly).n;i++){
      val[i]=dot(line,vec3f((*poly).p[i],1));
      if(!prepared){inside+=i32(val[i]>=0);}
    }
    if(!prepared){if(inside==(*poly).n){return;}if(inside==0){(*poly).n=0;return;}}
    let program=array<u32,16>(${programs.join(',')})[min(mask,15u)];
    let terms=select((*poly).n,i32(program&7u),prepared);
    var out:array<vec2f,${capacity}>;var count=0;
    for(var term=0;term<terms;term++){
      var i=term;var j=select(i+1,0,i+1==(*poly).n);
      var corner=false;var crossing=false;
      if(prepared){
        let op=(program>>(3u+3u*u32(term)))&7u;
        i=i32(op&3u);j=(i+1)%4;corner=op<4u;crossing=op>=4u;
      }else{corner=val[i]>=0;crossing=val[i]*val[j]<0;}
      let a=(*poly).p[i];let b=(*poly).p[j];
      if(corner){out[count]=a;count++;}
      if(crossing){out[count]=mix(a,b,val[i]/(val[i]-val[j]));count++;}
    }
    (*poly).n=count;for(var i=0;i<count;i++){(*poly).p[i]=out[i];}
  }\n`+shader.slice(end);
}

export function zoneShader(source, layout, pairDomains = false, hullTerms = false) {
  if (!layout) return source;
  const contours=hullTerms==='contours',sections=hullTerms==='sections',sourceSpans=hullTerms==='source-spans',interiors=hullTerms==='interiors';if(contours||sections||sourceSpans||interiors)hullTerms='candidates';
  if (!layout.rounded) hullTerms = false;
  const sig = 'side:f32,gate:i32)->f32{';
  const gate = 'let frac=aperture(l,p,n,kernel,id,path.x,mirror,signSide,gate);';
  const eye = 'let area=aperture(l,p,forward,k,-1,path.x,-1,0.,-1);';
  const base = 'var base=square();cut(&base,line(l,n,p));';
  if (![sig, gate, eye, base].every((x) => source.includes(x))) return source;
  const maskRows = 'var masks:array<Poly,3>;',
    start = 'var low=base.p[0];',
    end = 'var sum=area(l,p,k,&base);';
  if (![maskRows, start, end].every((x) => source.includes(x))) return source;
  const from = source.indexOf(base),
    stop = source.indexOf(maskRows, from);
  let originalBase = source.slice(from, stop).replace('var base=square();', '');
  const gateSections=hullTerms==='ordered' || hullTerms==='candidates';
  if(gateSections)originalBase=originalBase.replace('if(gate>=0){foot(l,p,gate,-1,0,0.,&base);}', 'if(gate>=0 && !preparedGate(l,p,gate,zonePath,owner,n,&base) && !receiverGate(l,p,gate,zonePath,&base)){foot(l,p,gate,-1,0,0.,&base);}');
  const squareAddress = layout.shapes * layout.paths;
  if(hullTerms==='candidates'){
    const end=originalBase.indexOf('if(mirror>=0){foot(l,p,mirror');
    if(end<0)throw Error('Unknown source horizon');
    originalBase='if(k.amp!=1. || !preparedHorizon(l,p,n,owner,zonePath,&base)){'+originalBase.slice(0,end)+'}'+originalBase.slice(end);
  }
  // Use one intersection arithmetic site for a known edge and the exhaustive
  // aperture. Metal contracts operations differently in a separately inlined
  // copy, even when both kernels choose the same vertices.
  const knownCut = orderedEdgeExpressions(source);
  if (!knownCut) return source;
  const straight = 'if(mirror<0){T=segment(p,d,len,false).T;}';
  let withMedium = knownCut.replace(
    'let frac=aperture(l,p,n,kernel,',
    'lastZoneNode=-1;let frac=aperture(l,p,n,kernel,',
  );
  if (layout.mediumCount) {
    const segmentSig = 'fn segment(p:vec3f,d:vec3f,end:f32,sources:bool)->Segment{';
    const spanSig = 'fn regionSpan(base:i32,p:vec3f,d:vec3f,end:f32)->vec2f{';
    const loop =
      'for(var j=0;j<' +
      layout.mediumCount +
      ';j++){\n    let base=i32(bank[' +
      layout.mediumBase +
      '+j].x);let sp=regionSpan(base,p,d,end);';
    if ([segmentSig, spanSig, loop, straight].every((x) => withMedium.includes(x))) {
      withMedium = withMedium
        .replace(straight, 'if(mirror<0){T=segmentZone(p,d,len,false,lastZoneNode).T;}')
        .replace(
          segmentSig,
          `fn segment(p:vec3f,d:vec3f,end:f32,sources:bool)->Segment{return segmentZone(p,d,end,sources,-1);}
        fn segmentZone(p:vec3f,d:vec3f,end:f32,sources:bool,node:i32)->Segment{`,
        )
        .replace(
          loop,
          `var known=-1;var code=-1;
          if(node>=0 && all(abs(d)>=vec3f(1e-9))){let desc=vec2i(zones[node+1].zw);known=desc.x-1;code=desc.y;}
          let last=select(${layout.mediumCount},known+1,known>=0);
          for(var j=max(0,known);j<last;j++){
            let base=i32(bank[${layout.mediumBase}+j].x);
            let sp=spanZone(base,p,d,end,select(-1,code,known>=0));`,
        )
        .replace(
          'let occ=occupiedLength(j,p,d,sp);',
          'var occ=max(0.,sp.y-sp.x);if(known<0){occ=occupiedLength(j,p,d,sp);}',
        )
        .replace(
          spanSig,
          `fn regionSpan(base:i32,p:vec3f,d:vec3f,end:f32)->vec2f{return spanZone(base,p,d,end,-1);}
          fn spanZone(base:i32,p:vec3f,d:vec3f,end:f32,code:i32)->vec2f{`,
        )
        .replace(
          'let delta=rc[j]-p[j];',
          `let entry=code<0 || (code&(1<<u32(j)))!=0;
          let exit=code<0 || j==code/8;
          if(!entry && !exit){continue;}let delta=rc[j]-p[j];`,
        )
        .replace(
          'a=max(a,along-h);b=min(b,along+h);',
          'if(entry){a=max(a,along-h);}if(exit){b=min(b,along+h);}',
        );
    }
  }
  if((hullTerms==='ordered' || hullTerms==='candidates') && layout.spanAddresses)withMedium=sharedMediumIntervals(withMedium,layout,squareAddress);
  if(sourceSpans && layout.spanAddresses)withMedium=sourceMediumShader(withMedium,squareAddress+2);
  if(pairDomains){
    // The source polygon and individual masks retain their control arithmetic.
    // An impossible intersection contributes exactly zero to the union.
    const pairSetup='let separated=shadowPairSlice(p,zonePath);';
    withMedium=withMedium.replace('var total=0;var vertices=0;',pairSetup+'var total=0;var vertices=0;')
      .replace('for(var i=0;i<j;i++){\n        var both:Poly;',
        'for(var i=0;i<j;i++){if(separateShadows(separated,refs[i].x,refs[j].x)){continue;}\n        var both:Poly;')
      .replace('var piece:Poly;copyPoly(&piece,&base);',`if(separated>=0){
        var absent=false;
        for(var u=0;u<total && !absent;u++){if((subset&(1u<<u32(u)))==0u){continue;}
          for(var v=0;v<u;v++){if((subset&(1u<<u32(v)))!=0u && separateShadows(separated,refs[u].x,refs[v].x)){absent=true;break;}}}
        if(absent){continue;}
      }var piece:Poly;copyPoly(&piece,&base);`)
      .replace('if(i==j){continue;}var iv:', 'if(i==j || separateShadows(separated,refs[i].x,refs[j].x)){continue;}var iv:');
    withMedium+=`
      fn shadowPairSlice(p:vec3f,path:i32)->i32{
        if(path<0){return -1;}let h=vec4i(zones[${squareAddress+4+Number(Boolean(hullTerms))}+path]);if(h.x<0){return -1;}
        if(any(p<zones[h.w].xyz)||any(p>zones[h.w+1].xyz)){return -1;}
        let t=p[h.z];var a=0;var b=h.y;
        while(a<b){let m=(a+b)/2;let row=zones[h.x+m];if(t<row.x){b=m;}else if(t>row.y){a=m+1;}else{return i32(row.z);}}
        return -1;
      }
      fn separateShadows(cell:i32,a:i32,b:i32)->bool{
        if(cell<0){return false;}let word=a*${Math.ceil(layout.shapes/16)}+b/16;
        return (u32(zones[cell+word/4][word%4])&(1u<<u32(b%16)))!=0u;
      }`;
  }
  if((hullTerms==='ordered' || hullTerms==='candidates')){
    const pane='let pane=shapes[gate];let glass=bank[i32(pane.v.w)];';
    if(!withMedium.includes(pane))throw Error('Unknown transmission path');
    withMedium=withMedium.replace(pane,`let pane=shapes[gate];
      let domain=zones[i32(zones[${squareAddress+4}].z)+j].xy;
      if(domain.x*dot(pane.normal.xyz,p-pane.center.xyz)>domain.y){continue;}
      let glass=bank[i32(pane.v.w)];`);
  }
  if(hullTerms==='sided'){
    const begin='if(gate>=0){\n      let pane=shapes[gate];';
    if(!withMedium.includes(begin))throw Error('Unknown pane transmission branch');
    withMedium=withMedium.replace(begin,`if(gate>=0){
      let sideMask=i32(zones[id*${layout.paths}+j].y)/4;
      if((sideMask&(1<<u32(side)))!=0){continue;}
      let pane=shapes[gate];`);
  }
  if(hullTerms)withMedium=portalHullShader(withMedium,layout.shapes,layout.paths,squareAddress+4);
  if(hullTerms==='candidates' && layout.covers?.length)withMedium=sheetCoverShader(withMedium,layout,squareAddress+1);
  if(hullTerms==='candidates')withMedium+=horizonLookup(squareAddress+4,layout.paths);
  if(gateSections)withMedium=portalPolygonShader(withMedium,layout.paths,squareAddress+4,hullTerms==='candidates',contours,sections,interiors)+gateSectionShader(squareAddress+4)+gateSupportShader(squareAddress+4);
  return (
    withMedium
      .replace(sig, 'side:f32,gate:i32,zonePath:i32)->f32{')
      .replace(gate, gate.replace('gate);', 'gate,j);'))
      .replace(eye, eye.replace('-1);', '-1,-1);'))
      .replace(
        source.slice(from, stop),
        `var zoneNode=-1;
      if(zonePath>=0 && k.amp==1. && bank[i32(shapes[owner].indices.x)].z==1.){
        ${source.includes('var<private> viewLightOwner:')?`if(hasViewProgram && viewLightProgram>=0 && owner==viewLightOwner){
          zoneNode=i32(viewRegions[viewLightProgram+zonePath/4][zonePath%4]);}
          if(zoneNode<0){zoneNode=lightingZone(p,owner,zonePath);}`:'zoneNode=lightingZone(p,owner,zonePath);'}lastZoneNode=zoneNode;
      }
      var base=square();
      if(zoneNode>=0){
        let mode=i32(zones[zoneNode].x);if(mode==0){return 0.;}
        for(var i=0;i<4;i++){base.p[i]=zones[${squareAddress}+i].xy;}
        if(mode==2){var clipped:Poly;zonePolygon(l,p,zoneNode,&base,&clipped);copyPoly(&base,&clipped);}
      }else{${originalBase}}
      `,
      )
      .replace(
        start,
        `if(zoneNode>=0 && zones[zoneNode].x==3.){
      var mask:Poly;zonePolygon(l,p,zoneNode,&base,&mask);
      var twiceArea=0.;for(var j=1;j+1<mask.n;j++){twiceArea+=duv(mask.p[j]-mask.p[0],mask.p[j+1]-mask.p[0]);}
      if(twiceArea>1e-12){copyPoly(&masks[0],&mask);total=1;vertices=mask.n;}
    }
    if(zoneNode<0){` + start,
      )
      .replace(end, '}' + end) +
    `
  @group(0) @binding(6) var<storage,read> zones:array<vec4f>;
  var<private> lastZoneNode:i32;
  fn lightingZone(p:vec3f,owner:i32,path:i32)->i32{
    let header=vec4i(zones[owner*${layout.paths}+path]);var node=header.x;
    if(node<0){return -1;}
    let uv=vec2f(p[${hullTerms==='sided'?'header.y%4':'header.y'}],p[header.z]);let b=zones[header.w];
    if(uv.x<b.x||uv.x>b.y||uv.y<b.z||uv.y>b.w){return -1;}
    var row=zones[node];
    while(row.w>=0.){node=select(i32(zones[node+1].x),i32(row.w),dot(row.xyz,vec3f(uv,1))>=0.);row=zones[node];}
    let expression=i32(row.x);
    return select(-1,node,expression>=0);
  }
  fn zonePolygon(l:Light,p:vec3f,node:i32,whole:ptr<function,Poly>,cutShape:ptr<function,Poly>){
    let row=zones[node];let desc=zones[node+1];let id=i32(row.z);var a:vec3f;var z:vec3f;
    if(row.y==0.){let s=shapes[id/4];a=s.vertices[id%4].xyz;z=s.vertices[(id+1)%4].xyz;}
    else{a=bank[id].xyz;z=bank[id+1].xyz;}
    let boundary=line(l,cross(a-p,z-p)*desc.x,p);
    copyPoly(cutShape,whole);zoneCut(cutShape,boundary,u32(desc.y));
  }`
  );
}

// Only an optical packet update can replace this table. The renderer shares
// the same buffer between arbitrary camera poses, sample counts and film sizes.
export function residentLightingZones(device, layout, program, audit = false, portalDomains = true, pairDomains = false, hullTerms = false) {
  let geometry, bank, buffer, identity, tables;
  const digest = (data) =>
    crypto.subtle
      .digest('SHA-256', data)
      .then((out) => Array.from(new Uint8Array(out), (x) => x.toString(16).padStart(2, '0')).join(''));
  const programDigest = digest(new TextEncoder().encode(program));
  const stats = { zoneConstructions: 0 };
  function build() {
    let compiled;
    const priorAudit = preparationAudit;
    if (audit) {
      preparationAudit = stats.zonePreparationOperations ??= {
        receiverCellClips: 0, shadowSupportConstructions: 0,
        lightingBlockerTests: 0, mediumDomainTests: 0,
      };
    }
    try {
      compiled = compileLightingZones(geometry, bank, layout, 768, portalDomains, pairDomains, hullTerms);
    } finally {
      preparationAudit = priorAudit;
    }
    const { words, stats: built } = compiled;
    tables=words;

    const next = device.createBuffer({
      size: words.byteLength,
      usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC,
    });
    device.queue.writeBuffer(next, 0, words);
    const prepared=prepareSourceHorizons(device,next,words,built.horizons,program);
    identity=Promise.all([prepared.then(()=>digest(words)),programDigest]).then(([zoneTableSHA256,zoneProgramSHA256])=>({zoneTableSHA256,zoneProgramSHA256}));
    if(audit && built.portalPolygons){
      for(const metric of ['shadowInteriorClips','classificationProofs','pairSectionClips','receiverIncidenceSplits']){
        const work=stats.zonePreparationOperations;
        work[metric]=(work[metric]??0)+(built.portalPolygons[metric]??0);
      }
    }
    if(audit && built.gateSupportClips){
      const work=stats.zonePreparationOperations;
      work.gateSupportClips=(work.gateSupportClips??0)+built.gateSupportClips;
    }
    if(audit && built.horizons){
      stats.zonePreparationOperations.horizonShadowClips=(stats.zonePreparationOperations.horizonShadowClips??0)+2*built.horizons.count;
    }
    buffer?.destroy();
    buffer = next;
    Object.assign(stats, {
      zoneConstructions: stats.zoneConstructions + 1,
      zoneGeometry: built,
      zoneHostPacketBytes: geometry.byteLength + bank.byteLength,
    });
  }
  return {
    stats,
    get identity() {
      return identity;
    },
    get words() {return tables;},
    get buffer() {
      return buffer;
    },
    install(g, b) {
      geometry = g.slice();
      bank = b.slice();
      build();
    },
    writeRadiometry(values){
      // The zone instructions contain geometric supports, membership,
      // bank addresses and emitter-presence flags. Common positive RGB
      // gains change none of them. Keep the host bank live for later edits.
      bank.set(values);stats.reusedZoneTables=(stats.reusedZoneTables??0)+1;
    },
    patch(records, length) {
      if (!records.length && length === bank.length) return;
      if (length !== bank.length) {
        const next = new Float32Array(length);
        next.set(bank.subarray(0, length));
        bank = next;
      }
      for (const { name, start, data } of records) (name === 'geo' ? geometry : bank).set(data, start);
      build();
    },
  };
}
