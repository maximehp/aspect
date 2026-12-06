import {endpointShader,storeDonorGroups} from './dust-endpoint-regions.js';
import { dustLineShader } from './dust-line-regions.js';
// For an eye E and a tetrahedron with barycentric coordinates z at E,
// the ray has coordinates z[i]+t*g[i]. The cone crossing face a is bounded
// by z[i]*g[a]-z[a]*g[i]. These are lines in the continuous camera view.
// Compile their arrangement before rasterization in donor accumulation order.
const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0);
const value = (l, p) => l[0] * p[0] + l[1] * p[1] + l[2];
const screen = [
  [-1, -1],
  [1, -1],
  [1, 1],
  [-1, 1],
];
const pad = 0.00008;
function clip(poly, line, shift = 0) {
  const out = [];
  for (let i = 0; i < poly.length; i++) {
    const a = poly[i],
      b = poly[(i + 1) % poly.length],
      u = value(line, a) + shift,
      v = value(line, b) + shift;
    if (u >= 0) out.push(a);
    if (u * v < 0) out.push(a.map((x, k) => x + ((b[k] - x) * u) / (u - v)));
  }
  return out;
}
function splitLine(row, error) {
  const n = Math.max(1e-15, Math.hypot(row[0], row[1]));
  return [...row.map((x) => Math.fround(x / n)), pad + error / n];
}
function cellCones(bank, offset, view, stats) {
  const read = (i) => Array.from(bank.subarray(4 * i, 4 * i + 3));
  const o = read(offset),
    off = view.eye.map((x, k) => x - o[k]);
  const grad = [1, 2, 3, 4].map((i) => read(offset + i));
  const z = grad.map((g, i) => dot(g, off) + Number(i === 0));
  const spread = grad.map(g=>view.spread ? dot(g.map(Math.abs),view.spread) : 0);
  if (z.some((v, i) => Math.abs(v) < spread[i] + 0.00002 * (1 + dot(grad[i].map(Math.abs), off.map(Math.abs)))))
    return null;
  const g = grad.map((n) => [dot(n, view.r), dot(n, view.v), dot(n, view.f)]);
  const entry = z.flatMap((v, i) => (v < 0 ? [i] : [])),
    exit = z.flatMap((v, i) => (v > 0 ? [i] : []));
  if (!entry.length) entry.push(-1);
  const cones = [];
  const norm = Math.hypot(1, Math.hypot(...view.r), Math.hypot(...view.v));
  // Bound the float32 dot products of the original face law, before
  // normalizing its projected event line. Near-coincident face planes have
  // a small angular normal and consequently a wider uncertainty strip.
  const zScale = grad.map(
    (v) =>
      1 +
      v.reduce(
        (s, x, k) => s + Math.abs(x) * (Math.abs(view.eye[k]) + Math.abs(o[k]) + (view.reach ?? 0)),
        0,
      ),
  );
  const gScale = grad.map((v) => norm * v.reduce((s, x) => s + Math.abs(x), 0));
  const parallel = g.map((l, i) => ({ l, tol: 1e-6 * norm * Math.max(...grad[i].map(Math.abs)) }));
  for (const a of entry)
    for (const b of exit) {
      const planes = [];
      for (const [face, sign] of [
        [a, 1],
        [b, -1],
      ]) {
        if (face < 0) continue;
        planes.push(
          splitLine(
            g[face].map((x) => sign * x),
            0.000004 * gScale[face],
          ),
        );
        for (let i = 0; i < 4; i++)
          if (i !== face) {
            planes.push(
              splitLine(
                g[face].map((x, k) => sign * (z[i] * x - z[face] * g[i][k])),
                spread[i]*gScale[face]+spread[face]*gScale[i]+0.000004 * (zScale[i] * gScale[face] + zScale[face] * gScale[i]),
              ),
            );
          }
      }
      let poly = view.domain ?? screen;
      for (const line of planes) {
        stats.dustPolygonClips++;
        poly = clip(poly, line, line[3]);
        if (!poly.length) break;
      }
      if (poly.length) cones.push({ a, b, planes, parallel });
    }
  return cones;
}
function boxCone(bank, node, view) {
  const lo = bank.subarray(4 * node, 4 * node + 3),
    hi = bank.subarray(4 * node + 4, 4 * node + 7);
  const points = Array.from({ length: 8 }, (_, i) =>
    view.eye.map((v, k) => ((i >> k) & 1 ? hi[k]+(view.spread?.[k]??0) : lo[k]-(view.spread?.[k]??0)) - v),
  );
  const depths = points.map((q) => dot(q, view.f));
  if (Math.max(...depths) < -0.0001) return null;
  if (Math.min(...depths) < 0.0001) return [];
  const bounds = [view.r, view.v].map((axis) => {
    const v = points.map((p, i) => dot(p, axis) / (dot(axis, axis) * depths[i]));
    return [Math.min(...v) - pad, Math.max(...v) + pad];
  });
  const [[x, X], [y, Y]] = bounds;
  return [
    [1, 0, -x],
    [-1, 0, X],
    [0, 1, -y],
    [0, -1, Y],
  ];
}
// Reciprocal face depths are affine in the film direction. Comparing two
// box endpoints has the sign of an affine numerator when their denominators
// retain sign. Certify the two endpoints on a convex region's vertices.
function boxSection(bank, node, view, poly) {
  if(view.spread)return -1;
  const dirs = poly.map(([x, y]) => view.f.map((f, k) => f + x * view.r[k] + y * view.v[k]));
  const upper = dirs[0].map((x, k) => Number(x < 0));
  const starts = [],
    ends = [];
  for (const d of dirs) {
    if (d.some((x, k) => x * (1 - 2 * upper[k]) < 0.0001)) return -1;
    const entry = d.map((x, k) => (bank[4 * (node + upper[k]) + k] - view.eye[k]) / x);
    const exit = d.map((x, k) => (bank[4 * (node + 1 - upper[k]) + k] - view.eye[k]) / x);
    starts.push(entry);
    ends.push(exit);
  }
  const near = starts[0].indexOf(Math.max(...starts[0])),
    far = ends[0].indexOf(Math.min(...ends[0]));
  // Allow changes of origin along reflected/transmitted chords and shader
  // rounding of both endpoints. The comparison margin is in view depth.
  if (
    starts.some((v) =>
      v.some((x, k) => k !== near && v[near] - x < 0.001 * (1 + Math.abs(x) + Math.abs(v[near]))),
    ) ||
    ends.some((v) => v.some((x, k) => k !== far && x - v[far] < 0.001 * (1 + Math.abs(x) + Math.abs(v[far]))))
  )
    return -1;
  return near + 3 * upper[near] + 6 * (far + 3 * (1 - upper[far]));
}
export function compileViewDust(bank, layout, view, put, data, stats, limits, levels = 9) {
  if (!layout?.mediumCount) return -1;
  const domain=view.domain??screen;
  const heads = Array.from({ length: layout.mediumCount }, () => put(-1, 0, 0, 0));
  for (let medium = 0; medium < heads.length; medium++) {
    const base = bank[4 * (layout.mediumBase + medium)],
      count = bank[4 * (base + 4)],
      tree = bank[4 * (base + 4) + 1];
    if (!count) continue;
    const cells = [];
    for (let i = 0; i < count; i++) {
      const node = tree + 2 * i,
        offset = bank[4 * (node + 1) + 3];
      if (offset < 0) continue;
      const box = boxCone(bank, node, view);
      if (!box) continue;
      if (box.some((l) => domain.every((p) => value(l, p) < -pad))) continue;
      const cones = cellCones(bank, offset, view, stats);
      if (cones && !cones.length) continue;
      const depth = [0, 1].map((upper) =>
        view.f.reduce((v, c, k) => {
          const which = Number(c >= 0 === Boolean(upper));
          return v + c * (bank[4 * (node + which) + k] - view.eye[k])+(upper?1:-1)*Math.abs(c)*(view.spread?.[k]??0);
        }, 0),
      );
      cells.push({ node, offset, cones, box, depth });
    }
    // Overlay the individual cell cones. Shared angular subprograms prevent
    // a cross product of every tetrahedron boundary in the whole view.
    const leafCache = new Map(),
      programs = new Map();
    function projection(cell) {
      if (programs.has(cell)) return programs.get(cell);
      if (!cell.cones?.length) return -2;
      const head = put(cell.cones.length, 0, 0, 0);
      const desc = cell.cones.map(() => put(0, 0, 0, 0));
      const nearParallel = [];
      for (const { l, tol } of cell.cones[0].parallel) {
        const n = Math.hypot(l[0], l[1]);
        const v = domain.map((p) => value(l, p)),
          guard = 2 * tol + pad * n;
        if (Math.min(...v) > guard || Math.max(...v) < -guard) continue;
        nearParallel.push([...l, guard]);
      }
      data[4 * head + 1] = nearParallel.length;
      data[4 * head + 2] = data.length / 4;
      for (const row of nearParallel) put(...row);
      cell.cones.forEach((cone, i) => {
        const active = [...new Map(cone.planes.map((l) => [l.join(), l])).values()].filter((l) =>
          domain.some((p) => value(l, p) <= l[3]),
        );
        // A constraint strictly inside its positive halfspace everywhere on
        // the enlarged intersection cannot define any of its boundary. One
        // enclosure suffices for all the inactive constraints of this cone.
        let envelope = domain;
        for (const line of active) {
          stats.dustPolygonClips++;
          envelope = clip(envelope, line, 1.5 * line[3]);
          if (!envelope.length) break;
        }
        if (envelope.length) {
          for (let j = active.length - 1; j >= 0; j--) {
            const line = active[j];
            if (envelope.every((p) => value(line, p) > 2.1 * line[3])) active.splice(j, 1);
          }
        }
        const k = 4 * desc[i];
        data[k] = active.length;
        data[k + 1] = data.length / 4;
        data[k + 2] = cone.a;
        data[k + 3] = cone.b;
        for (const l of active) put(...l);
      });
      programs.set(cell, head);
      return head;
    }
    function build(poly, candidates, depth) {
      const entries = [];
      let best = null;
      const [start, end] = limits(poly);
      function classify(planes) {
        let certain = true,
          cut = null;
        for (const l of planes) {
          let lo = Infinity,
            hi = -Infinity;
          for (const p of poly) {
            const z = value(l, p);
            lo = Math.min(lo, z);
            hi = Math.max(hi, z);
          }
          const guard = l[3] ?? pad;
          if (hi < -guard) return -1;
          if (lo <= guard) {
            certain = false;
            const score = Math.min(-lo, hi);
            if (score > pad && (!cut || cut.score < score)) cut = { line: l.slice(0, 3), score };
          }
        }
        if (!certain && cut && (!best || cut.score > best.score)) best = cut;
        return Number(certain);
      }
      const keep = [];
      for (const cell of candidates) {
        if (cell.depth[1] < start || cell.depth[0] > end) {
          stats.dustDepthExclusions++;
          continue;
        }
        if (classify(cell.box) < 0) continue;
        let winner = null,
          possible = cell.cones === null;
        for (const cone of cell.cones ?? []) {
          const status = classify(cone.planes);
          if (status === 1) {
            const stable = cone.parallel.every(({ l, tol }) => {
              const v = poly.map((p) => value(l, p));
              return Math.min(...v) > tol || Math.max(...v) < -tol;
            });
            if (stable) {
              winner = cone;
              break;
            }
            possible = true;
          }
          if (status === 0) possible = true;
        }
        if (!winner && !possible) continue;
        entries.push([cell.node, cell.offset, winner?.a ?? -2, winner?.b ?? -2, cell]);
        keep.push(cell);
      }
      if (depth < levels && best) {
        stats.dustPolygonClips += 2;
        const a = clip(
            poly,
            best.line.map((x) => -x),
          ),
          b = clip(poly, best.line);
        if (a.length >= 3 && b.length >= 3) {
          const left = build(a, keep, depth + 1),
            right = build(b, keep, depth + 1);
          if (left === right) return left;
          const node = put(...best.line, right);
          put(left, 0, 0, 0);
          return node;
        }
      }
      for (const entry of entries) {
        const cell = entry.pop();
        entry[1] = boxSection(bank, cell.node, view, poly);
        if (entry[2] === -2) entry[3] = projection(cell);
      }
      function store(rows,short=-1){
        const key=short+'/'+JSON.stringify(rows);
        if(leafCache.has(key))return leafCache.get(key);
        const groups=storeDonorGroups(rows,tree,put);
        const node=put(rows.length,short,groups,-1);
        for(const e of rows){
          put(...e);
          if(e[2]>=-1)stats.knownDustSpans++;
          else stats.uncertainDustSpans++;
        }
        stats.dustRegions++;
        leafCache.set(key,node);return node;
      }
      let short=-1;
      if(view.spread){
        const local=entries.filter(([node])=>view.eye.every((c,k)=>
          bank[4*node+k]<=c+view.spread[k]+.0004 && bank[4*(node+1)+k]>=c-view.spread[k]-.0004));
        if(local.length<entries.length)short=store(local);
      }
      return store(entries,short);
    }
    data[4 * heads[medium]] = build(domain, cells, 0);
  }
  return heads[0];
}
export function viewDustShader(source) {
  const start = source.indexOf('for(var t=0;t<tree.x;){'),
    end = source.indexOf('let len=hi-lo;', start);
  if (start < 0 || end < 0 || !source.includes('var drawing=viewExpression(')) return source;
  const original = source.slice(start, end);
  const bounds = original.match(
    /let low=bank\[tree.y\+2\*t\];let high=bank\[tree.y\+2\*t\+1\];([\s\S]*?)if\(far<=near\)/,
  )?.[1];
  const faces = original.match(/var lo=sp.x;([\s\S]*?)if\(hi<=lo\)\{continue;\}/)?.[1];
  if (!bounds || !faces) return source;
  const code = `let region=dustRegion(j);var last=tree.x;
    var sets:DonorSets;var nextGroup=0;var groupRows=vec4i(0);var pendingRows=0u;var activeWord=vec2u(0);
    if(region>=0){last=i32(viewRegions[region].x);if(last>0){sets=chordDonors(j,p,d,sp);}}
    for(var t=0;t<last;){
      var leaf=tree.y+2*t;var entering=-2;var leaving=-2;var section=-1;var insideBox=false;var donorBit=0u;
      if(region>=0){
        if(pendingRows==0u){
          groupRows=vec4i(viewRegions[i32(viewRegions[region].z)+nextGroup]);nextGroup++;
          activeWord=donorGroup(sets,groupRows.x);
          pendingRows=activeWord.x & u32(groupRows.y);
          if(pendingRows==0u){t=groupRows.w;continue;}
        }
        donorBit=pendingRows & (0u-pendingRows);pendingRows^=donorBit;
        let row=groupRows.z+i32(countOneBits(u32(groupRows.y)&(donorBit-1u)));
        t=select(row,groupRows.w-1,pendingRows==0u);
        let read=vec4i(viewRegions[region+1+row]);leaf=read.x;section=read.y;entering=read.z;leaving=read.w;
        insideBox=(activeWord.y&donorBit)!=0u;
        if(entering== -2){
          if(leaving>=0){
            let expr=vec3i(viewRegions[leaving].xyz);let uv=vec3f(dustUV,1);
            var outside=true;
            for(var k=0;k<expr.x;k++){
              let part=vec4i(viewRegions[leaving+1+k]);var certain=true;var possible=true;
              for(var j=0;j<part.x;j++){let plane=viewRegions[part.y+j];let v=dot(plane.xyz,uv);if(v< -plane.w){possible=false;break;}certain=certain && v>plane.w;}
              if(!possible){continue;}outside=false;
              if(certain){
                var strict=true;
                for(var j=0;j<expr.y;j++){let plane=viewRegions[expr.z+j];strict=strict && abs(dot(plane.xyz,uv))>plane.w;}
                if(strict){entering=part.z;leaving=part.w;}
              }
              break;
            }
            if(outside){t++;continue;}
          }
        }
      }
      let low=bank[leaf];let high=bank[leaf+1];
      if(insideBox){}else if(section>=0){
        let a=section%6;let b=section/6;
        let near=max(sp.x,(bank[leaf+a/3][a%3]-p[a%3])/d[a%3]);
        let far=min(sp.y,(bank[leaf+b/3][b%3]-p[b%3])/d[b%3]);
        if(far<=near){t++;continue;}
      }else if(region>=0){
        if(!namedBoxBoundary(low.xyz,high.xyz,p,d,sp,donorBit,sets.tiny)){t++;continue;}
      }else{${bounds}
        if(far<=near){t=select(i32(low.w),t+1,region>=0);continue;}
      }
      t++;let offset=i32(high.w);if(offset<0){continue;}
      if(entering== -2 && region>=0){
        let faces=lineDustFaces(j,leaf,tree.y,offset,p,d);
        if(faces.x== -4){continue;}
        if(faces.x>= -1){entering=faces.x;leaving=faces.y;}
      }
      let off=p-bank[offset].xyz;
      var lo=sp.x;${faces.replace('if(abs(g[i])', 'if(entering>=-1){if(i==entering){lo=max(lo,-z[i]/g[i]);}if(i==leaving){hi=min(hi,-z[i]/g[i]);}continue;}if(abs(g[i])')}
      if(hi<=lo){continue;}`;
  return (
    (source.slice(0, start) + code + source.slice(end)).replace(
      'let path=segment(q.p,q.d,h.t,true);',
      `dustChart=-1;dustShort=false;dustUV=filmUV;if(beam>=0){dustChart=i32(viewRegions[beam].y);}
      if(q.owner>=0){
        let root=i32(viewRegions[0].z);let header=i32(viewRegions[root+q.owner].x);
        if(header>=0 && (dustChart<0 || viewRegions[max(0,beam)].z<0.)){
          let c=viewRegions[header];let extent=viewRegions[header+1].xyz;
          if(all(abs(q.p-c.xyz)<=extent)){
            let m=abs(q.d);var k=0;if(m.y>m.x){k=1;}if(m.z>m[k]){k=2;}
            dustShort=h.t<=2.*length(extent)+.0002 && all(abs(q.p+q.d*h.t-c.xyz)<=extent);
            let scale=m[k];let index=2*k+i32(q.d[k]<0.);
            dustChart=i32(viewRegions[header+2+index].x);
            dustUV=vec2f(q.d[(k+1)%3],q.d[(k+2)%3])/scale;
          }
        }
      }
      let path=segment(q.p,q.d,h.t,true);dustChart=-1;`,
    ) +
    `
    ${endpointShader}
    ${dustLineShader}
    var<private> dustChart:i32;var<private> dustUV:vec2f;var<private> dustShort:bool;
    fn dustRegion(medium:i32)->i32{
      if(!hasViewProgram || dustChart<0){return -1;}var node=i32(viewRegions[dustChart+medium].x);
      if(node<0){return -1;}
      loop{let row=viewRegions[node];if(row.w<0.){if(dustShort && row.y>=0.){return i32(row.y);}return node;}
        node=select(i32(viewRegions[node+1].x),i32(row.w),dot(row.xyz,vec3f(dustUV,1))>=0.);}
      return -1;
    }`
  );
}
