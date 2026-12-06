// Reconcile native chart endpoints with the exact optical trace that generated them.
import {buildCharts} from '../planar-studio/charts.mjs';
import { opticalTopology } from '../../../src/optical-topology.js';
import { sheetChart } from '../../../src/sheet-geometry.js';
import { exact, addQ, subQ, mulQ, divQ, dotQ, crossQ, roundedNumber } from '../../../src/authored-scalar.js';
import { point, dot, cross, primitive } from '../../../src/projective-geometry.js';
import { dot as dotF, sub } from '../../../src/cpu-geometry.js';
import { cut } from '../lamp-solid-angle.js';
import { geometrySignature } from './finite-receiver-register.mjs';
const raw = (p) => p.slice(0, 3).map((v) => exact({ n: v, d: p[3] }));
const key = (q) => q.n + '/' + q.d;
const cmp = (a, b) => Math.sign(Number(subQ(a, b).n));
const positiveArea = (poly) =>
  poly.length >= 3 &&
  poly.some((q, i) => {
    const a = poly[(i + 1) % poly.length],
      b = poly[(i + 2) % poly.length];
    return (
      (a[0] * q[3] - q[0] * a[3]) * (b[1] * q[3] - q[1] * b[3]) !==
      (a[1] * q[3] - q[1] * a[3]) * (b[0] * q[3] - q[0] * b[3])
    );
  });
function intersection(poly, bounds) {
  for (let j = 0; j < 4; j++) {
    const q = bounds[j],
      k = j >> 1,
      s = j % 2 ? -1n : 1n;
    const heights = poly.map((p) => s * (p[k] * q.d - p[3] * q.n));
    if (heights.every((h) => h <= 0n)) return false;
    if (heights.some((h) => h < 0n)) poly = cut(poly, heights)[0];
  }
  return positiveArea(poly);
}
export function prepareSelector(packet, w, {clipMixed = false, restoreSplits = false} = {}) {
  const t = performance.now(),
    top = opticalTopology(w.shapes, packet.room.lightPosition),
    live = new Set(packet.live),
    coarse = restoreSplits && packet.options?.split>1 ? buildCharts(w,packet.options).charts : [],
    program = [],
    unresolved = [];
  if (top.components !== packet.domains) throw Error('Changed optical domains');
  for (const [id, shape] of packet.room.rectangles.entries()) {
    const { center, axisU, axisV } = sheetChart(shape),
      normal = crossQ(axisU, axisV);
    const dual = [crossQ(axisV, normal), crossQ(normal, axisU)].map((ray) =>
      ray.map((v) => divQ(v, dotQ(normal, normal))),
    );
    const f = w.faces[id],
      both = top.traces[id].map((trace) => ({
        ...trace,
        uv: trace.polygon.map((p) =>
          dual.map((a) =>
            dotQ(
              a,
              raw(p).map((v, k) => subQ(v, center[k])),
            ),
          ),
        ),
      }));
    for (const sign of [-1, 1]) {
      const tracks = both.map((s) => ({ ...s, dark: !live.has(sign === 1 ? s.front : s.back) }));
      if (!tracks.some((s) => s.dark) || !tracks.some((s) => !s.dark)) continue;
      const cs = packet.charts.filter((c) => c.owner === id && c.sign === sign);
      if (cs.some((c) => c.uvQuad || c.polarSheet)) {
        unresolved.push({ id, sign, reason: 'Nonrectangular material chart' });
        continue;
      }
      const cuts = [new Map(), new Map()];
      // buildCharts obtains these split numbers from numeric trace vertices; recover their exact provenance.
      for (const s of tracks.filter((s) => s.dark))
        for (const [i, v] of s.vertices.entries()) {
          const off = sub(v, f.center);
          [f.dualU, f.dualV].forEach((a, k) => {
            const uv = dotF(a, off),
              value = s.uv[i][k];
            if (!cuts[k].has(uv)) cuts[k].set(uv, new Map());
            cuts[k].get(uv).set(key(value), value);
          });
        }
      if(restoreSplits==='complete')for(const cs of cuts)for(const end of [-1,1]){
        const q=exact(end);
        if(!cs.has(end))cs.set(end,new Map());
        cs.get(end).set(key(q),q);
      }
      const restored=[];
      // Thread 3's uniform grading evaluates the upper endpoint as lo+(hi-lo)*n/n.
      // Reconstruct that actual binary operation on its original parent rectangle.
      // Graded children retain these endpoints even when cut further on the other axis.
      for(const c of coarse){
        if(c.owner!==id||c.sign!==sign||c.dead||!c.bounds)continue;
        for(let k=0;k<2;k++){
          const [lo,hi]=c.bounds.slice(2*k,2*k+2);
          const count=Math.max(1,Math.ceil((hi-lo)*packet.options.split/2-1e-9));
          const end=lo+(hi-lo)*count/count,physical=cuts[k].get(hi);
          if(end===hi||!physical)continue;
          if(!cuts[k].has(end))cuts[k].set(end,new Map());
          for(const [id,q] of physical)cuts[k].get(end).set(id,q);
          restored.push({axis:k,parent:[lo,hi],divisions:count,graded:end});
        }
      }
      const features = [],
        ids = new Map();
      const line = (axis, bound) => {
        const q = dual[axis],
          constant = subQ(exact(0), addQ(dotQ(q, center), bound));
        const row = point([...q, constant]).slice(0, 4),
          h = primitive(row).map(String),
          k = h.join(',');
        if (!ids.has(k)) {
          ids.set(k, features.length);
          features.push(h);
        }
        return ids.get(k);
      };
      const cells = [];
      const apertures = [];
      const apertureIds = new Map();
      // Isolated interior dark components have live boundary traces. Their open
      // interiors alone are excluded; adjacent dark components use the full live union.
      const dark=tracks.filter(t=>t.dark);
      const boxes=dark.map(t=>[0,1].map(axis=>{
        const a=t.uv.map(p=>p[axis]).sort(cmp);return [a[0],a.at(-1)];
      }));
      const isolated=boxes.every((b,i)=>b.every(([l,h])=>cmp(l,exact(-1))>0&&cmp(h,exact(1))<0)&&
        boxes.slice(0,i).every(a=>[0,1].some(k=>cmp(a[k][1],b[k][0])<0||cmp(b[k][1],a[k][0])<0)));
      // Lift each exact convex optical trace to world-space half-planes on the receiver.
      const aperture = (track) => {
        if (apertureIds.has(track)) return apertureIds.get(track);
        const polygon=track.polygon.map(raw),rows=[];
        for (const [j,a] of polygon.entries()) {
          const b=polygon[(j+1)%polygon.length],tangent=b.map((x,k)=>subQ(x,a[k]));
          const inward=crossQ(normal,tangent),constant=subQ(exact(0),dotQ(inward,a));
          const vals=polygon.map(p=>addQ(dotQ(inward,p),constant).n);
          const pos=vals.some(x=>x>0n),neg=vals.some(x=>x<0n);
          if(pos&&neg)throw Error('Nonconvex optical trace');
          if(!pos&&!neg)continue;
          rows.push(primitive(point([...inward,constant]).slice(0,4),pos?1n:-1n).map(String));
        }
        if(rows.length<3)throw Error('Degenerate optical trace');
        const i=apertures.length;apertureIds.set(track,i);apertures.push(rows);return i;
      };
      let reason = null, witness;
      for (const c of cs) {
        const ends = c.bounds.map((x, j) => {
          if (x === -1 || x === 1) return exact(x);
          const prov = cuts[j >> 1].get(x);
          if (prov?.size === 1) return prov.values().next().value;
          if (prov?.size > 1) reason = 'Multiple physical cuts round to one chart coordinate';
          // An artificial chart edge is an authored split in the native frame.
          const geom = sheetChart(shape),
            axis = [geom.axisU, geom.axisV][j >> 1];
          const axisOther = [geom.axisV, geom.axisU][j >> 1];
          const native = [shape.axisU, shape.axisV].map((a) => a.map(exact)),
            n = crossQ(...native),
            nu = [crossQ(native[1], n), crossQ(n, native[0])][j >> 1].map((v) => divQ(v, dotQ(n, n)));
          if (dotQ(nu, axisOther).n) reason = 'Native chart edge is oblique in the physical chart';
          return divQ(
            subQ(
              exact(x),
              dotQ(
                nu,
                geom.center.map((q, k) => subQ(q, exact(shape.center[k]))),
              ),
            ),
            dotQ(nu, axis),
          );
        });
        if (reason) break;
        const domain = tracks.filter((s) =>
          intersection(
            s.uv.map((v) => point([...v, exact(0)])),
            ends,
          ),
        );
        const mixed=domain.some(t=>t.dark) && domain.some(t=>!t.dark);
        const bounded=clipMixed && mixed && !c.dead && !c.buried && !packet.occupiedVolumes?.[id]?.length;
        if (domain.length === 0 || (!bounded && domain.some((t) => t.dark !== c.dead))) {
          reason = 'A chart crosses a physical support boundary';
          witness={off:c.off,bounds:c.bounds,dead:c.dead,buried:Boolean(c.buried),overlap:domain.map(t=>t.dark?'dark':'lit')};
          break;
        }
        cells.push({
          off: c.off,
          dead: c.dead,
          bounds: c.bounds,
          exact: ends.map(key),
          ...(bounded && {apertures:(isolated?dark:tracks.filter(t=>!t.dark)).map(aperture)}),
          lines: ends.map((v, j) => line(j >> 1, v)),
        });
      }
      if (reason) unresolved.push({ id, sign, reason, ...(witness&&{witness}) });
      else program.push({ id, sign, features, cells, ...(restored.length&&{restored}), ...(apertures.length && {apertures,exclude_interior:isolated}) });
    }
  }
  return {
    geometry: geometrySignature(packet.room),
    live: [...live],
    program,
    unresolved,
    prepareMs: performance.now() - t,
  };
}
function feature(row) {
  const r = row.map(BigInt),
    axis = r.slice(0, 3).flatMap((v, k) => (v ? [k] : []));
  if (axis.length === 1) {
    const k = axis[0],
      t = exact({ n: -r[3], d: r[k] }),
      near = roundedNumber(t),
      tie = cmp(exact(near), t),
      s = r[k] > 0n ? 1 : -1;
    return (p) => (p[k] === near ? tie : p[k] < near ? -1 : 1) * s;
  }
  const scale = 1n << BigInt(Math.max(...r.map((v) => (v < 0n ? -v : v).toString(2).length)));
  const a = r.map((n) => roundedNumber({ n, d: scale }));
  return (p) => {
    const v = a[0] * p[0] + a[1] * p[1] + a[2] * p[2] + a[3],
      err = 16 * Number.EPSILON * (1 + Math.abs(p[0]) + Math.abs(p[1]) + Math.abs(p[2]));
    if (Math.abs(v) > err) return Math.sign(v);
    const q = dot(r, point(p));
    return q < 0n ? -1 : q > 0n ? 1 : 0;
  };
}
export function bindSelector(raw, P, F) {
  if (raw.geometry !== geometrySignature(P.room) || String(raw.live) !== String(P.live))
    throw Error('Different geometry or illuminated domains');
  const programs = new Map();
  for (const s of raw.program) {
    const cs = P.charts.filter((c) => c.owner === s.id && c.sign === s.sign);
    if (
      cs.length !== s.cells.length ||
      cs.some(
        (c, i) =>
          c.dead !== s.cells[i].dead || c.off !== s.cells[i].off || String(c.bounds) !== String(s.cells[i].bounds),
      )
    )
      throw Error('Different native partition');
    programs.set(2 * s.id + Number(s.sign < 0), {
      lines: s.features.map(feature),
      apertures:s.apertures?.map(poly=>poly.map(feature)),excludeInterior:s.exclude_interior,
      cells: s.cells.flatMap((c, i) => (c.dead ? [] : [{ lines: c.lines, c: cs[i], apertures:c.apertures }])),
    });
  }
  const clip = (x) => Math.max(-1, Math.min(1, x));
  return (id, p, n) => {
    const f = F.w.faces[id];
    if (!f) return F.locate(id, p, n);
    const s = programs.get(2 * id + Number(dotF(n, f.normal) <= 0));
    if (!s) return F.locate(id, p, n);
    const h = s.lines.map((line) => line(p));
    const m = s.cells.find(({ lines: [a, b, c, d],apertures }) => h[a] >= 0 && h[b] <= 0 && h[c] >= 0 && h[d] <= 0 &&
        (!apertures || (s.excludeInterior ? !apertures.some(i=>s.apertures[i].every(test=>test(p)>0)) : apertures.some(i=>s.apertures[i].every(test=>test(p)>=0)))));
    if (!m) return null;
    const [a, b, c, d] = m.c.bounds,
      v = sub(p, f.center);
    const hit = [
      m.c,
      clip((2 * dotF(f.dualU, v) - a - b) / (b - a)),
      clip((2 * dotF(f.dualV, v) - c - d) / (d - c)),
    ];
    hit.surface = [p, n];
    return hit;
  };
}
