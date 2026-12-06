import {exactBoxGeometry} from '../rounded-box.js';
import {sheetCoordinate} from '../sheet-geometry.js';
// Directional exterior radiance on the real pane and one integral of that
// same field on an arbitrary interior receiving domain.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { exact, subQ, addQ, absQ, dotQ, crossQ, divQ } from '../authored-scalar.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { possibleFlightOrigin, clearBoxFlight } from './convex-flight-clearance.js';
import { finiteWindowSources } from './finite-window-sources.js';
import { sphereWindowLight, sphereSheetReceiver } from './sphere-window-light.js';
import { sphereEmitterPupil, bindSpherePupil } from './sphere-emitter-pupil.js';
import { sphereSpatialTransfer } from './sphere-spatial-transfer.js';
const axes = [0, 1, 2],
  zero = () => [0, 0, 0],
  neg = (v) => [-v[1], -v[0]],
  sub = (a, b) => add(a, neg(b));
const dot = (a, b) => axes.reduce((s, j) => add(s, mul(a[j], b[j])), I(0));
const far2 = (v) =>
  v.reduce((s, x) => {
    const a = I(Math.max(-x[0], x[1]));
    return add(s, mul(a, a));
  }, I(0));
const product = (a, b, e) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const sum = (a, b, e) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
const contained = (small, big) => small.every(([a, b], j) => a > big[j][0] && b < big[j][1]);
const disjoint = (a, b) => a[0] > b[1] || b[0] > a[1];
function wallAtBoundary(sheet, gate, shell, k) {
  return sheet?.range.some(
    ([l, h], j) =>
      !subQ(l, h).n &&
      (!subQ(l, shell[j][0]).n || !subQ(h, shell[j][1]).n) &&
      (j === k || (subQ(gate.range[j][0], shell[j][0]).n > 0n && subQ(shell[j][1], gate.range[j][1]).n > 0n)),
  );
}
// Every admitted collector lies in this face's slope opening. Discard
// stops outside it once, and retain only the axes that can still cut it.
function blockersFor(face, blocks, k, sign, t) {
  const result = [];
  for (const box of blocks) {
    const gap = mul(I(sign), sub(box[k], face.cell[k]));
    const angles = gap[0] > 0 ? t.map((j) => div(sub(box[j], face.cell[j]), gap)) : undefined;
    if (angles?.some((v, i) => disjoint(v, face.slopes[i]))) continue;
    result.push({ box, angles: angles && !contained(face.slopes, angles) ? angles : undefined });
  }
  return result;
}
export function exteriorWindowField(
  bodies,
  sources,
  gate,
  pane,
  tint,
  sheets,
  obstacles,
  shell,
  sigma,
  solids,
  lampIds,
  rounded = [],
  sourceShutter,
  medium,
) {
  const k = pane.axis,
    sign = pane.inward,
    t = axes.filter((j) => j !== k);
  const blocks = obstacles.filter(
    (o) =>
      o.receiver !== pane.id &&
      !wallAtBoundary(sheets[o.receiver], gate, shell, k) &&
      mul(I(sign), sub(o[k], gate.box[k]))[1] > 0,
  );
  const inside = new Map(
    solids.flatMap((s, i) =>
      s.vertices.every((v) =>
        v.every((p, j) => subQ(exact(p), shell[j][0]).n >= 0n && subQ(shell[j][1], exact(p)).n >= 0n),
      )
        ? [[s, obstacles[sheets.length + i]]]
        : [],
    ),
  );
  for(const [i,b] of rounded.entries()){
    if(b.material?.kind!=='dielectric'||!b.halfSize.every(x=>x===b.radius))continue;
    const {center,radius}=exactBoxGeometry(b);
    if(center.every((x,j)=>subQ(subQ(x,radius),shell[j][0]).n>=0n&&subQ(shell[j][1],addQ(x,radius)).n>=0n))
      inside.set(b,obstacles[sheets.length+solids.length+i]);
  }
  const norm2 = dotQ(gate.normal, gate.normal);
  const coordinates = [crossQ(gate.chart.axisV, gate.normal), crossQ(gate.normal, gate.chart.axisU)].map(
    (v) => v.map((q) => I(divQ(q, norm2))),
  );
  const all = bodies.map((b, i) => ({
    box: b.box,
    faces: b.faces.map((f, j) => ({
      ...f,
      blockers: blockersFor(f, blocks, k, sign, t),
      lights: sources.map((s) => s.terms[i].outgoing[j]),
      primary: sources.map((s) => b.color.map(v => product(v,s.terms[i].faces[j],0))),
    })),
  }));
  const nativePupils = new WeakMap();
  // A complete facet receives every exterior diffuse body through the
  // same pane pupil after a change in the finite emitters' spectra.
  function incomingGeometry(cell, normal, footprint) {
    if (footprint && nativePupils.has(footprint)) return nativePupils.get(footprint);
    const pupil = finitePupilMeasure(gate, cell, normal), terms = [];
    for (const [j, b] of bodies.entries()) {
      const d = cell.map((v, i) => sub(v, b.box[i])),
        q = cell.map((v, i) => sub(v, b.measure.centre[i]));
      const r2 = d.reduce((v, x) => {
        const h = I(Math.max(0, x[0], -x[1]));
        return add(v, mul(h, h));
      }, I(0))[0];
      const facing = -dot(normal, d)[0];
      if (facing <= 0) continue;
      const area = b.measure.projectedArea(q)[1];
      const G = r2 > 0 ? div(I(facing), mul(pi, mul(I(r2), I(r2))))[1] : Infinity;
      for (const [i, s] of sources.entries()) {
        const link = s.terms[j],
          first = link.primary.weighted(q, area);
        const whole = zero(), straight = zero();
        for (const c of axes) {
          const M = s.common[c],
            rho = b.color[c],
            direct = product(first, rho, 1);
          const rest = sum(
            product(area, M, 1),
            product(Math.max(0, sub(I(1), I(M))[1]), sum(first, product(area, link.reflected, 1), 1), 1),
            1,
          );
          const total = Math.min(product(area, s.peaks[j][c], 1), product(rho, rest, 1));
          const cap = product(pupil, s.peaks[j][c], 1);
          whole[c] = Number.isFinite(G) ? Math.min(cap, product(total, G, 1)) : cap;
          straight[c] = Number.isFinite(G) ? Math.min(cap, product(direct, G, 1)) : cap;
        }
        terms.push({ lamp: i, whole, straight });
      }
    }
    const result = {pupil,terms};
    if (footprint) nativePupils.set(footprint,result);
    return result;
  }
  let directGeometry;
  const pupils=new Map();
  function unitPupil(ball,id){
    const owner=inside.get(ball),law=ball?.material;
    if(!owner||!lampIds.includes(id)||law?.kind!=='dielectric'||law.scattering?.some(Boolean)||
      !(law.ior>=1&&Number.isFinite(law.ior))||law.absorption?.length!==3||
      !law.absorption.every(x=>Number.isFinite(x)&&x>=0)||!ball.halfSize?.every(x=>x===ball.radius))return;
    if(!pupils.has(ball))pupils.set(ball,new Map());
    const byLamp=pupils.get(ball);
    if(!byLamp.has(id))byLamp.set(id,sphereEmitterPupil(exactBoxGeometry(ball),law,owner,gate,pane,tint,sigma,
      sheets[id],obstacles,rounded,id,sourceShutter?.(id,pane.id),sheets));
    return byLamp.get(id);
  }
  function bind(weights) {
    const mix = (read, e) =>
      axes.map((c) => sources.reduce((s, _, i) => sum(s, product(weights[i][c], read(i)[c], e), e), 0));
    const fields = all.map((b, j) => ({
      box: b.box,
      peak: mix((i) => sources[i].peaks[j], 1),
      faces: b.faces.map((f) => ({
        f, L: mix((i) => f.lights[i], 0), primary: mix(i => f.primary[i],0),
      })).filter(({ L }) => L.some(Boolean)),
    }));
    function readUV(u, v, w) {
      if (
        ![u, v].every((a) => Number.isFinite(a) && Math.abs(a) <= 1) ||
        w?.length !== 3 ||
        !w.every(Number.isFinite) ||
        !w.some(Boolean)
      )
        return;
      const p = gate.origin.map((x, j) =>
        add(x, add(mul(I(u), I(gate.chart.axisU[j])), mul(I(v), I(gate.chart.axisV[j])))),
      );
      return readPhysical(p, w.map(I));
    }
    function readPhysical(p, wo, polarized = false) {
      const h = sign > 0 ? wo[k] : neg(wo[k]),
        lower = zero(),
        upper = zero();
      if (h[1] <= 0) return [lower, upper];
      if (h[0] <= 0) return [lower, peak.slice()];
      const angles = t.map((j) => div(wo[j], h));
      for (const b of fields) {
        const d = mul(I(sign), sub(p[k], b.box[k]));
        if (t.some((j, i) => disjoint(sub(p[j], mul(d, angles[i])), b.box[j]))) continue;
        for (const c of axes) upper[c] = Math.max(upper[c], b.peak[c]);
        for (const { f, L } of b.faces)
          if (contained(angles, f.slopes) && f.sees(p, wo)) {
            for (const c of axes) lower[c] = Math.max(lower[c], L[c]);
          }
      }
      if (!upper.some(Boolean)) return [lower, upper];
      const norm = sqrt(dot(wo, wo)),
        cos = norm[0] > 0 ? div(h, norm) : [0, 1];
      const R = pane.law.range([Math.max(0, cos[0]), Math.min(1, cos[1])], polarized);
      const T = sub(I(1), R);
      return [
        lower.map((v, c) => product(v, product(tint[c], T[0], 0), 0)),
        upper.map((v, c) => product(v, product(tint[c], T[1], 1), 1)),
      ];
    }
    function collect(cell, normal, owner, transmission, directLower) {
      const low = zero();
      for (const b of fields)
        for (const { f, L, primary } of b.faces) {
          const d = cell.map((v, j) => sub(v, f.cell[j])),
            h = mul(I(sign), d[k]);
          if (h[0] <= 0) continue;
          const a = t.map((j) => div(d[j], h));
          if (!contained(a, f.slopes)) continue;
          const H = dot(f.normal, d)[0],
            G = -dot(normal, d)[1];
          if (!(H > 0 && G > 0)) continue;
          const blocks = ({ box, angles }) =>
            (box.receiver ?? box) !== owner &&
            !axes.some((j) =>
              (f.cell[j][1] < box[j][0] && cell[j][1] < box[j][0]) ||
              (f.cell[j][0] > box[j][1] && cell[j][0] > box[j][1])) &&
            !angles?.some((v, i) => disjoint(v, a[i]));
          let area = f.area;
          if (f.blockers.some(blocks)) {
            if (!transmission || !f.axisSpan) continue;
            const { axis, from, to } = f.axisSpan;
            const shadows = f.blockers
              .filter(blocks)
              .map((b) => possibleFlightOrigin(f.cell, cell, b.box, axis))
              .filter(Boolean)
              .sort((v, w) => v[0] - w[0]);
            let left = from,
              clear = I(0);
            for (const [a, b] of shadows) {
              if (a > left) clear = add(clear, sub(I(Math.min(a, to)), I(left)));
              left = Math.min(to, Math.max(left, b));
              if (left >= to) break;
            }
            if (to > left) clear = add(clear, sub(I(to), I(left)));
            if (clear[0] <= 0) continue;
            const width = sub(I(f.cell[axis][1]), I(f.cell[axis][0]));
            area = mul(area, div(clear, width));
          }
          const d2 = far2(d),
            r = sqrt(d2),
            cos = div(h, r);
          const R = pane.law.range([Math.max(0, cos[0]), 1]);
          const density = div(mul(area, mul(I(H), I(G))), mul(pi, mul(d2, d2)))[0];
          let gain = product(density, sub(I(1), I(R[1]))[0], 0);
          if (transmission) gain = product(gain, transmission(Math.max(0, div(I(G), r)[0])), 0);
          for (const c of axes)
            if (L[c] && gain) {
              const air = beerEnclosure(mul(sigma[c], r)[1])[0];
              const weight = product(tint[c], product(gain, air, 0), 0);
              low[c] = sum(low[c], product(L[c], weight, 0), 0);
              if(directLower)directLower[c]=sum(directLower[c],product(primary[c],weight,0),0);
            }
        }
      return low;
    }
    const peak = axes.map((c) => Math.max(...fields.map((b) => b.peak[c])));
    function incomingBounds(cell, normal, footprint) {
      const {pupil, terms} = incomingGeometry(cell, normal, footprint);
      const whole = zero(), straight = zero();
      for (const row of terms) for (const c of axes) {
        const scale = product(weights[row.lamp][c], tint[c], 1);
        whole[c] = sum(whole[c], product(scale,row.whole[c],1),1);
        straight[c] = sum(straight[c], product(scale,row.straight[c],1),1);
      }
      const high = whole.map((v, c) => Math.min(v, product(pupil, product(tint[c], peak[c], 1), 1)));
      return { high, direct: straight.map((v, c) => Math.min(v, high[c])) };
    }
    function receiver(position, direction, halfExtent = [0, 0, 0]) {
      if (
        ![position, direction, halfExtent].every((v) => v?.length === 3 && v.every(Number.isFinite)) ||
        halfExtent.some((x) => x < 0) ||
        !direction.some(Boolean)
      )
        return;
      const cell = position.map((v, j) =>
        halfExtent[j] ? add(I(v), [-halfExtent[j], halfExtent[j]]) : I(v),
      );
      if (cell.some(([a, b], j) => a < I(shell[j][0])[1] || b > I(shell[j][1])[0])) return;
      const n = direction.map(I),
        length = sqrt(dot(n, n));
      if (length[0] <= 0) return;
      const normal = n.map((q) => div(q, length));
      return { cell, normal };
    }
    function inspectAt(position, direction, halfExtent) {
      const target = receiver(position, direction, halfExtent);
      if (!target) return;
      const { cell, normal } = target;
      const incoming = incomingBounds(cell, normal);
      const directLower=zero();
      return { bounds: [collect(cell, normal, undefined, undefined, directLower), incoming.high], directLower, directUpper: incoming.direct };
    }
    function pullFromPane(solid, read, cap) {
      const owner = inside.get(solid);
      if (!owner) return;
      const block = blocks.filter((o) => o !== owner),
        range = [zero(), cap];
      return {
        range,
        at(face, cell, d) {
          const inward = sign > 0 ? neg(d[k]) : d[k];
          if (inward[1] <= 0) return [zero(), zero()];
          if (inward[0] <= 0) return range;
          const depth = mul(I(sign), sub(cell[k], gate.box[k])),
            lambda = div(depth, inward);
          if (lambda[1] <= 0) return [zero(), zero()];
          if (lambda[0] <= 0) return range;
          const p = cell.map((q, j) => (j === k ? gate.box[k] : add(q, mul(lambda, d[j]))));
          const offset = p.map((v, j) => sub(v, gate.origin[j])),
            uv = coordinates.map((row) => dot(row, offset));
          if (uv.some(([a, b]) => a > 1 || b < -1)) return [zero(), zero()];
          const [lo, high] = read(p, d.map(neg), true);
          const hi = high.map((v, c) => Math.min(cap[c], v));
          if (!lo.some(Boolean) || uv.some(([a, b]) => a < -1 || b > 1) || !clearBoxFlight(cell, p, block))
            return [zero(), hi];
          const length = mul(lambda, sqrt(far2(d)));
          return [lo.map((v, c) => product(v, beerEnclosure(mul(length, sigma[c])[1])[0], 0)), hi];
        },
      };
    }
    let combined;
    const base = {
      readUV,
      collect,
      collectInto(solid, cell, normal, transmission) {
        const owner = inside.get(solid);
        if (!owner) return;
        return collect(cell, normal, owner, transmission);
      },
      pullFromPane,
      incidentOn: (solid) =>
        pullFromPane(
          solid,
          readPhysical,
          peak.map((v, c) => product(tint[c], v, 1)),
        ),
      incidentUpper: (cell, normal) => incomingBounds(cell, normal).high,
      outwardFrom(
        solid,
        donors,
        cap,
        transmission,
        directionalUpper,
        projected,
        incidentPower,
        volumeSource,
      ) {
        const owner = inside.get(solid);
        if (!owner) return;
        const blocks = obstacles.filter(
          (o) => o !== owner && !wallAtBoundary(sheets[o.receiver], gate, shell, k),
        );
        function read(cell, normal, terminal) {
          const low = zero(),
            high = zero();
          for (const { f, whole, cell: Y, source, depth } of donors) {
            const full = cell.map((v, j) => sub(v, whole[j]));
            const height = dot(
              f.normal,
              cell.map((v, j) => sub(v, I(f.origin[j]))),
            );
            const fullH = height[1],
              fullG = -dot(normal, full)[0];
            if (!(fullH > 0 && fullG > 0)) continue;
            const r2 = full.reduce((v, x) => {
              const l = I(Math.max(0, x[0], -x[1]));
              return add(v, mul(l, l));
            }, I(0))[0];
            let possible =
              r2 > 0
                ? Math.min(1, div(mul(f.area, mul(I(fullG), I(fullH))), mul(pi, mul(I(r2), I(r2))))[1])
                : 1;
            if (projected && height[0] > 0) {
              const h = I(height[0]);
              possible = Math.min(possible, div(f.area, add(mul(pi, mul(h, h)), f.area))[1]);
            }
            const local = directionalUpper ? directionalUpper(f, full) : cap;
            const mu = projected && height[0] > 0 ? Math.max(0, div(I(height[0]), sqrt(far2(full)))[0]) : 0;
            const integral = projected?.(possible, mu);
            for (const c of axes)
              high[c] = Math.min(
                cap[c],
                sum(high[c], Math.min(integral?.[c] ?? Infinity, product(possible, local[c], 1)), 1),
              );
            const d = cell.map((v, j) => sub(v, Y[j])),
              H = dot(f.normal, d)[0],
              G = -dot(normal, d)[1];
            if (
              !(H > 0 && G > 0) ||
              (!volumeSource && !source.some(Boolean)) ||
              !clearBoxFlight(Y, cell, blocks, terminal)
            )
              continue;
            const D = far2(d),
              length = sqrt(D),
              T = transmission(Math.max(0, div(I(H), length)[0]));
            const scale = div(mul(I(0.25), mul(f.area, mul(I(H), I(G)))), mul(pi, mul(D, D)))[0];
            const localVolume = volumeSource?.(f, Y, d, depth);
            for (const c of axes) {
              const air = beerEnclosure(mul(length, sigma[c])[1])[0];
              low[c] = sum(
                low[c],
                product(sum(source[c], localVolume?.[c] ?? 0, 0), product(T, product(scale, air, 0), 0), 0),
                0,
              );
            }
          }
          return [low, high];
        }
        return {
          across(position, axisU, axisV) {
            if (
              !incidentPower ||
              ![position, axisU, axisV].every((v) => v?.length === 3 && v.every(Number.isFinite))
            )
              return;
            const p = position.map(exact),
              u = axisU.map(exact),
              v = axisV.map(exact),
              n = crossQ(u, v);
            if (!n.some((q) => q.n)) return;
            const limits = p.map((q, j) => {
              const e = addQ(absQ(u[j]), absQ(v[j]));
              return [subQ(q, e), addQ(q, e)];
            });
            if (limits.some(([l, h], j) => subQ(l, shell[j][0]).n < 0n || subQ(h, shell[j][1]).n > 0n))
              return;
            const ahead = donors.flatMap(({ f }) =>
              f.points.map(
                (z) =>
                  dotQ(
                    n,
                    z.map((x, j) => subQ(x, p[j])),
                  ).n,
              ),
            );
            if (ahead.every((x) => x <= 0n)) return [zero(), zero()];
            if (ahead.some((x) => x <= 0n)) return;
            const cell = limits.map(([l, h]) => [I(l)[0], I(h)[1]]),
              jacobian = sqrt(I(dotQ(n, n)));
            const [low, high] = read(
              cell,
              n.map((q) => div(I(q), jacobian)),
            );
            const measure = mul(pi, mul(I(4), jacobian));
            return [low, high.map((q, c) => Math.min(q, div(I(incidentPower[c]), measure)[1]))];
          },
          at(position, direction, halfExtent) {
            const q = receiver(position, direction, halfExtent);
            return q && read(q.cell, q.normal);
          },
          onSurface(id, side, u, v) {
            const g = sheets[id];
            if (!g || ![1, -1].includes(side) || ![u, v].every(sheetCoordinate))
              return;
            const cell = g.origin.map((x, j) =>
              add(x, add(mul(I(u), I(g.chart.axisU[j])), mul(I(v), I(g.chart.axisV[j])))),
            );
            if (cell.some((r, j) => r[0] > I(shell[j][1])[1] || r[1] < I(shell[j][0])[0])) return;
            return read(
              cell,
              g.unit.map((q) => (side === 1 ? q : neg(q))),
              id,
            );
          },
        };
      },
      inspectAt,
      collectAt: (p, n, h) => inspectAt(p, n, h)?.bounds,
      faces: fields.reduce((s, b) => s + b.faces.length, 0),
    };
    base.withDirectEmitters = () => {
      if (combined) return combined;
      directGeometry ??= finiteWindowSources(
        gate,
        pane,
        tint,
        lampIds,
        sheets,
        obstacles,
        shell,
        sigma,
        bodies,
        sourceShutter,
      );
      const direct = directGeometry(weights);
      // Each physical sphere has one chart geometry across emitters and
      // receiving sheets in this immutable room binding.
      const charts = new WeakMap();
      function planesFor(ball) {
        if (!charts.has(ball)) charts.set(ball, new Map());
        return charts.get(ball);
      }
      const cap = peak.map((v, c) => product(tint[c], Math.max(v, ...weights.map((w) => w[c])), 1));
      function read(p, w, polarized) {
        const a = readPhysical(p, w, polarized),
          b = direct.read(p, w, polarized);
        return [a[0].map((v, c) => sum(v, b[0][c], 0)), a[1].map((v, c) => Math.max(v, b[1][c]))];
      }
      combined = {
        transmittedAt: read,
        directAirMean: direct.airMean,
        sphereEmitter(ball,id) {
          const i=lampIds.indexOf(id),owner=inside.get(ball);
          if(i<0||!owner)return;
          const shutter=sourceShutter?.(id,pane.id),pupil=bindSpherePupil(unitPupil(ball,id),weights[i]);
          const field=sphereWindowLight(ball,owner,gate,pane,tint,sigma,sheets,obstacles,rounded,id,weights[i],shutter,pupil,medium,planesFor(ball));
          if(field)field.onSheet=sphereSpatialTransfer(exactBoxGeometry(ball),ball.material,owner,gate,pane,tint,sigma,sheets[id],weights[i],obstacles,sheets,shell,shutter,pupil);
          return field;
        },
        sphereReceiver(ball,id) {
          return sphereSheetReceiver(ball,inside.get(ball),id,sigma,sheets,obstacles,rounded,shell,medium,planesFor(ball));
        },
        readUV(u, v, w) {
          if (
            ![u, v].every((q) => Number.isFinite(q) && Math.abs(q) <= 1) ||
            w?.length !== 3 ||
            !w.every(Number.isFinite) ||
            !w.some(Boolean)
          )
            return;
          if (w[k] * sign <= 0) return [zero(), zero()];
          const p = gate.origin.map((x, j) =>
            add(x, add(mul(I(u), I(gate.chart.axisU[j])), mul(I(v), I(gate.chart.axisV[j])))),
          );
          return read(p, w.map(I), false);
        },
        incidentOn(solid) {
          const box = inside.get(solid);
          if (!box) return;
          const local = direct.cap(box),
            diffuse = peak.map((v, c) => product(tint[c], v, 1));
          const input = pullFromPane(
            solid,
            read,
            local.map((v, c) => Math.max(v, diffuse[c])),
          );
          input.components = [{ peak: diffuse }, ...direct.components(box)];
          return input;
        },
        collectInto(solid, cell, n, transmit, normalTransmission, footprint) {
          const owner = inside.get(solid);
          if (!owner) return;
          const a = collect(cell, n, owner, transmit),
            b = direct.illuminate(cell, n, owner, transmit, normalTransmission, footprint);
          return a.map((v, c) => sum(v, b[c], 0));
        },
        facetSupply(solid, f, cell, transmit, footprint) {
          const owner = inside.get(solid);
          return owner && direct.facetSupply(f, cell, owner, transmit, footprint);
        },
        incidentUpper(cell, n, footprint) {
          const a = incomingBounds(cell, n, footprint).high,
            b = direct.upper(cell, n, footprint);
          return a.map((v, c) => Math.min(cap[c], sum(v, b[c], 1)));
        },
        outwardFrom: base.outwardFrom,
      };
      return combined;
    };
    return base;
  }
  bind.unitPupil=unitPupil;
  return bind;
}
