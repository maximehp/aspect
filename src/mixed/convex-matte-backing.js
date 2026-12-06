// First delivery from an arbitrary isotropic interior collision, across
// a refracting rectangular base to a finite diffuse backing and back.
import { exact, addQ, subQ, mulQ, divQ, absQ, dotQ, crossQ } from '../authored-scalar.js';
import {
  interval as I,
  add,
  mul,
  div,
  sqrt,
  angle,
  logRatio,
  pi,
  beerEnclosure,
} from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { clearBoxFlight } from './convex-flight-clearance.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0),
  sub = (a, b) => add(a, [-b[1], -b[0]]);
const diff = (p, q) => p.map((v, j) => subQ(v, q[j]));
const dot = (p, q) => axes.reduce((v, j) => add(v, mul(p[j], q[j])), zero);
const sq = (q) => mul(q, q);
const box = (P) =>
  axes.map((j) => [Math.min(...P.map((p) => I(p[j])[0])), Math.max(...P.map((p) => I(p[j])[1]))]);
const times = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[0]) : 0);
const plus = (a, b) => (a && b ? Math.max(0, add(I(a), I(b))[0]) : a || b);
function rectangularBase(f, faces, points) {
  const P = f.points;
  if (P.length !== 4) return;
  const U = diff(P[1], P[0]),
    V = diff(P[3], P[0]);
  if (dotQ(U, V).n || diff(P[2], P[1]).some((q, i) => subQ(q, V[i]).n)) return;
  for (const e of [U, V]) {
    const width = dotQ(e, e);
    if (
      points.some((p) => {
        const t = dotQ(e, diff(p, P[0]));
        return t.n < 0n || subQ(t, width).n > 0n;
      })
    )
      return;
  }
  const width = Math.min(sqrt(I(dotQ(U, U)))[0], sqrt(I(dotQ(V, V)))[0]);
  const height = Math.max(...points.map((p) => div(I(dotQ(f.raw, diff(f.origin, p))), f.metric)[1]));
  const depths = faces.flatMap((g) => {
    const facing = dotQ(g.raw, f.raw);
    if (facing.n >= 0n) return [];
    return P.map((p) => mul(I(divQ(dotQ(g.raw, diff(g.origin, p)), absQ(facing))), f.metric)[0]);
  });
  if (!depths.length) return;
  return { width, height, core: Math.max(0, Math.min(...depths)) };
}
export function backingFootprint(f, chart, blocks, id, owner) {
  const raw = crossQ(chart.axisU, chart.axisV),
    a2 = dotQ(raw, raw);
  if (!a2.n || crossQ(raw, f.raw).some((q) => q.n)) return;
  const z = divQ(dotQ(raw, diff(chart.center, f.origin)), dotQ(raw, f.raw));
  if (z.n <= 0n) return;
  const shifted = f.points.map((p) => p.map((v, j) => addQ(v, mulQ(f.raw[j], z))));
  const dual = [crossQ(chart.axisV, raw), crossQ(raw, chart.axisU)];
  if (shifted.some((p) => dual.some((e) => subQ(absQ(dotQ(e, diff(p, chart.center))), a2).n > 0n))) return;
  const obstacles = blocks.filter((o, i) => i !== owner && o.receiver !== id);
  if (!clearBoxFlight(box(f.points), box(shifted), obstacles)) return;
  // Physical in-plane clearance from the complete parallel projection
  // to every finite edge. The same margin serves any outgoing cone.
  const start = box(f.points),
    end = box(shifted);
  function lateralClearance() {
    const n2 = dotQ(f.raw, f.raw);
    const tangent = f.raw.map((x) => sqrt(I(divQ(subQ(n2, mulQ(x, x)), n2)))[1]);
    let radius = Math.min(
      ...dual.flatMap((e) =>
        shifted.map((p) => div(I(subQ(a2, absQ(dotQ(e, diff(p, chart.center))))), sqrt(I(dotQ(e, e))))[0]),
      ),
    );
    for (const obstacle of obstacles) {
      let clearance = 0;
      for (const k of axes) {
        const gap = Math.max(
          sub(I(Math.min(start[k][0], end[k][0])), I(obstacle[k][1]))[0],
          sub(I(obstacle[k][0]), I(Math.max(start[k][1], end[k][1])))[0],
        );
        if (gap > 0) clearance = Math.max(clearance, tangent[k] ? div(I(gap), I(tangent[k]))[0] : Infinity);
      }
      radius = Math.min(radius, clearance);
      if (!(radius > 0)) return 0;
    }
    return radius;
  }
  return {
    lateralClearance,
    gap: mul(I(z), f.metric),
    side: dotQ(raw, f.raw).n < 0n ? 1 : -1,
    area: f.area,
    origin: shifted[0],
    box: end,
  };
}
function flightToBacking(H, h, width, ior, sigma, air) {
  const eta = I(ior),
    inv = div(one, eta),
    critical = sqrt(sub(one, sq(inv)));
  let slope = div(I(width), add(div(I(H), eta), h))[0];
  if (ior > 1) {
    const tail = sub(I(width), div(I(H), sqrt(sub(sq(eta), one))));
    if (tail[0] > 0) slope = Math.max(slope, div(tail, h)[0]);
  }
  if (!(slope > 0)) return [0, 0, 0];
  const u = div(one, sqrt(add(one, sq(I(slope))))),
    cor = div(sub(one, sq(u)), sq(eta));
  const mu = sqrt(sub(one, cor)),
    mass = sub(one, mu);
  const a = div(u, mul(eta, mu)),
    T = div(mul(I(4), a), sq(add(one, a)));
  const simple = axes.map((c) =>
    times(
      times(0.125, mass[0]),
      times(T[0], beerEnclosure(add(div(mul(I(H), sigma[c]), mu), div(mul(h, air[c]), u))[1])[0]),
    ),
  );
  if (!(critical[0] > 0 && inv[1] < 1)) return simple;
  // Integrate a(mu)=mu_out/(eta mu) with its correlated interior and
  // exterior Beer lengths. This remains finite near critical emergence.
  const F = (m, x) => {
    const t = mul(m, x);
    return sub(t, mul(critical, angle(div(t, critical))));
  };
  const atanh = (x) => mul(I(0.5), logRatio(sub(one, x), add(one, x), mul(I(2), x)));
  const M = sub(F(one, inv), F(mu, a));
  if (M[0] <= 0) return simple;
  const J = sub(sub(atanh(inv), inv), sub(atanh(a), a));
  const K = mul(inv, logRatio(mu, one, mass));
  const weight = div(mul(I(0.5), M), sq(add(one, inv)));
  return simple.map((v, c) =>
    Math.max(
      v,
      times(weight[0], beerEnclosure(div(add(mul(mul(I(H), sigma[c]), J), mul(mul(h, air[c]), K)), M)[1])[0]),
    ),
  );
}
export function prepareConvexMatteBacking(room, index, body, transmit, blocks, air) {
  const solid = room.solids[index],
    points = solid.vertices.map((p) => p.map(exact));
  const ior = solid.material.ior,
    eta = I(ior),
    base = body.faces;
  const fill = div(mul(I(3), body.volume), mul(mul(I(4), pi), mul(I(body.diameter), sq(I(body.diameter)))));
  const renewal = body.sigma.map((s, c) =>
    times(
      body.albedo[c][0],
      times(fill[0], sub(one, beerEnclosure(Math.max(0, mul(s, I(body.diameter))[0])))[0]),
    ),
  );
  const result = [];
  for (const [j, f] of base.entries()) {
    const core = rectangularBase(f, base, points);
    if (!core) continue;
    for (const [id, sheet] of room.rectangles.entries()) {
      const material = sheet.material ?? { kind: 'diffuse', color: sheet.color };
      if (material.kind !== 'diffuse' || !material.color || sheet.emission) continue;
      const q = backingFootprint(f, sheetChart(sheet), blocks, id, room.rectangles.length + index);
      if (!q) continue;
      const { gap } = q,
        law = (H) => flightToBacking(H, gap, core.width, ior, body.sigma, air);
      const first = law(core.height);
      const U = first.map((p, c) => (p ? div(I(p), sub(one, I(renewal[c])))[0] : 0));
      // Lambertian projection has decreasing density in the backing chart.
      // Require clearance through the entire physical core on re-entry.
      const slope = div(I(core.width), add(gap, div(I(core.core), eta)));
      const cos = div(one, sqrt(add(one, sq(slope))));
      const mass = mul(I(0.25), sub(one, sq(cos)));
      const T = transmit(Math.max(0, cos[0]));
      const fromMatte = body.sigma.map((s, c) => {
        const beam = beerEnclosure(div(mul(I(2), mul(gap, air[c])), add(one, cos))[1])[0];
        const collide = sub(one, beerEnclosure(Math.max(0, mul(s, I(core.core))[0])))[0];
        return times(
          material.color[c],
          times(mass[0], times(beam, times(T, times(body.albedo[c][0], collide)))),
        );
      });
      const loop = U.map((v, c) => times(v, fromMatte[c]));
      const origins = q.origin.map(I),
        e = [diff(f.points[1], f.points[0]), diff(f.points[3], f.points[0])];
      const dual = e.map((v) => v.map((x) => I(divQ(x, dotQ(v, v)))));
      const lengths = e.map((v) => sqrt(I(dotQ(v, v)))[0]);
      const gapSlope = div(I(core.width), mul(I(2), gap));
      const gapCos = div(one, sqrt(add(one, sq(gapSlope))));
      const normalR = ior === 1 ? 0 : Math.max(0, sq(div(sub(eta, one), add(eta, one)))[0]);
      const cycle = air.map((s, c) =>
        times(
          material.color[c],
          times(
            0.125,
            times(
              sub(one, sq(gapCos))[0],
              times(normalR, beerEnclosure(div(mul(I(4), mul(gap, s)), add(one, gapCos))[1])[0]),
            ),
          ),
        ),
      );
      const color = material.color.slice();
      const projection = (x) =>
        dual.map((v) =>
          dot(
            v,
            x.map((a, k) => sub(a, origins[k])),
          ),
        );
      let fullClearance;
      result.push((window) => {
        const hit = U.map((v, c) => times(v, window.power.redistributed[c]));
        const localized = [];
        for (const r of window.power.rows)
          for (const t of r.footprint?.sources ?? []) {
            if (!t.inward || !t.scattered) continue;
            const H = dot(
              f.normal,
              f.origin.map((v, k) => sub(I(v), t.cell[k])),
            );
            const approach = dot(f.normal, t.inward);
            const top = Math.max(
              0,
              Math.min(core.height, add(H, mul(I(body.diameter), I(Math.max(0, -approach[0]))))[1]),
            );
            const prob = law(top);
            for (const c of axes)
              hit[c] = plus(hit[c], times(t.scattered[c], Math.max(0, sub(I(prob[c]), I(first[c]))[0])));
            localized.push({
              source: t.source,
              entryFace: r.face,
              height: top,
              probability: prob,
              scattered: t.scattered,
            });
          }
        const firstScattering = hit.map((p, c) => times(p, fromMatte[c]));
        const layers = (window.sources ?? [])
          .filter((source) => source.ontoParallel)
          .map((source) => source.ontoParallel(f.normal));
        function surface(cell, floor, includeSecond = true) {
          const uv = projection(cell);
          if (uv.some(([a, b]) => a < 0 || b > 1)) return [0, 0, 0];
          const rim = Math.max(
            0,
            Math.min(...uv.map(([a, b], k) => mul(I(lengths[k]), I(Math.min(a, sub(one, I(b))[0])))[0])),
          );
          const slope = div(I(rim), add(gap, div(I(core.core), eta)));
          const cos = div(one, sqrt(add(one, sq(slope))));
          const bright = sub(one, sq(cos));
          const start = cell.map((v, j) => sub(v, mul(gap, f.normal[j])));
          const fromLayers = layers.reduce(
            (sum, layer) => {
              const q = layer(start, gap, rim, core.core, window.transmit, air);
              return sum.map((a, c) => plus(a, q[c]));
            },
            [0, 0, 0],
          );
          let local, secondary;
          if ((window.primarySource || window.secondarySource) && rim > 0 && core.core > 0) {
            const sine = div(sqrt(bright), eta),
              ct = sqrt(sub(one, sq(sine)));
            const tangent = f.normal.map((v) => sqrt(sub(one, sq(v)))[1]);
            const entry = cell.map((v, j) => {
              const spread = mul(gap, mul(slope, I(tangent[j])))[1];
              return add(sub(v, mul(gap, f.normal[j])), [-spread, spread]);
            });
            const direction = f.normal.map((v, j) => {
              const spread = mul(sine, I(tangent[j]))[1];
              return sub([-spread, spread], mul([Math.max(0, ct[0]), 1], v));
            });
            local = window.primarySource?.(entry, direction, core.core);
            if (includeSecond) secondary = window.secondarySource?.(entry, direction, core.core);
          }
          return floor.map((v, c) => {
            const chord = sub(one, beerEnclosure(Math.max(0, mul(body.sigma[c], I(core.core))[0])))[0];
            const survival = beerEnclosure(div(mul(I(2), mul(gap, air[c])), add(one, cos))[1])[0];
            const inner = times(
              color[c],
              times(bright[0], times(window.transmit(Math.max(0, cos[0])), times(survival, chord))),
            );
            // The same refracted cone used after a Lambertian launch supplies
            // the reciprocal cosine integral of the uniform interior source.
            const quarter = times(
              color[c],
              times(
                mass[0],
                times(
                  T,
                  times(chord, beerEnclosure(div(mul(I(2), mul(gap, air[c])), add(one, cosReturn))[1])[0]),
                ),
              ),
            );
            // The next diffuse launch can originate anywhere on the
            // footprint. Only its common corner lower can feed every cycle.
            const repeated = times(quarter, Math.max(0, div(I(cycle[c]), sub(one, I(cycle[c])))[0]));
            const gain = times(
              color[c],
              times(bright[0], times(window.transmit(Math.max(0, cos[0])), survival)),
            );
            const direct = times(local?.[c], gain);
            return plus(
              times(v, plus(Math.max(quarter, inner), repeated)),
              plus(Math.max(direct, times(color[c], fromLayers[c])), times(secondary?.[c], gain)),
            );
          });
        }
        const cosReturn = cos;
        function incident(face, cell, d, floor) {
          if (face !== j) return;
          const den = dot(d, f.normal);
          if (den[0] <= 0) return;
          const line = div(gap, den),
            p = cell.map((v, k) => add(v, mul(line, d[k])));
          const source = surface(p, floor);
          const length = mul(line, sqrt(dot(d, d)));
          return source.map((v, c) => (v ? times(v, beerEnclosure(mul(length, air[c])[1])[0]) : 0));
        }
        // Scattered flux across the complete backing, including first and
        // later wax collisions. The smaller projected footprint used by the
        // local return loop has a different domain of integration.
        const clearance = window.scatteredAperture ? (fullClearance ??= q.lateralClearance()) : 0;
        function scatteredDelivery(cosine) {
          const lo = cosine?.[0];
          if (!(lo > 0 && lo <= 1) || !window.scatteredAperture) return;
          const maxLength = div(gap, I(lo));
          const spread = mul(maxLength, sqrt(sub(one, sq(I(lo)))))[1];
          if (!(spread < clearance)) return;
          const field = window.scatteredAperture(j, cosine);
          if (!field) return;
          const arriving = field.flux.map(([l, h], c) => [
            times(l, beerEnclosure(mul(maxLength, air[c])[1])[0]),
            h,
          ]);
          return {
            arriving,
            reflected: arriving.map((v, c) => color[c] && v[1] ? mul(v, I(color[c])).map((t) => Math.max(0, t)) : [0, 0]),
          };
        }
        return {
          scatteredDelivery,
          clearance,
          id,
          side: q.side,
          face: j,
          gap,
          area: q.area,
          core,
          first,
          U,
          hit,
          fromMatte,
          firstScattering,
          loop,
          localized,
          cycle,
          surface,
          incident,
        };
      });
    }
  }
  return (window) => result.map((bind) => bind(window));
}

export function convexMatteBacking(room, index, body, window, blocks, air) {
  return prepareConvexMatteBacking(room, index, body, window.transmit, blocks, air)(window);
}
