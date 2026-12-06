import { compartmentArrival } from './open-matte-compartment.js';
// A new physical surface collects the settled pair with or without a
// previous visit to the mirror. The receiver is passive in this operation.
import { interval as I, add, mul } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { matteDomain } from './direct-aperture-matte.js';
import { projectedSheetMeasure } from './projected-sheet-measure.js';
import { solarDonorStrips } from './illuminated-diffuse-transfer.js';
import { parallelDiffuseSupply } from './parallel-diffuse-supply.js';
import { visibleMatteSupply } from './visible-matte-supply.js';
const axes = [0, 1, 2],
  zero = () => [0, 0, 0],
  one = [1, 1, 1];
const plus = (a, b, e = 1) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
const times = (a, b, e = 1) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const combine = (a, b) => a.map((r, e) => r.map((x, c) => plus(x, b[e][c], e)));
export function onwardMatteField(
  room,
  d,
  patch,
  domains,
  rows,
  obstacles,
  solar,
  sigma,
  index,
  mirror,
  externalAt,
  potential,
  arrival,
  powers,
  chambers,
) {
  const emission = externalAt(d.receiver, patch, d.side);
  const reflected = mirror.collect(d.receiver, d.side, patch);
  if (!emission || !reflected) return;
  const sealed = matteDomain(emission.fields[0]).sealed;
  const rho = room.rectangles[index].material.reflectance;
  const gains = domains.map((src) => {
    if (src.receiver === d.receiver || (src.axis === d.axis && src.sign === d.sign)) return zero();
    const sheet = projectedSheetMeasure(sheetChart(room.rectangles[src.receiver]));
    const f = Math.min(1, times(4, sheet(d.box, d.axis, d.sign).fraction));
    return d.color.map((r) => times(r, f));
  });
  const geometry = (cell) => ({ position: arrival(d, cell), potential: potential(cell) });
  const allGeometry = geometry(d.box);
  const byLamp = rows.map((u) => {
    const source = emission.fields.find((f) => matteDomain(f).emitter === u.id);
    if (!source) return;
    const exterior = matteDomain(source).components.mirror(index);
    const before = u.baseReturned();
    if (!exterior || !before) return;
    const access = exterior.access,
      incident = exterior.incident;
    const emissive = source.bounds(one);
    const clear = reflected.withPowers(u.weights).bounds;
    const fromBase = before(d, gains),
      fromTagged = u.returned(d, gains, access);
    const afterAir = u.all.collect(d);
    const floor = domains.map((src, s) =>
      visibleMatteSupply(room, src, d, solar[s].lit, u.id, obstacles, sigma),
    );
    const parallel = domains.map((src, s) => {
      if (src.axis !== d.axis || src.sign === d.sign) return;
      const ops = solar[s].lamps
        .filter((l) => l.emitter === u.id)
        .flatMap((l) => {
          const field = parallelDiffuseSupply(room, src, d, solar[s].parallelFor(l), obstacles, sigma);
          if (!field) return [];
          const light = obstacles.find((o) => o.receiver === u.id);
          const limits = light
            ? chambers.flatMap((chamber) => {
                const surface = chamber.select(d),
                  test = surface?.directLimit(src, light);
                return test ? [(cell) => (surface.contains(cell) ? test(cell) : undefined)] : [];
              })
            : [];
          return [{ field, geometry: l.gateGeometry, limits }];
        });
      if (!ops.length) return;
      const residual = u
        .withoutDirect(s, new Set(ops.map((o) => o.geometry)))
        .map((v, c) => times(v, gains[s][c]));
      function read(cell) {
        const parts = ops.map((o) => {
          const v = o.field.read(cell);
          for (const limit of o.limits) {
            const cap = limit(cell);
            if (cap) for (const c of axes) v[1][c] = Math.min(v[1][c], cap[c]);
          }
          return v;
        });
        return parts.reduce(combine, [zero(), zero()]);
      }
      return { read, residual, expressions: ops.map((o) => o.field.expression) };
    });
    function parallelAt(cell) {
      return parallel.map((f) => f?.read(cell));
    }
    const scatter = u.flights.map((f) => f.collect(d)).filter(Boolean);
    function apply(cell, g, outside) {
      const extraSolar = parallelAt(cell);
      const caps = extraSolar.map((v, s) => v?.[1].map((x, c) => plus(x, parallel[s].residual[c])));
      const ordinary = fromBase(g.position, caps),
        extra = fromTagged(g.position);
      const direct = floor.reduce((sum, f, s) => {
        const l = f?.lower(cell) ?? zero();
        return sum.map((x, c) => plus(x, Math.max(l[c], extraSolar[s]?.[0][c] ?? 0), 0));
      }, zero());
      const air = scatter.reduce((sum, f) => {
        const l = f.lower(cell);
        return sum.map((x, c) => plus(x, l[c], 0));
      }, zero());
      const first = afterAir.first(g.potential);
      const drive = axes.map((c) => {
        const scale = times(d.color[c], times(rho[c], u.peak[c]));
        const after = plus(first[c], afterAir.later[c]);
        const halo = times(
          times(d.color[c], u.halo[c]),
          Math.min(g.position.mirror, times(4, access.projection.fraction)),
        );
        return plus(
          incident[1][c],
          Math.min(
            times(scale, access.access[c]),
            plus(clear[1][c], times(scale, access.mixed[c])),
            plus(clear[1][c], plus(after, halo)),
          ),
        );
      });
      const base = combine(outside, [direct, ordinary]);
      const tagged = [
        axes.map((c) => plus(plus(incident[0][c], clear[0][c], 0), air[c], 0)),
        axes.map((c) => plus(drive[c], extra[c])),
      ];
      return { base, tagged };
    }
    function brightRegion() {
      const candidates = floor.flatMap((f) => f?.interiors() ?? []);
      const tangent = axes.filter((j) => j !== d.axis);
      const full = d.qbox.map(([l, h], j) => (j === d.axis ? [I(l)[0], I(h)[1]] : [I(l)[1], I(h)[0]]));
      candidates.push(full);
      for (const d0 of matteDomain(source).components.direct.map(matteDomain)) {
        if (!d0.clearSolarDomain) continue;
        for (const { l, h, bottom, top } of solarDonorStrips(d0) ?? []) {
          const q = full.map((v) => v.slice());
          q[d0.clearSolarDomain.x] = [l, h];
          q[d0.clearSolarDomain.z] = [bottom, top];
          candidates.push(q);
        }
      }
      let best,
        score = 0;
      for (const cell of candidates) {
        if (tangent.some((j) => cell[j][1] <= cell[j][0]) || sealed?.contains(cell)) continue;
        const outside = matteDomain(source).preparedRange(cell, one);
        const r = apply(cell, geometry(cell), outside);
        const unit = r.base[0].map((v, c) => plus(v, r.tagged[0][c], 0));
        const value = tangent.reduce(
          (v, j) => v * (cell[j][1] - cell[j][0]),
          unit.reduce((a, b) => a + b, 0),
        );
        if (value > score) {
          score = value;
          best = { box: cell, unit, emitter: u.id, longitudinal: tangent[1] };
        }
      }
      return best;
    }
    return {
      u,
      brightRegion,
      source,
      emissive,
      apply,
      parallelAt,
      expressions: parallel.map((f) => f?.expressions),
      regions: floor.reduce((s, f) => s + (f?.regions ?? 0), 0),
      whole: apply(d.box, allGeometry, emissive),
    };
  });
  if (!byLamp.every(Boolean)) return;
  const aperture = compartmentArrival(
    room,
    chambers,
    d,
    rows.map((u) => ({
      id: u.id,
      peak: axes.map((c) => Math.min(1, plus(u.peak[c], Math.max(...u.spatialBounds.map((r) => r[1][c]))))),
    })),
    index,
  );
  function bind(spectra) {
    const lamps = byLamp.map((f) => ({ ...f, power: spectra.get(f.u.id) ?? f.u.authored }));
    const lampPowers = lamps.map((f) => f.power);
    function cap(v, high) {
      return high ? [v[0], v[1].map((x, c) => Math.min(x, high[c]))] : v;
    }
    function measure(cell, p, wo, omit) {
      if (sealed?.contains(cell ?? d.box))
        return { base: [zero(), zero()], tagged: [zero(), zero()], total: [zero(), zero()] };
      const g = cell && geometry(cell),
        base = [zero(), zero()],
        tagged = [zero(), zero()];
      for (const f of lamps) {
        if (!f.power.some(Boolean)) continue;
        const outside = cell
          ? ((p
              ? f.source.readPrepared?.(p, wo, one)
              : matteDomain(f.source).preparedRange(cell, one, omit)) ?? f.emissive)
          : f.emissive;
        const r = cell ? f.apply(cell, g, outside) : f.whole;
        for (const e of [0, 1])
          for (const c of axes) {
            base[e][c] = plus(base[e][c], times(r.base[e][c], f.power[c], e), e);
            tagged[e][c] = plus(tagged[e][c], times(r.tagged[e][c], f.power[c], e), e);
          }
      }
      const high = aperture?.at(cell ?? d.box, lampPowers);
      return { base: cap(base, high), tagged: cap(tagged, high), total: cap(combine(base, tagged), high) };
    }
    const whole = measure();
    function read(p, wo, key) {
      if (!d.accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
      return wo[d.axis] * d.sign > 0 ? measure(p.map(I), p, wo)[key] : [zero(), zero()];
    }
    return {
      sealed,
      apertures: aperture?.measures,
      openingAt(p) {
        if (d.accepts(p)) return aperture?.at(p.map(I), lampPowers);
      },
      bounds: whole.total,
      afterMirror: whole.tagged,
      beforeMirror: whole.base,
      visibleRegions: byLamp.map((f) => f.regions),
      parallelSolarExpressions: byLamp.map((f) => ({ emitter: f.u.id, donors: f.expressions })),
      parallelSolarAt(p, wo) {
        if (!d.accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
        if (wo[d.axis] * d.sign <= 0 || sealed?.contains(p.map(I))) return [zero(), zero()];
        const result = [zero(), zero()];
        for (const f of lamps) {
          if (!f.power.some(Boolean)) continue;
          for (const pair of f.parallelAt(p.map(I)).filter(Boolean))
            for (const e of [0, 1])
              for (const c of axes) result[e][c] = plus(result[e][c], times(pair[e][c], f.power[c], e), e);
        }
        return cap(result, aperture?.at(p.map(I), lampPowers));
      },
      returnSupply: () => byLamp.map((f) => f.brightRegion()).filter(Boolean),
      readPrepared: (p, wo) => read(p, wo, 'total'),
      afterMirrorAt: (p, wo) => read(p, wo, 'tagged'),
      beforeMirrorAt: (p, wo) => read(p, wo, 'base'),
      preparedRange: (cell, omit) => measure(cell, undefined, undefined, omit).total,
      withPowers(changes) {
        const next = new Map(spectra);
        for (const { u } of byLamp) {
          if (!changes.has(u.id)) continue;
          const rgb = changes.get(u.id);
          if (rgb?.length !== 3 || !rgb.every((v) => Number.isFinite(v) && v >= 0))
            throw TypeError('Expected a nonnegative finite RGB emitter spectrum');
          next.set(u.id, Array.from(rgb));
        }
        return bind(next);
      },
    };
  }
  return bind(powers);
}
