import { compartmentArrival } from './open-matte-compartment.js';
// First return to an additional physical matte. The original subsystem
// absorbs on this matte until its incoming field has been constructed.
// Every later visit obeys the same positive return operation.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { sheetChart } from '../sheet-geometry.js';
import { projectedSheetMeasure } from './projected-sheet-measure.js';
import { matteArrivalDensity } from './reflected-matte-feedback.js';
import { clearParallelReturn } from './clear-parallel-return.js';
import { visibleMatteSupply } from './visible-matte-supply.js';
const axes = [0, 1, 2],
  zero = () => [0, 0, 0],
  one = [1, 1, 1];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (a, b, e = 1) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const plus = (a, b, e = 1) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
const scale = (x, g, e) => {
  if (!x) return 0;
  const den = sub(I(1), I(g));
  return den[0] > 0 ? div(I(x), I(den[1 - e]))[e] : Infinity;
};
// Layer-cake integral of the disjoint next-event rewards. Cumulative
// probability never exceeds one, even where their marginal caps overlap.
function competing(caps, values) {
  const order = values
    .map((v, i) => ({ v, p: caps[i] }))
    .filter((r) => r.v && r.p)
    .sort((a, b) => b.v - a.v);
  let probability = 0,
    result = 0;
  for (const [i, { v, p }] of order.entries()) {
    probability = Math.min(1, plus(probability, p));
    const change = order[i + 1]?.v ?? 0;
    if (v !== change) result = plus(result, times(probability, sub(I(v), I(change))[1]));
  }
  return Math.min(1, result);
}
function returningRegion(field, d, id) {
  if (!field) return;
  const uv = axes.filter((j) => j !== d.axis);
  let best,
    score = 0;
  for (const cell of field.interiors()) {
    const unit = field.lower(cell);
    const value = uv.reduce(
      (a, j) => a * (cell[j][1] - cell[j][0]),
      unit.reduce((a, b) => a + b, 0),
    );
    if (value > score) {
      score = value;
      best = { box: cell, unit, longitudinal: uv[1], emitter: id };
    }
  }
  return best;
}

export function thirdMatteReturn(room, domains, d, index, passive, units, air, obstacles, arrival, chambers) {
  if (domains.some((src) => src.receiver === d.receiver)) return;
  const material = [...domains, d],
    medium = room.media[0];
  const sizes = material.map(
    (src) =>
      axes.reduce((r, j) => (j === src.axis ? r : mul(r, sub(I(src.box[j][1]), I(src.box[j][0])))), I(1))[1],
  );
  const mirror = room.rectangles[index],
    projected = projectedSheetMeasure(sheetChart(mirror));
  const panels = material.map((src) => projectedSheetMeasure(sheetChart(room.rectangles[src.receiver])));
  const diameter = mul(I(2), sqrt(medium.half.reduce((s, h) => add(s, mul(I(h), I(h))), I(0))))[1];
  const measures = material.map((target, k) => {
    const see = panels.map((f, i) => {
      if (k === i || (material[i].axis === target.axis && material[i].sign === target.sign)) return 0;
      return Math.min(
        material[i].axis === target.axis ? 1 : 0.5,
        times(4, f(target.box, target.axis, target.sign).fraction),
      );
    });
    const spec = Math.min(1, times(4, projected(target.box, target.axis, target.sign).fraction));
    const end = add(I(medium.center[target.axis]), mul(I(target.sign), I(medium.half[target.axis])));
    const H = Math.max(0, mul(I(target.sign), sub(end, I(target.qbox[target.axis][0])))[1]);
    const free = air.sigma.map((s) =>
      Math.min(1, sub(I(1), beerEnclosure(times(Math.min(diameter, times(2, H)), s[1])))[1]),
    );
    function at(cell) {
      const density = material.map((src, i) => (k === i ? 0 : matteArrivalDensity(target, src, cell)));
      const faces = see.map((v, i) => Math.min(v, times(sizes[i], density[i])));
      return { faces, density, mirror: Math.min(spec, arrival(target, cell).mirror) };
    }
    return { at, free, whole: at(target.box) };
  });
  function weighted(k, c, m, others, supplied = m.faces[2]) {
    return times(
      material[k].color[c],
      competing(
        [m.faces[0], m.faces[1], supplied, m.mirror, measures[k].free[c]],
        [others[0], others[1], 1, mirror.material.reflectance[c], air.albedo[c]],
      ),
    );
  }
  const capture = [zero(), zero()];
  for (const c of axes) {
    const h = domains.map((t, i) => weighted(i, c, measures[i].whole, [0, 0]));
    const link = domains.map((t, i) => times(t.color[c], measures[i].whole.faces[1 - i]));
    const loop = times(...link);
    for (const s of [0, 1])
      capture[s][c] = Math.min(domains[s].color[c], scale(plus(h[s], times(link[s], h[1 - s])), loop, 1));
    const shared = capture.map((v) => v[c]);
    for (const s of [0, 1])
      capture[s][c] = Math.min(capture[s][c], weighted(s, c, measures[s].whole, shared));
  }
  const gain = axes.map((c) =>
    weighted(
      2,
      c,
      measures[2].whole,
      capture.map((v) => v[c]),
    ),
  );
  if (gain.some((v) => v >= 1)) return;
  const supplies = passive.returnSupply();
  const full = d.qbox.map(([l, h], j) => (j === d.axis ? [I(l)[0], I(h)[1]] : [I(l)[1], I(h)[0]]));
  const common = domains.flatMap((src, s) => {
    const op = clearParallelReturn(room, d, src, { box: full }, obstacles, air.sigma);
    return op ? [{ s, ...op }] : [];
  });
  const rows = units.map((u) => {
    const seed = passive.withPowers(u.weights),
      source = supplies.find((v) => v.emitter === u.id);
    const top = seed.bounds[1].map((v, c) => scale(v, gain[c], 1));
    const power = axes.map((c) =>
      Math.min(
        times(times(pi[1], passive.sealed?.openArea ?? sizes[2]), seed.bounds[1][c]),
        times(d.color[c], u.entry[c]),
      ),
    );
    // Reciprocity on the same constant-albedo return surface gives the
    // same gain for total power as for the maximum of its radiance.
    const mass = power.map((p, c) => (p ? div(I(scale(p, gain[c], 1)), pi)[1] : 0));
    const prisms = source
      ? domains.flatMap((src, s) => {
          const op = clearParallelReturn(room, d, src, source, obstacles, air.sigma);
          return op ? [{ s, ...op }] : [];
        })
      : [];
    const prism = prisms.sort((a, b) => Math.max(...b.loop) - Math.max(...a.loop))[0];
    const live = prism ? { ...source, box: prism.face } : source;
    const first = domains.map(
      (target) =>
        live && visibleMatteSupply(room, d, target, [{ ...live, unit: one }], u.id, obstacles, air.sigma),
    );
    const back = domains.flatMap((src, i) => {
      const patch = returningRegion(first[i], src, u.id);
      const travel = patch && visibleMatteSupply(room, src, d, [patch], u.id, obstacles, air.sigma);
      return travel ? [travel] : [];
    });
    const oldLoop = live
      ? back.reduce((s, f) => {
          const v = f.lower(live.box);
          return s.map((x, c) => plus(x, v[c], 0));
        }, zero())
      : zero();
    const loop = oldLoop.map((v, c) => Math.max(v, prism?.loop[c] ?? 0));
    if (loop.some((v) => v < 0 || v >= 1)) return;
    const drive = live ? seed.preparedRange(live.box)[0] : zero();
    const strength = axes.map((c) => scale(Math.max(source?.unit[c] ?? 0, drive[c]), loop[c], 0));
    const broad = common.flatMap((op) => {
      const unit = seed.preparedRange(op.face)[0];
      return unit.some(Boolean) ? [{ ...op, strength: unit.map((v, c) => scale(v, op.loop[c], 0)) }] : [];
    });
    function increment(s, cell, m) {
      const paths = s === 2 ? back : first[s] ? [first[s]] : [];
      const min = paths.reduce((sum, f) => {
        const v = f.lower(cell);
        return sum.map((x, c) => plus(x, times(strength[c], v[c], 0), 0));
      }, zero());
      if (prism && (s === 2 || s === prism.s) && prism.contains(cell)) {
        const bound = s === 2 ? prism.loop : prism.incoming;
        for (const c of axes) min[c] = Math.max(min[c], times(strength[c], bound[c], 0));
      }
      for (const op of broad) {
        if ((s !== 2 && s !== op.s) || !op.contains(cell)) continue;
        const bound = s === 2 ? op.loop : op.incoming;
        for (const c of axes) min[c] = Math.max(min[c], times(op.strength[c], bound[c], 0));
      }
      const max = axes.map((c) => {
        if (!top[c]) return 0;
        const direct = s === 2 ? 0 : Math.min(m.faces[2], div(I(times(mass[c], m.density[2])), I(top[c]))[1]);
        const g = weighted(
          s,
          c,
          m,
          capture.map((row) => row[c]),
          direct,
        );
        return times(top[c], Math.min(g, s === 2 ? gain[c] : capture[s][c]));
      });
      return [min, max];
    }
    const witnesses = [
      ...(live ? [{ region: live.box, loop }] : []),
      ...broad.map((op) => ({ region: op.face, loop: op.loop })),
    ];
    witnesses.sort((a, b) => Math.max(...b.loop) - Math.max(...a.loop));
    return {
      u,
      top,
      power,
      mass,
      witnesses,
      increment,
      whole: material.map((t, s) => increment(s, t.box, measures[s].whole)),
    };
  });
  if (!rows.every(Boolean)) return;
  const lamps = rows.map(({ u, top }) => ({
    id: u.id,
    peak: axes.map((c) =>
      Math.min(
        1,
        Math.max(
          top[c],
          ...domains.map((_, i) =>
            plus(plus(u.peak[c], u.spatialBounds[i][1][c]), times(capture[i][c], top[c])),
          ),
        ),
      ),
    ),
  }));
  const fromOpening = material.map((d) => compartmentArrival(room, chambers, d, lamps, index));
  function bind(base, powers) {
    const spectra = rows.map(({ u }) => powers.get(u.id) ?? u.authored);
    const third = passive.withPowers(powers);
    const fields = [base.first, base.second, third].map((f, s) => {
      const sealed = s === 2 ? passive.sealed : material[s].sealed;
      function delta(cell) {
        if (sealed?.contains(cell ?? material[s].box)) return [zero(), zero()];
        const m = cell && measures[s].at(cell),
          sum = [zero(), zero()];
        for (const [i, row] of rows.entries()) {
          if (!spectra[i].some(Boolean)) continue;
          const v = cell ? row.increment(s, cell, m) : row.whole[s];
          for (const e of [0, 1])
            for (const c of axes) sum[e][c] = plus(sum[e][c], times(v[e][c], spectra[i][c], e), e);
        }
        return sum;
      }
      const aperture = fromOpening[s];
      function clamp(v, cell) {
        const h = aperture?.at(cell, spectra);
        return h ? [v[0], v[1].map((x, c) => Math.min(x, h[c]))] : v;
      }
      function addTo(v, w, cell) {
        return clamp(
          v.map((r, e) => r.map((x, c) => plus(x, w[e][c], e))),
          cell,
        );
      }
      const whole = delta();
      return {
        bounds: addTo(f.bounds, whole, material[s].box),
        apertures: aperture?.measures,
        openingAt(p) {
          if (material[s].accepts(p)) return aperture?.at(p.map(I), spectra);
        },
        afterThird: whole,
        beforeThird: f,
        afterThirdAt(p, wo) {
          if (!material[s].accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
          return wo[material[s].axis] * material[s].sign > 0
            ? clamp(delta(p.map(I)), p.map(I))
            : [zero(), zero()];
        },
        readPrepared(p, wo) {
          const v = f.readPrepared(p, wo);
          return v && wo[material[s].axis] * material[s].sign > 0 ? addTo(v, delta(p.map(I)), p.map(I)) : v;
        },
        preparedRange: (cell, omit) => addTo(f.preparedRange(cell, omit), delta(cell), cell),
      };
    });
    return {
      first: fields[0],
      second: fields[1],
      third: fields[2],
      gain,
      capture,
      lowerLoops: rows.map((r) => ({
        emitter: r.u.id,
        loop: r.witnesses[0]?.loop ?? zero(),
        region: r.witnesses[0]?.region,
        witnesses: r.witnesses,
      })),
      firstThirdPower: axes.map((c) =>
        rows.reduce((s, r, i) => plus(s, times(r.power[c], spectra[i][c])), 0),
      ),
      withPowers: (changes) => base.withPowers(changes).withMatteFeedback(d.receiver, d.side),
    };
  }
  return bind;
}
