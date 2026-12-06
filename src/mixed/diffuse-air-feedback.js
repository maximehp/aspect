// Air re-entry between two finite Lambertian domains. The primary field B
// already includes external scattering and every collision-free surface
// exchange. This comparison bounds the additional field indexed by at least
// one matte-to-air event. It never adds external first collisions a second time.
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { planarAreaPotential } from './planar-air-return.js';
import { obstacleBoxes } from './clear-air-volume.js';
import { illuminatedMatteAir } from './illuminated-matte-air.js';
import { matteDomain } from './direct-aperture-matte.js';
import { diffuseMirrorFeedback } from './diffuse-mirror-feedback.js';
import { matteMirrorField } from './matte-mirror-field.js';
import { parallelSolarFootprint } from './parallel-solar-footprint.js';
import { illuminatedMatteStrips } from './illuminated-diffuse-transfer.js';
import { volumeCollisionResponse } from './volume-collision-response.js';
import { exact, addQ, subQ } from '../authored-scalar.js';

const axes = [0, 1, 2],
  zero = () => [0, 0, 0];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const times = (x, y) => (x && y ? mul(I(x), I(y))[1] : 0);
const plus = (x, y) => (x && y ? add(I(x), I(y))[1] : x || y);

export function diffuseAirFeedback(room, domains, gains, sources, prepared) {
  const medium = room.media?.[0];
  if (
    room.media?.length !== 1 ||
    (medium.phase ?? 'isotropic') !== 'isotropic' ||
    (medium.anisotropy ?? 0) !== 0
  )
    return;
  const { scattering, absorption } = medium;
  if (![scattering, absorption].every((v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0)))
    return;
  const bounds = axes.map((j) => [
    subQ(exact(medium.center[j]), exact(medium.half[j])),
    addQ(exact(medium.center[j]), exact(medium.half[j])),
  ]);
  const width = medium.half.map((x) => mul(I(2), I(x)));
  const body = width.reduce(mul, I(1))[1],
    diagonal = sqrt(width.reduce((s, w) => add(s, mul(w, w)), I(0)))[1];
  const sigma = axes.map((c) => add(I(scattering[c]), I(absorption[c])));
  const albedo = sigma.map((s, c) => (scattering[c] ? Math.min(1, div(I(scattering[c]), s)[1]) : 0));
  const area = domains.map(
    (d) => axes.reduce((a, j) => (j === d.axis ? a : mul(a, sub(I(d.box[j][1]), I(d.box[j][0])))), I(1))[1],
  );
  const height = domains.map((d) => {
    const h = subQ(bounds[d.axis][d.sign > 0 ? 1 : 0], d.qbox[d.axis][0]);
    return d.sign * Number(h.n > 0n ? 1 : h.n < 0n ? -1 : 0) > 0 ? Math.max(0, mul(I(d.sign), I(h))[1]) : 0;
  });
  const dot = domains[0].axis === domains[1].axis ? domains[0].sign * domains[1].sign : 0;
  const loss = height.map((h) =>
    sigma.map((v) =>
      h > 0 ? Math.min(1, sub(I(1), beerEnclosure(times(Math.min(diagonal, times(2, h)), v[1])))[1]) : 0,
    ),
  );
  function response(selected) {
    const facing = selected.filter((s) => height[s] > 0);
    if (!facing.length) return domains.map(zero);
    // At any point in air the visible parts of the two materials are disjoint by first
    // hit. Their union lies in the union of the emitting hemispheres as
    // seen from that point. The axial material normals give the exact lune.
    const fraction = facing.length === 1 ? 0.5 : dot === 1 ? 0.5 : dot === -1 ? 1 : 0.75;
    const peak = albedo.map((c) => times(c, fraction));
    const effective = sigma.map((v, c) => {
      if (!peak[c]) return 0;
      // For a cosine-emitting surface the mean air length is <= 2H.
      const mass = facing.reduce((sum, j) => plus(sum, times(area[j], loss[j][c])), 0);
      // Integral of the normalized first source is <= emitted flux
      // times scattering probability divided by 4*pi*sigma. Divide by
      // the chosen peak c*fraction; the albedo cancels exactly.
      return Math.min(body, div(I(mass), mul(I(4 * fraction), v))[1]);
    });
    const op = volumeCollisionResponse(scattering, absorption, body, effective);
    if (!op) return;
    const donor = domains[facing[0]];
    const potential = facing.length === 1 ? planarAreaPotential(donor.box, donor.axis) : Infinity;
    return domains.map((d, s) => {
      const coplanar =
        Number.isFinite(potential) &&
        donor.axis === d.axis &&
        donor.sign === d.sign &&
        subQ(donor.qbox[d.axis][0], d.qbox[d.axis][0]).n === 0n;
      return op.matteTerms(0, height[s], height[s], diagonal, false).map(({ first, later }, c) => {
        const geometric = coplanar ? div(mul(I(scattering[c]), I(potential)), mul(I(4), pi))[1] : Infinity;
        return times(d.color[c], plus(Math.min(times(peak[c], first), geometric), times(peak[c], later)));
      });
    });
  }
  const together = response([0, 1]),
    singles = [response([0]), response([1])];
  if (!together || !singles.every(Boolean)) return;
  // Eliminate the clear surface exchange K with its two positive norm
  // bounds. The optical source and the local spatial reads remain in B.
  function clearReturns(drive) {
    return domains.map((_, s) =>
      axes.map((c) => {
        const k = gains[s][1][c],
          loop = times(k, gains[1 - s][1][c]);
        const num = plus(drive[s][c], times(k, drive[1 - s][c]));
        const den = sub(I(1), I(loop))[0];
        return num && den > 0 ? div(I(num), I(den))[1] : num ? Infinity : 0;
      }),
    );
  }
  for (const s of [0, 1])
    for (const c of axes) together[s][c] = Math.min(together[s][c], plus(singles[0][s][c], singles[1][s][c]));
  const common = clearReturns(together);
  const obstacles = obstacleBoxes(room);
  const mirrorGeometry = new Map();
  const mirrorFeedback = new Map();
  let litStrips;
  function mirrorStrips() {
    if (litStrips) return litStrips;
    litStrips = sources.map((group) => {
      const lamps = group
        .flatMap((d) => d.components?.direct.map(matteDomain) ?? [d])
        .filter((d) => d.clearSolarDomain);
      const lit = lamps.flatMap(illuminatedMatteStrips);
      const footprints = new Map();
      return {
        lamps,
        lit,
        parallelFor(source) {
          if (!footprints.has(source)) footprints.set(source, parallelSolarFootprint(source));
          return footprints.get(source);
        },
      };
    });
    return litStrips;
  }
  const emitters = sources
    .flat()
    .flatMap((d) => (d.components ? d.components.direct.map(matteDomain) : [d]))
    .map((d) => illuminatedMatteAir(d, medium, bounds, obstacles))
    .filter(Boolean);
  const received = domains.map((d) =>
    emitters.flatMap((e) => {
      const field = e.collect(d);
      return field ? [{ field, emitter: e.emitter, power: e.power }] : [];
    }),
  );
  // Reciprocity also bounds the integral of the physical radiance over
  // material area. The reverse cosine gain acts on the emitted area mass;
  // reflectance belongs to the destination after reversing the geometry.
  const energyGain = domains.map((d, s) =>
    axes.map((c) => {
      const rev = domains[1 - s].color[c];
      return times(d.color[c], rev ? Math.min(1, div(I(gains[1 - s][1][c]), I(rev))[1]) : 1);
    }),
  );
  const ids = [...new Set(sources.flat().map((d) => d.emitter))];
  let budgets;
  function sourceBudget(base, id) {
    const unit = base.withPowers(new Map(ids.map((e) => [e, e === id ? [1, 1, 1] : zero()])));
    const brightness = [unit.first, unit.second].map((s) => s.bounds[1]);
    const external = sources.map((list, s) => {
      const direct = zero();
      for (const [j, src] of list.entries()) {
        if (src.emitter !== id) continue;
        const programs = src.components?.direct.map(matteDomain) ?? [src];
        const panes = prepared[1 - s][j].panes;
        programs.forEach((p, b) => {
          const radiant = p.areaUpper(),
            slit = panes[b].upper?.areaUpper;
          for (const c of axes) direct[c] = plus(direct[c], Math.min(radiant[c], slit?.[c] ?? Infinity));
        });
        if (src.components)
          for (const c of axes) {
            const scatter = src.components.volume[1][c];
            direct[c] = plus(
              direct[c],
              Math.min(times(area[s], scatter), src.components.volumeArea?.[c] ?? Infinity),
            );
          }
      }
      return direct;
    });
    // Direct arrivals and all air-scattered arrivals at their first matte
    // encounter share the same incoming photon power. A photon can reach
    // only one first material. Constrain both area integrals together.
    const lamps = sources.flat().filter((d) => d.emitter === id);
    const entry = lamps.every((d) => d.components?.entryPower) ? lamps[0].components.entryPower : undefined;
    function sourceSum(weights, c) {
      const independent = plus(times(weights[0], external[0][c]), times(weights[1], external[1][c]));
      if (!entry || !entry[c]) return entry ? 0 : independent;
      const P = div(I(entry[c]), pi)[1],
        w = weights.map((a, s) => times(a, domains[s].color[c]));
      const high = w[0] >= w[1] ? 0 : 1,
        low = 1 - high,
        rho = domains[high].color[c];
      const first = rho ? Math.min(P, div(I(external[high][c]), I(rho))[1]) : 0;
      return Math.min(
        independent,
        plus(times(w[low], P), times(Math.max(0, sub(I(w[high]), I(w[low]))[1]), first)),
      );
    }
    function emittedSum(weights, c) {
      const k = energyGain.map((row) => row[c]);
      const den = sub(I(1), I(times(...k)))[0];
      const sum = sourceSum(
        [plus(weights[0], times(weights[1], k[1])), plus(weights[1], times(weights[0], k[0]))],
        c,
      );
      return sum && den > 0 ? div(I(sum), I(den))[1] : sum ? Infinity : 0;
    }
    const emitted = domains.map((_, s) =>
      axes.map((c) => Math.min(times(area[s], brightness[s][c]), emittedSum(s ? [0, 1] : [1, 0], c))),
    );
    const intensity = axes.map((c) => {
      const v = brightness.map((r, j) => (height[j] > 0 ? r[c] : 0));
      const low = Math.min(...v),
        high = Math.max(...v),
        union = dot === 1 ? 0.5 : dot === -1 ? 1 : 0.75;
      return plus(times(low, union), times(0.5, Math.max(0, sub(I(high), I(low))[1])));
    });
    const normalized = axes.map((c) => {
      if (!albedo[c] || !intensity[c]) return 0;
      const power = Math.min(
        plus(times(emitted[0][c], loss[0][c]), times(emitted[1][c], loss[1][c])),
        emittedSum(
          loss.map((row) => row[c]),
          c,
        ),
      );
      // Take intensity as the chosen exact normalizing upper, identically
      // in the peak and the denominator of this normalized mass.
      return Math.min(body, div(I(power), mul(mul(I(4), I(intensity[c])), sigma[c]))[1]);
    });
    const op = volumeCollisionResponse(scattering, absorption, body, normalized);
    if (!op) return;
    const drive = domains.map((d, j) =>
      op
        .matteGain(0, height[j], height[j], diagonal, false)
        .map((v, c) => times(d.color[c], times(v, times(albedo[c], intensity[c])))),
    );
    return { id, power: sources.flat().find((d) => d.emitter === id).power, emitted, drive };
  }
  let unitMirrors;
  function bind(base, powers) {
    function mirrorUnits() {
      return (unitMirrors ??= ids.map((id) => {
        const weights = new Map(ids.map((e) => [e, e === id ? [1, 1, 1] : zero()]));
        const unit = base.withPowers(weights).withAirFeedback();
        return {
          id,
          authored: sources.flat().find((s) => s.emitter === id).power,
          fields: [unit.first, unit.second],
          areaUpper: unit.baseEmittedAreaUpper?.map((row, s) =>
            row.map((v, c) =>
              plus(v, times(area[s], (s ? unit.second : unit.first).scatterAfterMatte[1][c])),
            ),
          ),
          weights,
        };
      }));
    }
    const sides = [base.first, base.second],
      bright = sides.map((s) => s.bounds[1]);
    const drive = domains.map((_, s) =>
      axes.map((c) => {
        const high = bright[0][c] >= bright[1][c] ? 0 : 1;
        const low = bright[1 - high][c];
        const difference = Math.max(0, sub(I(bright[high][c]), I(low))[1]);
        return Math.min(
          plus(times(together[s][c], low), times(singles[high][s][c], difference)),
          plus(times(singles[0][s][c], bright[0][c]), times(singles[1][s][c], bright[1][c])),
        );
      }),
    );
    budgets ??= ids.map((id) => sourceBudget(base, id));
    if (budgets.every(Boolean)) {
      for (const s of [0, 1])
        for (const c of axes) {
          const cap = budgets.reduce(
            (v, b) => plus(v, times(b.drive[s][c], (powers.get(b.id) ?? b.power)[c])),
            0,
          );
          drive[s][c] = Math.min(drive[s][c], cap);
        }
    }
    const free = clearReturns(drive);
    const max = axes.map((c) => {
      // All admissible next boundaries and all preceding air collisions
      // together return at most the receiving material's albedo.
      const loss = sub(I(1), I(Math.max(...domains.map((d) => d.color[c]))))[0];
      const residual = Math.max(...drive.map((d) => d[c]));
      const passive = !residual ? 0 : loss > 0 ? div(I(residual), I(loss))[1] : Infinity;
      const gap = sub(I(1), I(Math.max(...common.map((r) => r[c]))))[0],
        cap = Math.max(...free.map((r) => r[c]));
      return Math.min(passive, !cap ? 0 : gap > 0 ? div(I(cap), I(gap))[1] : Infinity);
    });
    if (!max.every(Number.isFinite)) return;
    const fields = sides.map((side, s) => {
      const extra = axes.map((c) =>
        Math.min(
          max[c],
          plus(free[s][c], times(common[s][c], max[c])),
          plus(drive[s][c], times(domains[s].color[c], max[c])),
        ),
      );
      const terms = received[s].map(({ field, emitter, power }) => ({
        field,
        power: powers.get(emitter) ?? power,
      }));
      function lower(p) {
        const accumulated = zero();
        for (const { field, power } of terms) {
          if (!power.some(Boolean)) continue;
          const unit = field.read(p);
          for (const c of axes)
            if (unit[c] && power[c])
              accumulated[c] = Math.max(0, add(I(accumulated[c]), mul(I(unit[c]), I(power[c])))[0]);
        }
        return accumulated;
      }
      const enclose = (v, lo) => [
        lo ? v[0].map((q, c) => (lo[c] ? Math.max(0, add(I(q), I(lo[c]))[0]) : q)) : v[0].slice(),
        v[1].map((x, c) => plus(x, extra[c])),
      ];
      const closed = domains[s].sealed;
      function read(p, wo, op) {
        const v = op(p, wo);
        if (v && closed?.contains(p.map(I))) return [zero(), zero()];
        return v && wo[domains[s].axis] * domains[s].sign > 0 ? enclose(v, lower(p)) : v;
      }
      return {
        bounds: closed?.contains(domains[s].box) ? [zero(), zero()] : enclose(side.bounds),
        preparedRange: (cell, omitDirect) =>
          closed?.contains(cell) ? [zero(), zero()] : enclose(side.preparedRange(cell, omitDirect)),
        scatterAfterMatte: [zero(), extra],
        airMoments: terms.map((t) => ({
          prisms: t.field.prisms,
          screens: t.field.screens,
          planar: t.field.planar,
        })),
        scatterAfterMatteAt(p, wo) {
          if (!domains[s].accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
          return wo[domains[s].axis] * domains[s].sign > 0 && !closed?.contains(p.map(I))
            ? [lower(p), extra.slice()]
            : [zero(), zero()];
        },
        read: (p, wo) => read(p, wo, side.read),
        readPrepared: side.readPrepared && ((p, wo) => read(p, wo, side.readPrepared)),
      };
    });
    const pair = {
      first: fields[0],
      second: fields[1],
      atMirror(index) {
        if (!mirrorGeometry.has(index))
          mirrorGeometry.set(index, matteMirrorField(room, index, domains, obstacles, mirrorStrips));
        return mirrorGeometry.get(index)?.(fields, powers, mirrorUnits);
      },
      withMirrorFeedback(index) {
        if (!mirrorFeedback.has(index)) {
          const m = pair.atMirror(index);
          const op =
            m &&
            diffuseMirrorFeedback(
              room,
              index,
              domains,
              sources,
              gains,
              together,
              m,
              mirrorUnits(),
              area,
              {
                body,
                loss,
                albedo,
                sigma,
                dot,
              },
              obstacles,
              mirrorStrips(),
            );
          mirrorFeedback.set(index, op);
        }
        return mirrorFeedback.get(index)?.(pair, powers);
      },
      beforeAirReturn: base,
      baseEmittedAreaUpper:
        budgets.every(Boolean) &&
        domains.map((_, j) =>
          axes.map((c) =>
            budgets.reduce((v, b) => plus(v, times(b.emitted[j][c], (powers.get(b.id) ?? b.power)[c])), 0),
          ),
        ),

      airGain: common,
      withPowers: (changes) => base.withPowers(changes).withAirFeedback(),
    };
    return pair;
  }
  return bind;
}
