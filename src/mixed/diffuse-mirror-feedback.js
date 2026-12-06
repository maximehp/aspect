import { openMatteCompartments } from './open-matte-compartment.js';
// Tag all histories containing a selected planar mirror and any number of
// interactions with the two diffuse domains and homogeneous isotropic air.
// B is the settled pair with the mirror absorbing. If A and M are the
// next-matte operators without and with a mirror visit, the additional
// field is Y = exteriorMirror + M B + (A + M)Y.
import { orientedProjectedAperture } from './projected-aperture-primitive.js';
import { clearMirrorDonorPower } from './mirror-donor-power.js';
import {
  matteArrivalDensity,
  mirrorArrivalFraction,
  reflectedMatteFeedback,
} from './reflected-matte-feedback.js';
import { thirdMatteReturn } from './third-matte-return.js';
import { onwardMatteField } from './onward-matte-field.js';
import { axialMatteDomain } from './axial-matte-domain.js';
import { mirrorScatterEnvelope, mirrorAreaPotential } from './mirror-scatter-envelope.js';
import { reflectedAirFlight } from './reflected-air-flight.js';
import { mirrorBacking } from './mirror-backing.js';
import { volumeCollisionResponse } from './volume-collision-response.js';
import { matteDomain } from './direct-aperture-matte.js';
import { sheetChart } from '../sheet-geometry.js';
import { dotQ, crossQ, absQ, subQ, addQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';

const axes = [0, 1, 2],
  zero = () => [0, 0, 0];
const plus = (a, b, e = 1) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
const times = (a, b, e = 1) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const settle = (drive, gain) => {
  if (!drive) return 0;
  const loss = add(I(1), I(-gain))[0];
  return loss > 0 ? div(I(drive), I(loss))[1] : Infinity;
};

export function diffuseMirrorFeedback(
  room,
  index,
  domains,
  sources,
  clearGain,
  airGain,
  mirror,
  units,
  area,
  air,
  obstacles,
  solar,
) {
  const rho = room.rectangles[index]?.material?.reflectance;
  if (!mirror || !rho || sources.some((group) => group.some((s) => !s.components?.mirror))) return;
  if (sources.some((group) => units.some((u) => !group.some((s) => s.emitter === u.id)))) return;
  const exterior = sources.map((group) => group.map((s) => s.components.mirror(index)));
  if (exterior.some((group) => group.some((e) => !e))) return;
  const access = exterior.map((group) => group[0].access);
  const direct = domains.map((d, s) => mirror.collect(d.receiver, d.side, exterior[s][0].patch));
  if (!direct.every(Boolean)) return;
  const gains = domains.map((d, s) =>
    axes.map((c) => {
      const mirror = times(d.color[c], times(rho[c], access[s].access[c]));
      return { clear: clearGain[s][1][c], rest: Math.min(d.color[c], plus(airGain[s][c], mirror)) };
    }),
  );
  const backing = mirrorBacking(room, index);
  const sheet = sheetChart(room.rectangles[index]);
  const box = axes.map((j) => {
    const w = addQ(absQ(sheet.axisU[j]), absQ(sheet.axisV[j]));
    return [I(subQ(sheet.center[j], w))[0], I(addQ(sheet.center[j], w))[1]];
  });
  const normal = crossQ(sheet.axisU, sheet.axisV),
    len = sqrt(I(dotQ(normal, normal)));
  const n = normal.map((v) => div(I(v), len));
  const minus = (a, b) => add(a, [-b[1], -b[0]]);
  const mirrorTips = [-1, 1].flatMap((a) =>
    [-1, 1].map((b) =>
      sheet.center.map((v, j) => add(I(v), add(mul(I(a), I(sheet.axisU[j])), mul(I(b), I(sheet.axisV[j]))))),
    ),
  );
  const mirrorExtent = axes.map((j) => {
    const w = addQ(absQ(sheet.axisU[j]), absQ(sheet.axisV[j]));
    return [subQ(sheet.center[j], w), addQ(sheet.center[j], w)];
  });
  const screens = domains.map((d) =>
    obstacles.filter((o) => {
      if (o.receiver === undefined) return true;
      const s = sheetChart(room.rectangles[o.receiver]);
      return !axes.some((j) => {
        if (s.axisU[j].n || s.axisV[j].n) return false;
        return [-1, 1].some((sign) => {
          const i = sign > 0 ? 0 : 1,
            side = BigInt(sign);
          const near = d.qbox[j][i],
            far = d.qbox[j][1 - i];
          return (
            side * subQ(mirrorExtent[j][i], s.center[j]).n > 0n &&
            side * subQ(near, s.center[j]).n >= 0n &&
            side * subQ(far, s.center[j]).n > 0n
          );
        });
      });
    }),
  );
  function seenByMirror(d, b) {
    if (b.some((r) => r[1] < r[0])) return 0;
    const delta = b.map((r, j) => minus(r, box[j]));
    const far = d.sign > 0 ? -delta[d.axis][0] : delta[d.axis][1];
    if (far <= 0) return 0;
    const r2 = delta.reduce((v, r) => {
      const vmin = I(Math.max(0, r[0], -r[1]));
      return add(v, mul(vmin, vmin));
    }, I(0));
    if (r2[0] <= 0) return 1;
    const h = b.reduce((v, r, j) => add(v, mul(n[j], minus(r, I(sheet.center[j])))), I(0));
    const size = b.reduce((v, r, j) => (j === d.axis ? v : mul(v, minus(I(r[1]), I(r[0])))), I(1));
    // For both mirror faces together, the donor occupies at most a
    // hemisphere. Its two-cosine kernel uses the same physical separation.
    const cap = div(mul(size, mul(I(far), I(Math.max(-h[0], h[1])))), mul(pi, mul(I(r2[0]), I(r2[0]))))[1];
    const framed = backing && backing.receiver !== d.receiver ? backing.projectedDonor(d, sqrt(r2)[0]) : 1;
    const depth = mul(I(-d.sign), delta[d.axis]);
    if (depth[0] <= 0) return Math.min(framed, cap);
    // One finite slope interval in each donor tangent contains every ray
    // from any point of the mirror to this rectangular source domain.
    const tangents = axes.filter((j) => j !== d.axis);
    const cone = tangents.map((j) => div(delta[j], depth));
    const framedNormal = backing && backing.receiver !== d.receiver ? backing.normal : n;
    const orient = [...tangents.map((j) => framedNormal[j]), mul(I(-d.sign), framedNormal[d.axis])];
    const front = div(orientedProjectedAperture(cone, orient), pi)[1];
    let rear = div(
      orientedProjectedAperture(
        cone,
        orient.map(([l, h]) => [-h, -l]),
      ),
      pi,
    )[1];
    let tilt = 0;
    if (framedNormal !== n) {
      rear = Math.min(rear, backing.rearFraction(sqrt(r2)[0]));
      tilt = mul(I(4), I(backing.tilt))[1];
    }
    return Math.min(framed, cap, plus(plus(front, rear), tilt));
  }
  const origin = sheet.center.map(I);
  const potential = mirrorAreaPotential(exterior[0][0].area, box, origin, n);
  const arrival = (d, cell) => ({
    densities: domains.map((other) =>
      other.receiver === d.receiver ? 0 : matteArrivalDensity(d, other, cell),
    ),
    mirror: mirrorArrivalFraction(d, cell, box, n, origin, exterior[0][0].area),
  });
  function solve(u) {
    const incident = domains.map((_, s) => {
      const i = sources[s].findIndex((src) => src.emitter === u.id);
      return i < 0 ? [zero(), zero()] : exterior[s][i].incident;
    });
    const clear = direct.map((f) => f.withPowers(u.weights).bounds);
    const peak = axes.map((c) => Math.max(...u.fields.map((f) => f.bounds[1][c])));
    const source = sources[0].findIndex((src) => src.emitter === u.id);
    const lamp = sources[0][source];
    const first = exterior[0][source].firstExternalPower;
    const entry = lamp.components.entryPower;
    // Every trajectory has one first mirror visit. Debit exterior-first
    // flux and flux whose last pre-mirror boundary was one of the mattes.
    // In reverse, access is the same cosine probability for flux emitted
    // from that matte. No angular distribution is inferred from its mass.
    const emitted = domains.map((d, s) =>
      axes.map((c) => Math.min(u.areaUpper?.[s][c] ?? Infinity, times(area[s], u.fields[s].bounds[1][c]))),
    );
    const intensities = axes.map((c) => {
      const [l, h] = u.fields.map((f) => f.bounds[1][c]).sort((a, b) => a - b);
      const union = air.dot === 1 ? 0.5 : air.dot === -1 ? 1 : 0.75;
      return plus(times(l, union), times(0.5, Math.max(0, minus(I(h), I(l))[1])));
    });
    const volume = axes.map((c) => {
      if (!air.albedo[c] || !intensities[c]) return 0;
      const flux = domains.reduce((v, d, s) => plus(v, times(emitted[s][c], air.loss[s][c])), 0);
      return Math.min(air.body, div(I(flux), mul(mul(I(4), I(intensities[c])), air.sigma[c]))[1]);
    });
    const med = room.media[0],
      kernel = volumeCollisionResponse(med.scattering, med.absorption, air.body, volume);
    if (!kernel) return;
    const aperture = exterior[0][0],
      scattered = aperture.collectVolume(kernel);
    const donorFlux = domains.map((d, s) => {
      const src = sources[s].find((v) => v.emitter === u.id);
      const direct = src.components.direct.map(matteDomain);
      const broad = seenByMirror(d, d.box);
      const other = u.fields[s].preparedRange(d.box, new Set(direct.map((v) => v.gateGeometry)))[1];
      const weighted = direct.map((v) => {
        const support = v.directSupport ?? d.box;
        if (support.some(([l, h]) => l > h)) return { area: 0, value: zero() };
        return {
          area: v.directSupport ? seenByMirror(d, support) : broad,
          value: v.preparedRange(support, [1, 1, 1])[1],
        };
      });
      const angular = axes.map((c) => weighted.reduce((v, t) => plus(v, times(t.area, t.value[c])), 0));
      return {
        total: axes.map((c) =>
          Math.min(times(broad, u.fields[s].bounds[1][c]), plus(angular[c], times(broad, other[c]))),
        ),
        direct: angular,
        peak: axes.map((c) => weighted.reduce((v, t) => plus(v, t.value[c]), 0)),
      };
    });
    const twoFaces = donorFlux.map((d) => d.total);
    // Lower the first-reflection flux using mutually disjoint physical
    // source strips that are illuminated across their entire area. Both
    // surface cosines and Beer loss refer to the same source–mirror chord.
    const faces = [-1, 1].map(() => ({ power: zero(), directions: undefined }));
    const mirrorArea = mul(I(4), len);
    for (const [s, d] of domains.entries())
      for (const strip of solar[s].lit) {
        if (strip.emitter !== u.id) continue;
        const flux = clearMirrorDonorPower(
          sheet,
          n,
          mirrorArea,
          box,
          mirrorTips,
          d,
          strip,
          screens[s],
          index,
          air.sigma,
          rho,
        );
        for (const [i, part] of flux.entries()) {
          if (!part.directions) continue;
          const f = faces[i];
          for (const c of axes) f.power[c] = plus(f.power[c], part.power[c], 0);
          f.directions = f.directions
            ? f.directions.map(([l, h], j) => [
                Math.min(l, part.directions[j][0]),
                Math.max(h, part.directions[j][1]),
              ])
            : part.directions;
        }
      }
    const firstMirrorLower = axes.map((c) => plus(faces[0].power[c], faces[1].power[c], 0));
    const flights = faces
      .map((f, i) =>
        reflectedAirFlight(
          f,
          i ? 1 : -1,
          sheet,
          n,
          box,
          mirrorTips,
          obstacles,
          index,
          med,
          air.sigma,
          room.rectangles,
        ),
      )
      .filter(Boolean);
    const firstMirrorScatterLower = axes.map((c) => flights.reduce((s, f) => plus(s, f.power[c], 0), 0));
    const firstMirrorPower = axes.map((c) => {
      const accessPower = domains.reduce((v, d, s) => plus(v, times(access[s].access[c], emitted[s][c])), 0);
      const priorLoss = Math.max(
        ...domains.map((d, s) => settle(times(d.color[c], access[s].access[c]), d.color[c])),
      );
      const radiance = plus(
        plus(twoFaces[0][c], twoFaces[1][c]),
        times(scattered[c], times(air.albedo[c], intensities[c])),
      );
      const receiving = times(times(pi[1], aperture.area), radiance);
      const incoming = Math.min(times(pi[1], accessPower), times(entry[c], priorLoss), receiving);
      return Math.min(times(entry[c], rho[c]), plus(first[c], times(incoming, rho[c])));
    });
    const diameter = mul(I(2), sqrt(med.half.reduce((s, h) => add(s, mul(I(h), I(h))), I(0))))[1];
    const halo = axes.map((c) =>
      times(
        times(peak[c], rho[c]),
        times(air.albedo[c], Math.max(0, minus(I(1), beerEnclosure(times(air.sigma[c][1], diameter)))[1])),
      ),
    );
    // Classify at the last mirror between consecutive matte boundaries.
    // Its reverse first event is either a matte or an air collision. A
    // planar mirror cannot return directly to itself. The maximum
    // principle bounds illumination before that air collision by peak.
    const totalPeak = axes.map((c) => times(peak[c], rho[c]));
    const cosineMean = axes.map((c) =>
      Math.min(
        times(2, totalPeak[c]),
        plus(times(rho[c], plus(twoFaces[0][c], twoFaces[1][c])), times(2, halo[c])),
      ),
    );
    const powerAtMirror = (angular) => angular.map((v) => times(times(pi[1], aperture.area), v));
    const envelope = (maximum, angular, power) =>
      mirrorScatterEnvelope(air, med, diameter, maximum, angular, power);
    const all = envelope(totalPeak, cosineMean, powerAtMirror(cosineMean));
    const directPeak = axes.map((c) => times(rho[c], Math.max(...donorFlux.map((v) => v.peak[c]))));
    const directMean = axes.map((c) =>
      Math.min(times(2, directPeak[c]), times(rho[c], plus(donorFlux[0].direct[c], donorFlux[1].direct[c]))),
    );
    const directPower = powerAtMirror(directMean).map((p, c) => Math.min(p, firstMirrorPower[c]));
    const firstAir = envelope(directPeak, directMean, directPower);
    if (!all || !firstAir) return;
    const allAir = domains.map((d) => {
      const f = all.collect(d);
      return f.first(potential(d.box)).map((v, c) => plus(v, f.later[c]));
    });
    const drive = domains.map((d, s) =>
      [0, 1].map((e) =>
        axes.map((c) => {
          if (!e) return plus(incident[s][0][c], clear[s][0][c], 0);
          const scale = times(peak[c], times(d.color[c], rho[c]));
          const fromMatte = Math.min(
            times(scale, access[s].access[c]),
            plus(clear[s][1][c], times(scale, access[s].mixed[c])),
            plus(
              clear[s][1][c],
              plus(
                allAir[s][c],
                times(times(d.color[c], halo[c]), Math.min(1, times(4, access[s].projection.fraction))),
              ),
            ),
          );
          return plus(incident[s][1][c], fromMatte);
        }),
      ),
    );
    const settled = drive.map((d) => [d[0].slice(), zero()]);
    for (const c of axes) {
      const k = gains.map((row) => row[c].clear),
        j = gains.map((row) => row[c].rest);
      const h = drive.map((row) => row[1][c]);
      // Eliminate clear exchanges analytically. Disjoint first-hit histories
      // also satisfy the receiving albedo cap even when individual bounds sum
      // to more than one.
      const loop = times(k[0], k[1]);
      const scaled = (x, s) => settle(plus(x[s], times(k[s], x[1 - s])), loop);
      const gain = domains.map((d, s) => Math.min(d.color[c], plus(k[s], j[s])));
      const max = Math.min(
        settle(Math.max(...h), Math.max(...gain)),
        settle(Math.max(scaled(h, 0), scaled(h, 1)), Math.max(scaled(j, 0), scaled(j, 1))),
      );
      if (!Number.isFinite(max)) return;
      for (const s of [0, 1])
        settled[s][1][c] = Math.min(
          max,
          plus(h[s], times(gain[s], max)),
          plus(scaled(h, s), times(scaled(j, s), max)),
        );
    }
    const areaUpper = domains.map((d, s) =>
      axes.map((c) =>
        Math.min(
          times(area[s], settled[s][1][c]),
          settle(times(d.color[c], div(I(firstMirrorPower[c]), pi)[1]), d.color[c]),
        ),
      ),
    );
    const returned = reflectedMatteFeedback(
      domains,
      settled,
      areaUpper,
      firstMirrorPower,
      air,
      med,
      diameter,
      rho,
    );
    if (!returned) return;
    const afterAt = domains.map((d, s) => {
      const received = returned(
        d,
        domains.map((_, i) => (i === s ? zero() : gains[s].map((v) => v.clear))),
        access[s],
      );
      return (geometry) =>
        received(geometry).map((v, c) => Math.min(settled[s][1][c], plus(v, drive[s][1][c])));
    });
    const spatialBounds = settled.map((r, s) => [r[0], afterAt[s](arrival(domains[s], domains[s].box))]);
    let baseArrival;
    const baseReturned = () =>
      (baseArrival ??= reflectedMatteFeedback(
        domains,
        u.fields.map((f) => f.bounds),
        emitted,
        entry,
        air,
        med,
        diameter,
        zero(),
      ));
    return {
      id: u.id,
      entry,
      spatialBounds,
      returned,
      baseReturned,
      withoutDirect: (s, excluded) => u.fields[s].preparedRange(domains[s].box, excluded)[1],
      all,
      halo,
      peak,
      weights: u.weights,
      afterAt,
      authored: u.authored,
      incident,
      clear,
      drive,
      settled,
      firstMirrorLower,
      firstMirrorScatterLower,
      firstAir,
      flights,
      firstMirrorPower,
      areaUpper,
    };
  }
  const rows = units.map(solve);
  if (!rows.every(Boolean)) return;
  // The upper and lower terms describe the same cohort: uncollided
  // exterior supply to one matte, one mirror and one air collision.
  function prepareScatter(d) {
    const geometry = rows.map((u) => {
      const collectors = u.flights.map((f) => f.collect(d)).filter(Boolean),
        high = u.firstAir.collect(d);
      const upper = high.first(potential(d.box));
      return { u, collectors, high, upper };
    });
    function bind(powers) {
      const terms = geometry.map((t) => ({ ...t, power: powers.get(t.u.id) ?? t.u.authored }));
      const sum = (fn, e) => {
        const out = zero();
        for (const t of terms) {
          if (!t.power.some(Boolean)) continue;
          const v = fn(t);
          for (const c of axes) out[c] = plus(out[c], times(v[c], t.power[c], e), e);
        }
        return out;
      };
      const lower = (cell) =>
        sum(
          (t) =>
            t.collectors.reduce((v, f) => {
              const unit = f.lower(cell);
              return v.map((x, c) => plus(x, unit[c], 0));
            }, zero()),
          0,
        );
      const range = (cell) => {
        const v = potential(cell);
        return [lower(cell), sum((t) => t.high.first(v), 1)];
      };
      const bounds = [zero(), sum((t) => t.upper, 1)];
      return {
        bounds,
        lower,
        preparedRange: range,
        readPrepared(p, wo) {
          if (!d.accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
          return wo[d.axis] * d.sign > 0 ? range(p.map(I)) : [zero(), zero()];
        },
        withPowers(changes) {
          const next = new Map(powers);
          for (const { u } of geometry) {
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
    return bind;
  }
  const scatterOn = domains.map(prepareScatter);
  const thirds = new Map();
  let compartments;
  const openingGeometry = () => (compartments ??= openMatteCompartments(room, obstacles));
  return (pair, powers) => {
    function mix(key, s) {
      return [0, 1].map((e) =>
        axes.map((c) =>
          rows.reduce(
            (sum, u) => plus(sum, times(u[key][s][e][c], (powers.get(u.id) ?? u.authored)[c], e), e),
            0,
          ),
        ),
      );
    }
    const fields = [pair.first, pair.second].map((base, s) => {
      const extra = mix('spatialBounds', s);
      const reflectedScatter = scatterOn[s](powers),
        scatter = reflectedScatter.lower;
      const normalized = rows.map((u) => ({ apply: u.afterAt[s], power: powers.get(u.id) ?? u.authored }));
      const closed = domains[s].sealed;
      function tagged(cell) {
        if (closed?.contains(cell)) return [zero(), zero()];
        const geometry = arrival(domains[s], cell),
          high = zero();
        for (const t of normalized) {
          if (!t.power.some(Boolean)) continue;
          const term = t.apply(geometry);
          for (const c of axes) high[c] = plus(high[c], times(t.power[c], term[c]));
        }
        return [
          scatter(cell).map((v, c) => plus(v, extra[0][c], 0)),
          high.map((v, c) => Math.min(v, extra[1][c])),
        ];
      }
      const include = (range, delta) =>
        range && range.map((r, e) => r.map((v, c) => plus(v, delta[e][c], e)));
      function read(p, wo, op) {
        const b = op(p, wo);
        return b && wo[domains[s].axis] * domains[s].sign > 0 ? include(b, tagged(p.map(I))) : b;
      }
      return {
        bounds: closed?.contains(domains[s].box) ? [zero(), zero()] : include(base.bounds, extra),
        afterMirror: extra,
        reflectedScatter,
        afterMirrorAt(p, wo) {
          if (!domains[s].accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
          return wo[domains[s].axis] * domains[s].sign > 0 ? tagged(p.map(I)) : [zero(), zero()];
        },
        reflectedScatterLower(p, wo) {
          if (!domains[s].accepts(p) || wo?.length !== 3 || !wo.every(Number.isFinite)) return;
          return wo[domains[s].axis] * domains[s].sign > 0 && !closed?.contains(p.map(I))
            ? scatter(p.map(I))
            : zero();
        },
        exteriorMirror: mix('incident', s),
        clearMirrorDonation: mix('clear', s),
        firstMirrorDrive: mix('drive', s),
        read: (p, wo) => read(p, wo, base.read),
        readPrepared: base.readPrepared && ((p, wo) => read(p, wo, base.readPrepared)),
        preparedRange: (cell, omitDirect) => include(base.preparedRange(cell, omitDirect), tagged(cell)),
      };
    });
    const mixUpper = (fn, e = 1) =>
      axes.map((c) =>
        rows.reduce((v, u) => plus(v, times(fn(u)[c], (powers.get(u.id) ?? u.authored)[c], e), e), 0),
      );
    const feedback = {
      first: fields[0],
      second: fields[1],
      withMatteFeedback(receiver, side = 1) {
        const key = receiver + ',' + side;
        if (!thirds.has(key)) {
          const d = axialMatteDomain(room, receiver, side);
          if (!d || domains.some((t) => t.receiver === receiver)) return;
          const passive = feedback.collectOnward(receiver, side);
          thirds.set(
            key,
            passive &&
              thirdMatteReturn(
                room,
                domains,
                d,
                index,
                passive.withPowers(new Map(rows.map((u) => [u.id, u.authored]))),
                rows,
                air,
                obstacles,
                arrival,
                openingGeometry(),
              ),
          );
        }
        return thirds.get(key)?.(feedback, powers);
      },
      collectOnward(receiver, side, patch) {
        const d = axialMatteDomain(room, receiver, side, patch);
        return (
          d &&
          onwardMatteField(
            room,
            d,
            patch,
            domains,
            rows,
            obstacles,
            solar,
            air.sigma,
            index,
            mirror,
            sources[0][0].components.externalAt,
            potential,
            arrival,
            powers,
            openingGeometry(),
          )
        );
      },
      collectReflectedScatter(receiver, side, patch) {
        const d = axialMatteDomain(room, receiver, side, patch);
        return d && prepareScatter(d)(powers);
      },
      access,
      gains,
      backing: backing && {
        receiver: backing.receiver,
        height: backing.height,
        rim: backing.rim,
        tilt: backing.tilt,
      },
      reflectedFlights: rows.flatMap((u) =>
        u.flights.map((f) => ({
          emitter: u.id,
          length: f.length,
          directions: f.directions,
          support: f.support,
        })),
      ),
      firstMirrorScatterLower: mixUpper((u) => u.firstMirrorScatterLower, 0),
      firstMirrorLower: mixUpper((u) => u.firstMirrorLower, 0),
      firstMirrorPower: mixUpper((u) => u.firstMirrorPower),
      afterMirrorAreaUpper: domains.map((_, s) => mixUpper((u) => u.areaUpper[s])),

      withPowers: (changes) => pair.withPowers(changes).withMirrorFeedback(index),
    };
    return feedback;
  };
}
