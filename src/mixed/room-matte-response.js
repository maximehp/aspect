import { crossingMeasure, compareCrossing } from './crossing-measure.js';
// A comparison for every Lambertian sheet side in one discovered shell.
// Backward transport stops at an external source, a matte, an isotropic
// collision or absorption. A single finite mirror may intervene on a flight.
import { absorbingFootprints, hiddenMatteUpper } from './first-contact-footprint.js';
import { settledRoomAbsorption } from './settled-room-absorption.js';
import { excursionReturns } from './excursion-return.js';
import { matteAirChords } from './matte-air-chord.js';
import { parallelAirBridge } from './parallel-air-bridge.js';
import { sheetAperture, settledDiffuseCollection } from './settled-diffuse-collection.js';
import { finiteSheetFlight, coupledSheetFlight, directSheetInput, directPairResponse } from './finite-sheet-flight.js';
import { prepareExchangeFamily, sheetExchangeGeometry } from './sheet-donation.js';
import { jointSheetDrive, jointSheetFlight, sharedSheetSupport } from './joint-sheet-support.js';
import { reciprocalAperture, onwardAperture } from './reciprocal-aperture.js';
import { slabScattering, skyAirDrive } from './slab-scattering.js';
import { openAir, intersectionLaws, airGeneration, airPeers } from './air-intersection.js';
import { scatteredDepartures, departedAt } from './scattered-departure.js';
import {installLandingAir,landingAirLower} from './landing-air-room.js';
import { shadowLanding } from './affine-aperture-moments.js';
import { finiteSphereSource, uniformSphereLanding } from './finite-sphere-source.js';
import { landingAirAngle } from './landing-air-angle.js';
import { reserveLandings, positionLimit, continueDepth } from './landing-measure.js';
import { spatialSupply } from './spatial-landing.js';
import {clearRoomPorts} from './clear-room-ports.js';
import { matteReach } from './matte-reach.js';
import { laterAirDielectric } from './later-air-dielectric.js';
import { lastDiffuseSupply } from './last-diffuse-supply.js';
import { interiorMatteIngress } from './interior-matte-ingress.js';
import { firstRoomIngress } from './first-room-ingress.js';
import { exteriorRoundedSupply } from './exterior-rounded-supply.js';
import { matteMirrorField } from './matte-mirror-field.js';
import { plateReflector, preparePaneFeedback } from './pane-room-return.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { prepareOrientedRoom } from './oriented-room-return.js';
import { parallelGapComparisons } from './parallel-gap-escape.js';
import { directionsBetween } from './ggx-directional-measure.js';
import { donatedSheetReturns } from './donated-sheet-return.js';
import { collectiveMatteDonation } from './collective-matte-donation.js';
import { mirroredEmitterWindow } from './mirrored-emitter-window.js';
import {
  orientedUnit,
  lastWallGeometry,
  orderedWallMeasures,
  sharedLastEvents,
} from './room-absorption-return.js';
import { angularFlightLimits, totalScatterRatio } from './shared-scattering-budget.js';
import { lastCollisionMean } from './open-matte-compartment.js';
import { sheetChart, sheetCoordinate, sheetScalar } from '../sheet-geometry.js';
import { exact, roundedNumber, addQ, subQ, mulQ, absQ, dotQ, crossQ } from '../authored-scalar.js';
import { interval as I, add, mul, div, sqrt, pi, beerEnclosure } from '../elementary-interval.js';
import { matteDomain } from './direct-aperture-matte.js';
import { illuminatedMatteStrips } from './illuminated-diffuse-transfer.js';
import { prepareSheetDonations } from './sheet-room-donations.js';
import { visibleMatteSupply } from './visible-matte-supply.js';
import { obstacleBoxes } from './clear-air-volume.js';

// Only prepared fields with a bound on every measurable subset can
// transport concentration. A caller may supply a whole-cut mean alone.
const subsetProfiles = new WeakMap();
const axes = [0, 1, 2],
  one = [1, 1, 1],
  zero = () => [0, 0, 0];
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const sum = (a, b, e = 1) => (a && b ? Math.max(0, add(I(a), I(b))[e]) : a || b);
const times = (a, b, e = 1) => (a && b ? Math.max(0, mul(I(a), I(b))[e]) : 0);
const cmp = (a, b) => subQ(a, b).n;
const rgb = (v) => v?.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0);
function sheet(rec) {
  const chart = sheetChart(rec),
    normal = crossQ(chart.axisU, chart.axisV);
  const range = chart.center.map((q, j) => {
    const h = addQ(absQ(chart.axisU[j]), absQ(chart.axisV[j]));
    return [subQ(q, h), addQ(q, h)];
  });
  return {
    chart,
    normal,
    range,
    box: range.map(([l, h]) => [I(l)[0], I(h)[1]]),
    area: times(4, sqrt(I(dotQ(normal, normal)))[1]),
  };
}
function distanceSquared(a, b) {
  return axes.reduce((s, j) => {
    const v = sub(a[j], b[j]),
      h = Math.max(0, v[0], -v[1]);
    return sum(s, times(h, h, 0), 0);
  }, 0);
}
function density(area, distance, measure) {
  return distance > 0 ? Math.min(1, div(I(area), mul(I(distance), measure))[1]) : 1;
}
// A unit emitter contributes direct mass p. All other first events have
// total weight at most 1-p; a volume collision occupies at most w of it.
function scalarRoot(g, p) {
  if (!g || !p) return g === 1 ? 1 : 0;
  const a = mul(I(g), I(p)),
    den = add(sub(I(1), I(g)), a);
  return den[0] > 0 ? Math.min(1, div(a, den)[1]) : 1;
}
function average(p, S) {
  return Math.min(1, add(I(p), mul(sub(I(1), I(p)), I(S)))[1]);
}
function peaks(rows, alpha, wVolume, volumeAngle, c) {
  const common = Math.max(
    scalarRoot(alpha, volumeAngle),
    ...rows.map(({ color, p }) => scalarRoot(color[c], p[c])),
  );
  const V = times(alpha, average(volumeAngle, common));
  let S = 0;
  for (const { s, color, p } of rows) {
    const w = s.flight[c];
    const rho = color[c],
      q = p[c];
    if (!rho) continue;
    const plain = scalarRoot(rho, q);
    const den = sub(I(1), mul(I(rho), sub(sub(I(1), I(q)), I(w))));
    const forced = mul(I(rho), add(I(q), mul(I(w), I(V))));
    S = Math.max(S, plain, den[0] > 0 ? div(forced, den)[1] : 1);
  }
  S = Math.min(common, S);
  const baseline = average(volumeAngle, S),
    den = sub(I(1), mul(I(alpha), I(wVolume)));
  const scatter = mul(I(alpha), sub(I(baseline), mul(I(wVolume), I(S))));
  const source = Math.min(V, Math.max(times(alpha, baseline), den[0] > 0 ? div(scatter, den)[1] : 1));
  return { matte: S, air: Math.max(0, source), common };
}

// A last-wall angular relationship depends on oriented physical sheets.
// Gap escape also depends on extinction, coatings and possible intervening
// material. Every tested gap lies in the hull of its two finite sheets.
// Keep only detached operands here. Each drive supplies its own illumination.
function prepareWallDomains(sides, mirror, obstacles, sigma, alpha, room, cache = {}) {
  const chartKey = ({ center, axisU, axisV }) =>
    [...center, ...axisU, ...axisV].map((q) => q.n + '/' + q.d).join(',');
  const geometry = JSON.stringify([
    mirror && chartKey(mirror.chart),
    sides.map((s) => [chartKey(s.chart), s.side, s.law?.top]),
  ]);
  const domain = sides.map(({ id, side, geom, chart, unit, law, color }) => ({
    id,
    side,
    geom,
    chart,
    unit,
    law,
    color,
  }));
  if (cache.geometry !== geometry) {
    for (const s of domain) s.last = lastWallGeometry(s, domain, mirror);
    cache.orientations = prepareOrientedRoom(domain, mirror);
    cache.last = domain.map((s) => s.last);
    cache.geometry = geometry;
    cache.gapKey = undefined;
  }
  const hull = axes.map((j) => [
    Math.min(...sides.map((s) => s.geom.box[j][0])),
    Math.max(...sides.map((s) => s.geom.box[j][1])),
  ]);
  const local = obstacles.filter((box) =>
    axes.every((j) => box[j][0] <= hull[j][1] && box[j][1] >= hull[j][0]),
  );
  const gapKey = JSON.stringify([
    sigma,
    alpha,
    sides.map((s) => [s.id, s.color, !!s.law, room.rectangles[s.id].material?.roughness]),
    local.map((box) => [box.receiver, ...box]),
  ]);
  if (cache.gapKey !== gapKey) {
    cache.gaps = domain.map((s) => parallelGapComparisons(s, domain, local, sigma, alpha, room));
    cache.gapKey = gapKey;
  }
  for (const [i, s] of sides.entries()) {
    s.last = cache.last[i];
    s.gaps = cache.gaps[i];
  }
  return cache.orientations;
}

export function roomMatteResponse(room, air, direct, { collectiveDonation = false, laws = new Map(),solidBody,sheetGeometry,commonInterior,physicalObstacles } = {}) {
  const medium = room.media?.[0];
  if (
    !air?.entries.length ||
    room.media.length !== 1 ||
    medium.emission ||
    (medium.phase ?? 'isotropic') !== 'isotropic' ||
    (medium.anisotropy ?? 0) !== 0 ||
    !rgb(medium.scattering) ||
    !rgb(medium.absorption) ||
    [...(room.solids ?? []), ...(room.roundedBoxes ?? [])].some((b) => b.emission)
  )
    return;
  const rr = room.rectangles,
    shell = air.shellLimits,
    sheets = commonInterior
      ? [...(commonInterior.sheets ??= commonInterior.room.rectangles.map(frame)), frame(rr.at(-1))]
      : rr.map(frame);
  function frame(rec) {
    const g = sheet(rec);
    g.origin = g.chart.center.map(I);
    g.unit = orientedUnit(g, 1);
    return g;
  }
  const mirrors = rr.flatMap((r, id) => (r.material?.kind === 'mirror' ? [id] : []));
  if (mirrors.length > 1) return;
  const mirror = mirrors.length ? sheets[mirrors[0]] : undefined;
  const silver = mirror ? rr[mirrors[0]].material.reflectance : zero();
  if (!rgb(silver) || silver.some((x) => x > 1)) return;
  const obstacles = physicalObstacles ?? obstacleBoxes(room);
  if (!obstacles) return;
  prepareExchangeFamily(room,sheets,obstacles,sheetGeometry?.exchanges);
  const Sbox = shell.map(([l, h]) => [I(l)[0], I(h)[1]]);
  const diam = sqrt(
    Sbox.reduce((s, r) => {
      const h = sub(I(r[1]), I(r[0]));
      return add(s, mul(h, h));
    }, I(0)),
  )[1];
  const sigma = axes.map((c) => add(I(medium.scattering[c]), I(medium.absorption[c])));
  const alpha = axes.map((c) =>
    medium.scattering[c] ? Math.min(1, div(I(medium.scattering[c]), sigma[c])[1]) : 0,
  );
  const w = sigma.map((s, c) =>
    medium.scattering[c]
      ? Math.min(1, sub(I(1), beerEnclosure(times(mirror ? 2 : 1, times(s[1], diam))))[1])
      : 0,
  );
  const flight = angularFlightLimits(Sbox, !!mirror, sigma);
  const directFlight = mirror ? angularFlightLimits(Sbox, false, sigma) : flight;
  const wMatte = w.map((v, c) => Math.min(v, flight.matte[c])),
    wVolume = w.map((v, c) => Math.min(v, flight.volume[c]));
  const sides = [];
  for (const [id, rec] of rr.entries()) {
    const mat = rec.material ?? { kind: 'diffuse', color: rec.color };
    const law = laws.get(id),
      color = law ? mat.reflectance : mat.color;
    if (rec.emission || (!law && mat.kind !== 'diffuse')) continue;
    if (!rgb(color) || color.some((x) => x > 1)) return;
    const geom = sheets[id],
      { range, normal, chart } = geom;
    if (range.some(([l, h], j) => cmp(h, shell[j][0]) < 0n || cmp(l, shell[j][1]) > 0n)) continue;
    const within = range.every(([l, h], j) => cmp(l, shell[j][0]) >= 0n && cmp(h, shell[j][1]) <= 0n);
    for (const side of [1, -1]) {
      if (
        range.some(
          ([l, h], j) =>
            !cmp(l, h) &&
            ((!cmp(l, shell[j][0]) && normal[j].n * BigInt(side) < 0n) ||
              (!cmp(h, shell[j][1]) && normal[j].n * BigInt(side) > 0n)),
        )
      )
        continue;
      sides.push({
        id,
        side,
        geom,
        chart,
        within,
        unit: orientedUnit(geom, side),
        color,
        law,
        coating: law?.coating ?? color,
        flight: law ? w : wMatte,
        lamps: [],
      });
    }
  }
  if (!sides.length) return;
  const ids = [...new Set(air.entries.map((e) => e.emitter))];
  for (const s of sides)
    s.price = s.color.map((rho) => (rho === 1 ? Infinity : rho ? div(I(rho), sub(I(1), I(rho)))[1] : 0));
  const maxPrice = axes.map((c) => Math.max(...sides.map((s) => s.price[c])));
  for (const s of sides) if (s.law) s.price = s.price.map((v) => times(v, s.law.top));
  const wallFlight = sides.some((s) => s.law && s.color.some(Boolean)) ? w : wMatte;
  const wallCache = commonInterior ? (commonInterior.wallGeometry ??= {}) : sheetGeometry?.wallGeometry;
  const orientations = prepareWallDomains(sides,mirror,commonInterior?.obstacles ?? obstacles,
    sigma,alpha,commonInterior?.room ?? room,wallCache);
  const apertureIds = [...new Set(air.entries.map((e) => e.aperture))];
  let virtualGate, reflectedPane, exteriorRoom, firstPane;
  let firstIngress;
  const lamps = ids.map((id) => {
    const source = sheets[id],
      gates = air.entries.filter((e) => e.emitter === id);
    const imageDist = mirror ? distanceSquared(mirror.box, source.box) : 0;
    const windows = mirror
      ? gates.map((g) => mirroredEmitterWindow(mirror.chart, source.chart, sheets[g.aperture].chart))
      : [];
    virtualGate ??= windows[0]?.virtualGate;
    const admitted = (box) =>
      Math.min(
        1,
        windows.reduce((v, f) => sum(v, f(box)), 0),
      );
    const image = (measure, c, fraction) =>
      mirror ? times(silver[c], density(times(fraction, source.area), imageDist, measure)) : 0;
    const angle = (box, measure, im) =>
      Math.min(1, sum(density(source.area, distanceSquared(box, source.box), measure), im));
    // Every direct or once-mirrored exterior flight must cross its own
    // physical window and finite emitter on that same ray.
    function pupilCaps(cell, normal) {
      const lamp = finitePupilMeasure(source, cell, normal);
      let direct = 0,
        reflected = 0;
      const mirrorCap = mirror ? finitePupilMeasure(mirror, cell, normal) : 0;
      for (const [j, gate] of gates.entries()) {
        direct = sum(direct, Math.min(lamp, finitePupilMeasure(sheets[gate.aperture], cell, normal)));
        if (!mirrorCap) continue;
        const image = windows[j];
        const part = Math.min(
          finitePupilMeasure(image.virtualGate, cell, normal),
          finitePupilMeasure(image.virtualSource, cell, normal, image(cell)),
        );
        reflected = sum(reflected, part);
      }
      return { direct: Math.min(lamp, direct), reflected: Math.min(mirrorCap, reflected) };
    }
    const rows = sides.map((s) => {
      const frames = gates.map((g) => direct({ ...g, receiver: s.id, side: s.side })?.bind());
      const fields = frames.filter(Boolean).map(matteDomain);
      const full = fields.length === gates.length;
      const d = fields[0];
      const lit = s.within ? fields.flatMap(illuminatedMatteStrips) : [];
      const upper = frames.filter(Boolean).map((f) => f.bounds(one)[1]);
      const straight = full ? axes.map((c) => upper.reduce((x, r) => sum(x, r[c]), 0)) : one;
      const fraction = admitted(s.geom.box);
      const cap = pupilCaps(s.geom.box, s.unit);
      const lampWeight = s.law
        ? s.law.ratio(s.unit, undefined, directionsBetween(s.geom.box, source.box))[1]
        : 1;
      const mirrorWeight = s.law?.top ?? 1;
      const p = axes.map((c) => {
        const cos = s.coating[c] && full ? div(I(straight[c]), I(s.coating[c]))[1] : 1;
        const im = image(pi, c, fraction);
        return Math.min(
          1,
          times(Math.max(lampWeight, mirrorWeight), angle(s.geom.box, pi, im)),
          sum(
            times(lampWeight, Math.min(cos, cap.direct)),
            times(mirrorWeight, Math.min(im, times(silver[c], cap.reflected))),
          ),
        );
      });
      return { s, d, fields, lit, p, mirrorPupil:Math.min(1,times(cap.reflected,Math.max(...silver))), color: s.color, full, sourceBox: source.box };
    });
    const fullAngle = mul(I(4), pi),
      volumeFraction = admitted(Sbox);
    const volumePupil = pupilCaps(Sbox);
    const Vq = axes.map((c) =>
      Math.min(
        angle(Sbox, fullAngle, image(fullAngle, c, volumeFraction)),
        sum(volumePupil.direct, times(silver[c], volumePupil.reflected)),
      ),
    );
    const peak = axes.map((c) => peaks(rows, alpha[c], wVolume[c], Vq[c], c));
    const directed = peak.map((p, c) =>
      orientations.refine(rows, alpha[c], wVolume[c], Vq[c], c, p.common, silver[c]),
    );
    for (const [c, p] of peak.entries()) {
      p.previousCommon = p.common;
      p.common = directed[c].common;
      p.matte = Math.min(p.matte, directed[c].matte);
      p.air = Math.min(p.air, directed[c].air);
    }
    const entry = air
      .withPowers(new Map(ids.map((k) => [k, k === id ? one : zero()])))
      .entryPowerUpper.map((v) => (v ? div(I(v), pi)[1] : 0));
    const limits = rows.map(({ s, color, p }, i) =>
      axes.map((c) => {
        const rho = color[c],
          S = peak[c].matte,
          V = peak[c].air;
        return {
          peak: Math.min(
            directed[c].sides[i],
            S,
            times(
              rho,
              Math.min(1, sum(average(p[c], S), times(s.flight[c], Math.max(0, sub(I(V), I(S))[1])))),
            ),
          ),
        };
      }),
    );
    const scatterRatios = [],
      fullAir = [];
    const volume = axes.map((c) => {
      const v = peak[c].air,
        J = times(sigma[c][1], v);
      const ratio =
        medium.absorption[c] > 0 ? div(I(medium.scattering[c]), I(medium.absorption[c]))[1] : Infinity;
      const total = totalScatterRatio(
        times(alpha[c], w[c]),
        times(alpha[c], wallFlight[c]),
        times(alpha[c], wVolume[c]),
        maxPrice[c],
        ratio,
      );
      scatterRatios.push(total);
      fullAir.push(lastCollisionMean(times(times(0.25, entry[c]), ratio), J));
      return Math.min(
        times(directFlight.matte[c], v),
        lastCollisionMean(times(times(0.25, entry[c]), total), J),
      );
    });
    const sheetDonations = prepareSheetDonations(room,rows,id,obstacles,sigma,sheets,sheetGeometry);
    let links = 0,
      regions = 0;
    for (const t of rows) {
      const into = [];
      if (t.d?.axis !== undefined)
        for (const donor of rows) {
          if (!donor.lit.length || donor.s.id === t.s.id || donor.d?.axis === undefined) continue;
          const op = visibleMatteSupply(room, donor.d, t.d, donor.lit, id, obstacles, sigma, sheets, sheetDonations.work);
          if (op) {
            into.push({ donor: donor.s.id, side: donor.s.side, op });
            links++;
            regions += op.regions;
          }
        }
      t.sheetDonors = sheetDonations.onto(t);
      t.airSources = sheetDonations.launches;
      t.into = into;
      // Share the exact same tagged field with later material and dielectric
      // reads. Different proofs for one lamp, donor and side may overlap.
      const routes = into.map(({donor, side, op}) => ({donor, side, old:op}));
      for(const {id, side, op} of t.sheetDonors){
        const route = routes.find(r=>r.donor===id && r.side===side);
        if(route)route.solar=op;
        else routes.push({donor:id,side,solar:op});
      }
      t.firstDonation = cell => {
        const value=zero();
        for(const {old,solar} of routes) {
          const prior=old?.lower(cell), bright=solar?.lower(cell);
          for(const c of axes)value[c]=sum(value[c],Math.max(prior?.[c]??0,bright?.[c]??0),0);
        }
        return value;
      };
      t.s.lamps.push({
        t,
        into,
        peak,
        entry,
        volume,
        limits,
        fullAir,
        scatter: t.s.flight,
        gaps: t.s.gaps.map((g) => g.prepare(source.box, windows)),
        image: (cell) => {
          const f = admitted(cell);
          return axes.map((c) => image(pi, c, f));
        },
      });
    }
    const donatedReturns=donatedSheetReturns(room,rows,obstacles,sigma,sheets,sheetGeometry);
    const collective = collectiveDonation
      ? collectiveMatteDonation(room, rows, id, obstacles, sigma)
      : undefined;
    for (const t of rows) t.collective = collective;
    return {
      id,
      donatedReturns,
      mirroredVolume:axes.map(c=>Math.min(1,times(silver[c],volumePupil.reflected))),
      collective: collective && {
        gain: collective.gain,
        terms: collective.terms,
        groups: collective.groups,
        seeds: collective.seeds,
      },
      peak,
      entry,
      volume,
      fullAir,
      scatterRatios,
      orientations: orientations.classes,
      limiting: axes.map((c) => {
        const i = directed[c].sides.indexOf(directed[c].matte);
        return { receiver: rows[i].s.id, side: rows[i].s.side, drive: rows[i].p[c] };
      }),
      links, sheetWork:sheetDonations.work,
      regions,
      litSurfaces: rows
        .filter((r) => r.lit.length)
        .map((r) => ({ id: r.s.id, side: r.s.side, regions: r.lit.length })),
      strips: rows.reduce((n, r) => n + r.lit.length, 0),
      power: rr[id].emission[0].rgb.slice(),
    };
  });
  let footprints, airChords;
  const bridges = new Map();
  const transferPorts = new Map();
  // A requested comparison travels with the physical material, independent
  // of spectrum and view. Charge every additional landing at preparation.
  const jointDrives = new WeakMap();
  const skyDrives = new WeakMap();
  const airVolumes = new Map();
  const insideAir = axes.map((j) => {
    const o = exact(medium.center[j]),
      h = exact(medium.half[j]);
    return [I(subQ(o, h))[1], I(addQ(o, h))[0]];
  });
  const reachByEmitter = new Map();
  let clearPorts;
  for (const [i] of lamps.entries()) {
    if (sides.some((s) => s.lamps[i]?.t.sheetDonors.some((link) => link.op.operands?.foot.lower.length || link.op.operands?.foot.swept?.().length))) {
      clearPorts ??= clearRoomPorts(sides, sheets, obstacles, Sbox, sheetGeometry?.redistributionGeometry, medium);
      reachByEmitter.set(i, matteReach(sides, i, sigma, medium.scattering, insideAir, clearPorts, sheetGeometry?.stripMeasures));
    }
  }
  const crossing = crossingMeasure(clearPorts?.volumes, sides, sigma);
  const excursions = excursionReturns(clearPorts?.volumes, sides, insideAir, sigma, medium.scattering);
  function jointGeometry(source, target, geometry) {
    if (!source?.within || !target?.within || source.law || target.law) return;
    const a = source.lamps[0]?.t.d,
      b = target.lamps[0]?.t.d;
    if (a?.axis === undefined || b?.axis === undefined) return;
    const address = [source.id, source.side, target.id, target.side].join(',');
    const prior = sheetGeometry?.current.get(address) ?? sheetGeometry?.previous?.get(address);
    const g = geometry ?? sheetExchangeGeometry(room, a, b, obstacles, prior, undefined, sheets);
    if (!g) return;
    if (sheetGeometry) sheetGeometry.current.set(address, g);
    return { a, b, g };
  }
  function apertureBox(b, ranges) {
    if (!Array.isArray(ranges) || ranges.length !== 2) return;
    const box = b.box.slice();
    for (const [i, j] of axes.filter((j) => j !== b.axis).entries()) {
      const r = ranges[i];
      if (
        !Array.isArray(r) ||
        r.length !== 2 ||
        !r.every(Number.isFinite) ||
        r[0] >= r[1] ||
        r[0] < I(b.qbox[j][0])[1] ||
        r[1] > I(b.qbox[j][1])[0]
      )
        return;
      box[j] = r.slice();
    }
    return box;
  }
  function jointArrival(emitter, source, target, drive, geometry) {
    const pair = jointGeometry(source, target, geometry);
    if (!pair) return;
    const { a, b, g } = pair;
    const support = sharedSheetSupport(g, a, b);
    const arrival = jointSheetFlight(drive, g, support, target.color, sigma);
    if (!arrival) return;
    return {
      emitter,
      order: arrival.order,
      groups: arrival.groups,
      products: arrival.products,
      volumes: support.volumes,
      intersections: support.rows.length,
      coefficients: arrival.groups * 3 * (arrival.order + 4),
      ...(drive.lower && {
        collectPair(ranges) {
          const box = apertureBox(b, ranges);
          if (!box) return;
          const result = reciprocalAperture(g, support, drive.lower, box, target.color, source.color, sigma);
          if (!result) return;
          const airUpper = slabScattering(
            g,
            drive.lower,
            box,
            result.targetArea,
            target.color,
            medium,
            sigma,
            insideAir,
          );
          return {
            ...result,
            airUpper: airUpper && { endpoints: airUpper.endpoints, channels: airUpper.channels },
            onto(id, side) {
              const next = sides.find((s) => s.id === id && s.side === side);
              const flight = jointGeometry(target, next);
              if (!flight) return;
              const onward = onwardAperture(flight.g, box, result, next.color, sigma);
              if (airUpper) onward.airUpper = airUpper.onto(flight.g, next.color);
              return onward;
            },
          };
        },
      }),
      lower(cell, work) {
        if (
          !Array.isArray(cell) ||
          cell.length !== 3 ||
          !cell.every(
            (r, j) =>
              Array.isArray(r) &&
              r.length === 2 &&
              r.every(Number.isFinite) &&
              b.box[j][0] <= r[0] &&
              r[0] <= r[1] &&
              r[1] <= b.box[j][1],
          )
        )
          return;
        return arrival.lower(cell, work);
      },
      onto(id, side) {
        const next = sides.find((s) => s.id === id && s.side === side);
        return jointArrival(emitter, target, next, arrival);
      },
    };
  }
  function airLanding(source, s, i, lower, box, reuse) {
    const b = s.lamps[i].t.d;
    const a = source.lamps[i].t.d;
    const preparation = {};
    function volumes(domain) {
      if (!airVolumes.has(domain))
        airVolumes.set(
          domain,
          openAir(domain, insideAir, obstacles, sheetGeometry?.redistributionGeometry, preparation, medium),
        );
      return airVolumes.get(domain);
    }
    const result = intersectionLaws(
      a,
      b,
      volumes(a),
      volumes(b),
      lower,
      box,
      s.color,
      sigma,
      medium.scattering,
      false,
      sheetGeometry,
      reuse,
    );
    Object.assign(result.work, preparation);
    return result;
  }
  function skyDrive(d) {
    if (!skyDrives.has(d)) skyDrives.set(d, skyAirDrive(d));
    return skyDrives.get(d);
  }
  function nextLanding(from, id, sign) {
    const receiver = sides.find((d) => d.id === id && d.side === sign);
    const pair = jointGeometry(from, receiver);
    if (!pair) return;
    const inner=pair.a.qbox.map(([l,h],j)=>j===pair.g.a?pair.g.plane:[I(l)[1],I(h)[0]]);
    return { receiver, inner, g: pair.g, support: sharedSheetSupport(pair.g, pair.a, pair.b) };
  }
  // All prepared comparisons are unit-emitter functions. A new
  // spectrum reuses them. Different first donor sides are disjoint.
  const airStart = performance.now(),
    peers = ids.map((id) => airPeers(rr[id].center)),
    generation = airGeneration(sheetGeometry?.redistributionGeometry ?? {}),
    airWork = { relationships: 0, positive: 0, additional: 0, additionalPositive: 0, selfPositive: 0 };
  const outgoing = new Map();
  reachByEmitter.values().next().value?.forEachOpening((from,to,source)=>{
    if(!outgoing.has(from))outgoing.set(from,new Map());
    const owners=outgoing.get(from);
    if(!owners.has(to))owners.set(to,[]);
    owners.get(to).push(source);
  });
  for(const [s,owners] of outgoing)outgoing.set(s,[...owners.values()]);
  for (const s of sides)
    for (const [i, { t }] of s.lamps.entries()) {
      t.airLandings = [];
      if (!s.within || s.law || t.d?.axis === undefined || t.d.sealed?.contains(t.d.box) ||
          !medium.scattering.some(Boolean)) continue;
      for (const launch of t.airSources) {
        const { source } = launch;
        const d = source.lamps[i].t.d;
        if (d?.axis === undefined) continue;
        const additional = !t.sheetDonors.some(link => link.id === source.id && link.side === source.side);
        const lower = launch.lower ?? skyDrive(d);
        if (!lower?.length) continue;
        const pair = [source.id, source.side, s.id, s.side].join(',');
        const key = i + ',' + pair;
        const result = airLanding(source, s, i, lower, t.d.box, {
          generation, key, pair, peers: peers[i], openings: outgoing.get(s),
        });
        airWork.relationships++;
        if (additional) airWork.additional++;
        for (const [key, n] of Object.entries(result.work)) airWork[key] = (airWork[key] ?? 0) + n;
        if (!result.groups.some(group=>group.length)) continue;
        airWork.positive++;
        if (additional) airWork.additionalPositive++;
        if (source === s) airWork.selfPositive++;
        t.airLandings.push({ source, groups: result.groups });
      }
    }
  if (generation) generation.previous = undefined;
  for (const peer of peers) peer.previous = undefined;
  airWork.ms = performance.now() - airStart;
  const departureStart = performance.now();
  airWork.departures = scatteredDepartures(reachByEmitter.values().next().value,sigma);
  airWork.departures.ms = performance.now()-departureStart;
  function airAt(t, cell, self, more) {
    const out = zero();
    for (const { source, groups } of t.airLandings)
      for (const group of groups) {
        let best;
        for(const law of group){
          if (!law.box.every(([l,h],j)=>j===t.d.axis || (l<=cell[j][0] && cell[j][1]<=h)))continue;
          const location=cell.slice();
          location[t.d.axis]=t.d.box[t.d.axis];
          const v=law.read(location);
          if(!best)best=v;
          else for(const c of axes)best[c]=Math.max(best[c],v[c]);
        }
        const sink = source===t.s ? (group===groups[0]?self:more) : out;
        if(best)for(const c of axes)sink[c]=sum(sink[c],best[c],0);
      }
    return out;
  }
  // One physical volume request per donating relationship. Only the
  // geometric contraction survives, and only after matching its operands.
  const landingOwner = sheetGeometry?.redistributionGeometry ?? {};
  const landingVolumes = (landingOwner.landingVolumes ??= new Map());
  // A packed vertex extent can protrude past its own supporting
  // plane. Recover an endpoint only after exact equality with its
  // binary representation. Keep every nonrepresentable endpoint padded.
  const extentStart = performance.now();
  const flightObstacles = obstacles.map((o) => {
    const sheet = sheets[o.receiver];
    if (!sheet) return o;
    const box = Object.assign([], o);
    for (const j of axes)
      box[j] = sheet.range[j].map((q, e) => {
        const x = roundedNumber(q);
        return Number.isFinite(x) && cmp(exact(x), q) === 0n ? x : o[j][e];
      });
    return box;
  });
  const extentMs = performance.now() - extentStart;
  airWork.followingMatte = installLandingAir(
    sides,
    ids,
    medium,
    insideAir,
    flightObstacles,
    airVolumes,
    landingOwner,
    landingVolumes,
  );
  airWork.followingMatte.extentMs = extentMs;
  airWork.followingMatte.totalMs = performance.now() - extentStart;
  const returnGeometry = { airCoverage: sheetGeometry?.airCoverage, redistributionGeometry: sheetGeometry?.redistributionGeometry, solidPupils: sheetGeometry?.solidPupils, previousSolidPupils: sheetGeometry?.previousSolidPupils };
  const facing = () => footprints ??= absorbingFootprints(room, solidBody, sides, obstacles, mirror);
  // One current physical aperture per side and lamp in this immutable
  // geometry epoch. Source power is never part of the geometric law.
  let landingLosses;
  const collectedFlights = new Map(),
    unitContinuations = new WeakMap(),
    liveCollections = new WeakMap();
  function onwardCollection(source, box, admitted, weights, id, side) {
    const address = [source.id, source.side, id, side].join(',');
    const key = JSON.stringify([box, [...admitted].sort()]);
    let pack = collectedFlights.get(address)?.deref();
    const reused = pack?.key === key;
    if (!reused) {
      const next = nextLanding(source, id, side);
      if (!next || !box) return;
      const work = { openings: next.support.open.length };
      const fields = [...reachByEmitter].map(([i, reach]) => {
        const rows = reach.project(source, box, admitted, next, work);
        return [i, spatialSupply(next.receiver, [rows, []], nextLanding, sigma, {}, continueDepth)];
      });
      pack = { key, fields, work };
      collectedFlights.set(address, new WeakRef(pack));
    }
    function wrap(fields) {
      return {
        count: fields.reduce((n, [, f]) => n + f.count, 0),
        lower(cell, counts) {
          const result = zero();
          for (const [i, f] of fields) {
            const v = f.lower(cell, counts);
            if (!v) return;
            for (const c of axes) result[c] = sum(result[c], times(weights[i][c], v.first[c], 0), 0);
          }
          return result;
        },
        onto(...args) {
          // The parent unit fields fix all previous restrictions, geometry,
          // coatings and extinction. Only the new physical cut remains.
          // Share a live unit continuation across spectral bindings. The
          // enclosing crossing alternative still charges its own work.
          const [id, side, ranges, options] = args;
          const valid = Number.isInteger(id) && (side === 1 || side === -1) &&
            (ranges === undefined || (Array.isArray(ranges) && ranges.length === 2 &&
              ranges.every(r => Array.isArray(r) && r.length === 2 && r.every(Number.isFinite) && r[0] < r[1])));
          const cut = valid && JSON.stringify([id, side, ranges, options?.contract === 'all' ? 'all' : !!options?.contract]);
          const prior = valid && unitContinuations.get(fields);
          let next = prior && prior.cut === cut && prior.ref.deref();
          const reused = !!next;
          if (!next) {
            next = fields.map(([i, f]) => [i, f.onto(...args)]).filter(([, f]) => f);
            if (valid && next.length) unitContinuations.set(fields, { cut, ref: new WeakRef(next) });
          }
          if (next.length) return { ...wrap(next), reused, work: reused ? [] : next.map(([, f]) => f.work) };
        },
      };
    }
    const result = { ...wrap(pack.fields), reused, work: reused ? {} : { ...pack.work } };
    liveCollections.set(result, pack);
    return result;
  }
  const sphereRegions=new Map();
  function bind(weights, pane, exterior) {
    const physicalBoundaries=new Map();
    const matteRanges = new Map();
    const sheetFlights = new WeakMap(), continuations=new WeakMap();
    // Keep one requested aperture per physical relationship. This map
    // belongs to the unit room, shared only across its spectrum bindings.
    function prepareTransfer(target, id, side, sourceRange, receiverRange, includeRoom) {
      const donor = sides.find((d) => d.id === id && d.side === side);
      const input = matteRanges.get(donor);
      const a = donor?.lamps[0]?.t.d,
        b = target.lamps[0]?.t.d;
      if (!input || a?.axis === undefined || b?.axis === undefined) return;
      const address = [id, side, target.id, target.side].join(',');
      const key = JSON.stringify([sourceRange, receiverRange]);
      let port = transferPorts.get(address);
      const retained = port?.key === key;
      if (!retained) {
        const existing = target.lamps
          .flatMap((l) => l.t.sheetDonors)
          .find((d) => d.id === id && d.side === side);
        const prior = sheetGeometry?.current.get(address) ?? sheetGeometry?.previous?.get(address);
        const g =
          existing?.op.geometry ?? sheetExchangeGeometry(room, a, b, obstacles, prior, undefined, sheets);
        if (g) sheetGeometry?.current.set(address, g);
        const flight = finiteSheetFlight(room, g, obstacles, a, b, sourceRange, receiverRange, sigma);
        if (!flight) return;
        port = { key, flight, uv: g.uv, paired: directPairResponse(flight, donor, target, g.uv) };
        transferPorts.set(address, port);
      }
      const { flight, uv, paired } = port;
      const settled = includeRoom && flight.bind(input);
      if (includeRoom && !settled) return;
      function opposite(reverse) {
        const other = sheetFlights.get(reverse);
        return other?.donor === target && other.target === donor ? other.flight : undefined;
      }
      const prepared = {
        ...flight,
        ...settled,
        retained,
        reusedKernel: flight.reusedKernel || (retained && flight.hasKernel),
        direct: directSheetInput(donor, target, weights, uv),
        couple(reverse, drive) {
          const other = opposite(reverse);
          if (other && drive) return coupledSheetFlight(flight, other, drive);
        },
        directResponse(reverse) {
          const other = opposite(reverse);
          if (other) return paired(other, weights);
        },
      };
      // A zero infimum on the sending side need not imply zero transfer.
      // Use only histories restricted to this very source aperture. Keep
      // the full settled upper and compare overlapping lower proofs.
      function carry(result, source, spatial) {
        if (!result?.bounds || flight.kind === 'dark') return result;
        const limit =
          source.meanUpper &&
          positionLimit(
            a.axis,
            b.axis,
            flight.source,
            (area) => source.meanUpper(area),
            result.bounds[1],
            target.color,
            source === input ? { mean: input.meanUpper, scale: [1, 1, 1] } : subsetProfiles.get(source),
            { domain: flight.domain, norm: flight.norm, cap: result.cap },
          );
        if (!limit && !spatial?.count) return result;
        const previous = result.preparedRange;
        if (limit) result.meanUpper = limit.meanUpper;
        if (limit?.profile) subsetProfiles.set(result, limit.profile);
        if (spatial?.count) {
          result.spatialComparison = spatial;
          continuations.set(result, { target, spatial });
        }
        result.preparedRange = (cell, work) => {
          const prior = previous(cell, work);
          if (!prior) return;
          const value = spatial?.count ? spatial.lower(cell, work) : zero();
          const cap = limit?.(cell);
          if (work && cap) work.massLimits = (work.massLimits ?? 0) + 1;
          return [
            prior[0].map((x, c) => Math.max(x, value[c])),
            prior[1].map((x, c) => Math.min(x, cap?.[c] ?? Infinity)),
          ];
        };
        return result;
      }
      if (includeRoom && flight.kind !== 'dark') {
        const owners = new Set(sides.map((d) => d.id + ',' + d.side));
        const prior = reachByEmitter.size
          ? onwardCollection(donor, flight.source, owners, weights, target.id, target.side)
          : undefined;
        // The actual source cut is shared by this finite flight and
        // whole-side observations. Restrict the measure before any read.
        const rows = [];
        const work = { tests: 0, intersections: 0, endpoints: 0, terms: 0, declines: 0 };
        for (const i of reachByEmitter.keys()) crossing(donor, i, flight.source, owners, work, rows);
        const link = crossing.onto(donor, rows, target.id, target.side, weights);
        const spatial = compareCrossing(prior, link && {
          ...link,
          onto: (...args) => link.onto(nextLanding, ...args),
        });
        prepared.crossingWork = { ...work, link: link?.work };
        carry(prepared, input, spatial);
      }
      // Only compose visibility in the same immutable binding, on the
      // same oriented material. An arbitrary incoming field can still
      // provide a power bound without inheriting another scene's stops.
      prepared.bind = (source) => {
        const result = flight.bind(source);
        const prior = continuations.get(source);
        const spatial =
          result && prior?.target === donor && flight.kind !== 'dark'
            ? prior.spatial.onto(
                target.id,
                target.side,
                uv.map((j) => flight.source[j]),
              )
            : undefined;
        return carry(result, source, spatial);
      };
      sheetFlights.set(prepared, { donor, target, flight });
      return prepared;
    }
    let paneField, exteriorField;
    const outdoor=exterior?.bind(weights);
    if(outdoor){
      // Hulls, first-flight unit flux and exterior returns depend on
      // geometry. The ingress binding applies the current source spectra.
      firstIngress ??= firstRoomIngress(room,sheets,lamps,obstacles,shell,pane,alpha,exterior,air.firstFlightPlanes);
      outdoor.firstIngress = firstIngress?.(weights);
      let field;const airAfter=new Map();
      outdoor.laterAirIngress=(oblique)=>{
        if(!outdoor.firstIngress)return;
        if(!airAfter.has(oblique))airAfter.set(oblique,laterAirDielectric(sides,weights,lamps,outdoor.firstIngress,obstacles,medium,shell,oblique,landingOwner));
        return airAfter.get(oblique);
      };
      const later=new Map();
      outdoor.laterMatteIngress=(jointFlights,resolvedBoundaries=false)=>{
        const key=Number(!!jointFlights)+2*Number(!!resolvedBoundaries);
        if(!outdoor.firstIngress)return;
        if(!later.has(key))later.set(key,interiorMatteIngress(sides,weights,obstacles,sigma,
          lastDiffuseSupply(weights,outdoor.firstIngress,sigma,jointFlights,resolvedBoundaries&&physicalBoundaries,facing())));
        return later.get(key);
      };
      outdoor.matteIngress=()=>field??=interiorMatteIngress(sides,weights,obstacles,sigma);
    }
    const budgets=new Map();
    let allVisits;
    function settledMeasure() {
      if (!outdoor?.firstIngress) return;
      if (allVisits === undefined)
        allVisits = settledRoomAbsorption(room,sheets,obstacles,outdoor.firstIngress,weights,shell,sides,returnGeometry,solidBody) ?? null;
      return allVisits ?? undefined;
    }
    function beforeBudget(i){
      if(budgets.has(i))return budgets.get(i);
      const lamp=outdoor.firstIngress.perLamp[i],M=lamp.firstScatter.coupledCommon;
      const limits=sides.map(s=>axes.map(c=>({peak:Math.min(M[c],times(s.color[c],average(s.lamps[i].t.p[c],M[c])))})));
      const energy=lamp.ceiling.map(e=>div(I(e),pi)[1]);
      const air=axes.map(c=>{
        const ratio=medium.absorption[c]>0?div(I(medium.scattering[c]),I(medium.absorption[c]))[1]:Infinity;
        const full=lastCollisionMean(times(times(.25,energy[c]),ratio),times(sigma[c][1],M[c]));
        return {full,cap:times(directFlight.matte[c],M[c])};
      });
      const budget={limits,energy,air};budgets.set(i,budget);return budget;
    }
    const surfaces = new Map(),
      paneDonors = [];
    const fullPeak =
      pane &&
      axes.map((c) => lamps.reduce((v, l, i) => sum(v, times(weights[i][c], exterior?.sources[i].common[c] ?? l.peak[c].previousCommon)), 0));
    const boundBridges = new Map();
    for (const s of sides) {
      if (!bridges.has(s)) bridges.set(s, parallelAirBridge(sides,s,medium,sheets,obstacles,sheetGeometry?.gapLaws));
      if (bridges.get(s)) boundBridges.set(s, bridges.get(s)(weights));
    }
    for (const [sideIndex, s] of sides.entries()) {
      const airBridge = boundBridges.get(s);
      function term(cell, wo, beforeDielectric=false, audit) {
        const physicalUpper=beforeDielectric&&zero(), directUpper=beforeDielectric&&zero(), directLower=beforeDielectric&&zero();
        const outgoing = s.law?.direction(wo);
        const general = s.law ? s.law.ratio(s.unit, outgoing) : one;

        const lower = zero(),
          upper = zero(),
          donated = zero();
        let last, hazard, opening, glazed, paneBounce;
        const returned = zero(), external = zero();
        const cone=zero(), sameSide=zero(), ordered = [],
          later = zero();
        for (const [
          i,
          { t, peak, entry, volume, fullAir, limits, scatter, image, gaps },
        ] of s.lamps.entries()) {
          if (!weights[i].some(Boolean)) continue;
          if (t.d?.sealed?.contains(cell)) continue;
          const f = t.fields.map((d) => d.preparedRange(cell, one));
          last ??= s.last(cell);
          const localImage = image(cell);
          const escape = gaps.map((g) => g.at(cell, wo, peak)).filter(Boolean);
          const coupledEscape =
            pane && escape.length
              ? gaps
                  .map((g) =>
                    g.at(
                      cell,
                      wo,
                      peak.map((p,c) => ({
                        matte: exterior?.sources[i].common[c] ?? p.previousCommon,
                        air: exterior?.sources[i].common[c] ?? p.previousCommon,
                      })),
                    ),
                  )
                  .filter(Boolean)
              : [];
          const collective = t.collective?.at(t, cell);
          const repeated = t.donatedReturn?.(cell);
          const settled = collective && repeated ? collective.map((v,c)=>Math.max(v,repeated[c])) : collective ?? repeated ?? zero();
          const weight = s.law ? s.law.ratio(s.unit, outgoing, directionsBetween(cell, t.sourceBox)) : one;
          const firstDonation = t.firstDonation(cell);
          const reach = reachByEmitter.get(i);
          const reached = reach?.material(s,cell);
          const once=zero(), more=zero(), local=zero(), again=zero(), leftAgain=zero();
          const selfGas = excursions.lower(s, i, cell, undefined, again, local);
          const tangent = zero();
          const left = excursions.departure(s, i, cell, leftAgain, undefined, tangent);
          const returnedGas = !s.law && reach?.renewedAir().incident(s.id,s.side,cell);
          const joinedAir = airAt(t,cell,once,more), departed = departedAt(t,cell), following = landingAirLower(t,cell);
          for (const c of axes) {
            const rho = s.color[c],
              power = weights[i][c];
            if (!rho || !power) continue;
            // The old same-side arrival has no intervening matte. Only
            // the second and subsequent self visits may add to it. The
            // same distinction applies after a final clear departure.
            const self = Math.max(selfGas[c], sum(Math.max(once[c],local[c]),sum(more[c],again[c],0),0));
            sameSide[c] = sum(sameSide[c], times(power, self, 0), 0);
            const before = Math.max(left[c], sum(Math.max(departed[c], reached?.before[c] ?? 0), leftAgain[c], 0));
            const after = Math.max(following[c], reached?.after[c] ?? 0);
            const redistributed = sum(sum(before, after, 0), reached?.additional[c] ?? 0, 0);
            const renewed = returnedGas ? times(div(I(rho), pi)[0], returnedGas[c], 0) : 0;
            const gas = sum(Math.max(joinedAir[c], reached?.air[c] ?? 0, tangent[c]), Math.max(renewed, redistributed), 0);
            cone[c] = sum(cone[c], times(power, gas, 0), 0);
            const incoming = Math.max(firstDonation[c],reached?.first[c]??0);
            const late = Math.max(settled[c],reached?.later[c]??0);
            const coating = s.coating[c];
            const scale = s.law ? (coating ? div(I(rho), I(coating)) : I(0)) : one;
            const lowOther = s.law ? times(scale[0], general[0], 0) : 1;
            later[c] = sum(later[c], times(power, times(lowOther, late, 0), 0), 0);
            const lowDirect = f.reduce((v, row) => sum(v, row[0][c], 0), 0);
            const low = sum(
              times(s.law ? times(scale[0], weight[0], 0) : 1, lowDirect, 0),
              times(lowOther, sum(incoming, late, 0), 0),
              0,
            );
            lower[c] = sum(lower[c], times(power, low, 0), 0);
            donated[c] = sum(donated[c], times(power, times(lowOther, incoming, 0), 0), 0);
            const d = f.reduce((v, row) => sum(v, row[1][c]), 0);
            const q =
              t.full && coating
                ? Math.min(
                    t.p[c],
                    sum(times(weight[1], div(I(d), I(coating))[1]), times(general[1], localImage[c])),
                  )
                : t.p[c];
            const { matte, air } = peak[c];
            const delta = Math.max(0, sub(I(air), I(matte))[1]);
            ordered[c] ??= orderedWallMeasures(last.rows, sides, c);
            const diffuseAndAir = sharedLastEvents(entry[c], ordered[c], limits, c, fullAir[c], volume[c]);
            const reflected = times(times(last.mirror, silver[c]), Math.max(matte, air));
            const energy = times(rho, sum(q, times(general[1], sum(diffuseAndAir, reflected))));
            let high = Math.min(
              ...escape.map((g) => g[c]),
              energy,
              matte,
              times(rho, Math.min(1, sum(average(q, matte), times(scatter[c], delta)))),
            );
            const interiorHigh = high;
            if(beforeDielectric){
              // Separate the supply at the first interior pane reflection and
              // at the first exterior diffuser reached by the backward field.
              // Until either event, the internal room comparison applies.
              const source=outdoor.firstIngress.perLamp[i].firstScatter;
              hazard??=pane.hazard(sideIndex,cell,general[1]);
              opening??=firstPane.hazard(sideIndex,cell,general[1]);
              const primary = t.full ? Math.min(times(rho,t.p[c]),times(times(scale[1],weight[1]),d)):times(rho,t.p[c]);
              const primaryLow=times(s.law?times(scale[0],weight[0],0):1,lowDirect,0);
              directLower[c]=sum(directLower[c],times(power,primaryLow,0),0);
              directUpper[c]=sum(directUpper[c],times(power,primary));
              const imageGain=Math.min(localImage[c],t.mirrorPupil);
              const extra=times(hazard[c],peak[c].previousCommon);
              const ext=times(opening[c],source.exteriorPeak[c]);
              const baseLater=Math.min(high,times(rho,times(general[1],sum(imageGain,sum(diffuseAndAir,reflected)))));
              const common=source.coupledCommon[c];
              const mirrored=Math.min(1,times(general[1],imageGain));
              glazed??=finitePupilMeasure(sheets[pane.id],cell,s.unit);
              paneBounce??=pane.law.pupil(sheets[pane.id],cell,s.unit);
              const budget=beforeBudget(i);
              const scattered=sharedLastEvents(budget.energy[c],ordered[c],budget.limits,c,budget.air[c].full,budget.air[c].cap);
              const relay=sum(times(times(last.mirror,silver[c]),common),times(paneBounce,common));
              const roomDrive=sum(scattered,sum(relay,times(glazed,source.exteriorPeak[c])));
              const lastEvent=times(rho,times(general[1],sum(imageGain,roomDrive)));
              const laterBound=Math.min(lastEvent,times(rho,average(mirrored,common)),sum(ext,sum(baseLater,extra)));
              physicalUpper[c]=sum(physicalUpper[c],times(power,laterBound));
            }
            if (pane) {
              hazard ??= pane.hazard(sideIndex, cell, general[1]);
              // The old first aperture and external emission are exactly
              // the same until a reflection from the inside of the pane.
              const totalPeak = peak[c].previousCommon;
              const extra = times(hazard[c], totalPeak);
              const gapBound = coupledEscape.length
                ? Math.min(...coupledEscape.map((row) => row[c]))
                : Infinity;
              high = Math.min(totalPeak, gapBound, sum(high, extra), times(rho, average(q, totalPeak)));
              returned[c] = sum(
                returned[c],
                times(power, Math.min(extra, Math.max(0, sub(I(high), I(low))[1]))),
              );
            }
            if (exterior) {
              opening ??= firstPane.hazard(sideIndex,cell,general[1]);
              const source=exterior.sources[i], M=source.common[c];
              const added=times(opening[c],source.exterior[c]);
              high=Math.min(M,sum(high,added),times(rho,average(q,M)),
                ...coupledEscape.map((row)=>row[c]));
              const part=times(power,Math.min(added,Math.max(0,sub(I(high),I(low))[1])));
              external[c]=sum(external[c],part);
              returned[c]=sum(returned[c],part);
            }
            upper[c] = sum(upper[c], times(power, high));
            if (audit) audit.push({
              cone:times(power,reached?.air[c]??0,0), joinedAir:times(power,joinedAir[c],0), departed:times(power,departed[c],0), followingMatte:times(power,following[c],0),
              tangent: times(power,tangent[c],0), selfGas: times(power, selfGas[c], 0), localGas: times(power,local[c],0), priorSelf: times(power,once[c],0), selfRepeat:times(power,again[c],0), selfDeparture:times(power,left[c],0),
              priorDonations: [firstDonation[c],settled[c]],
              jointDonations: [reached?.first[c]??0,reached?.later[c]??0],
              emitter: ids[i],
              channel: c, lower: times(power, low, 0), upper: times(power, high),
              directAndMirror: times(power, times(rho, q)),
              lastMatteAndAir: times(power, times(rho, times(general[1], diffuseAndAir))),
              lastMirror: times(power, times(rho, times(general[1], reflected))),
              entryBudget: times(power, entry[c]), energyUpper: times(power, energy),
              mattePeak: times(power, matte), airPeak: times(power, air),
              interiorUpper: times(power, interiorHigh),
              directPrepared: t.full, sourceMeasure: q,
            });
          }
        }
        // Starting at the first lit matte, the orders gas, gas then
        // matte, and matte then gas are disjoint. The last class can
        // repeat gas returns to that second matte. The parallel gap
        // comparison can include these histories, so take the maximum.
        const matteLater=audit&&later.slice();
        if (airBridge||cone.some(Boolean)||sameSide.some(Boolean)) {
          const other=airBridge?.settled(cell)??zero();
          // Parallel gaps always start at a different physical side.
          const scattered=cone.map((x,c)=>sum(sameSide[c],Math.max(x,other[c]),0));
          for (const c of axes) {
            later[c] = sum(later[c], scattered[c], 0);
            lower[c] = sum(lower[c], scattered[c], 0);
          }
        }
        const outward=outdoor && upper.some(Boolean)?outdoor.window.collect(cell,s.unit,s.id):zero();
        const exteriorDirect=outward.map((v,c)=>upper[c]?times(v,times(s.color[c],general[0],0),0):0);
        if(outdoor)for(const c of axes)lower[c]=sum(lower[c],exteriorDirect[c],0);
        if(beforeDielectric){
          for (const footprint of facing().get(s) ?? []) {
            const stop = footprint.at(cell);
            if (!stop) continue;
            const cap = hiddenMatteUpper(s, stop, weights, outdoor.firstIngress, sigma);
            for (const c of axes) physicalUpper[c] = Math.min(physicalUpper[c], cap[c]);
          }
          const lo=donated.map((v,c)=>sum(v,sum(later[c],exteriorDirect[c],0),0));
          return {direct:[directLower,directUpper],later:[lo,physicalUpper],
            bounds:[directLower.map((v,c)=>sum(v,lo[c],0)),directUpper.map((v,c)=>sum(v,physicalUpper[c]))]};
        }
        return { bounds: [lower, upper], donated, later, ...(audit&&{matteLater}), ...(pane && { paneReturned: returned }), ...(exterior && {exteriorReturned:external,exteriorDirect}) };
      }
      function readUV(u, v, wo,before=false,audit) {
        if (
          ![u, v].every(sheetCoordinate) ||
          wo?.length !== 3 ||
          !wo.every(sheetScalar)
        )
          return;
        const { chart, geom } = s;
        const p = axes.map((j) =>
          addQ(chart.center[j], addQ(mulQ(exact(u), chart.axisU[j]), mulQ(exact(v), chart.axisV[j]))),
        );
        if (!s.within && p.some((q, j) => cmp(q, shell[j][0]) < 0n || cmp(q, shell[j][1]) > 0n)) return;
        if (BigInt(s.side) * dotQ(wo.map(exact), geom.normal).n <= 0n)
          return before?{direct:[zero(),zero()],later:[zero(),zero()],bounds:[zero(),zero()]}:{ bounds: [zero(), zero()], donated: zero(), later: zero() };
        return term(p.map(I), wo,before,audit);
      }
      if (pane?.donors.includes(s)) {
        paneDonors.push({
          bounds: [zero(), fullPeak],
          preparedRange: (cell) =>
            term(
              cell,
              s.unit.map((r) => r[0]),
            ).bounds,
        });
      }
      const complete=outdoor?.firstIngress?.perLamp.every(p=>p.firstScatter?.exteriorPeak);
      if(complete)physicalBoundaries.set(s,(cell,wo)=>term(cell,wo,true));
      if (outdoor?.firstIngress && s.within && !s.law) {
        matteRanges.set(s, {
          meanUpper(area) { return settledMeasure()?.mean(area,s.color,s.id); },
          preparedRange(cell) {
            const measure = settledMeasure();
            if (!measure) return;
            const prior = term(cell, s.unit.map(q => q[0])).bounds;
            const after = measure.limitCovered(s.id, s.unit,
              measure.read(cell, s.unit, s.id).map((v,c) => times(s.color[c],v)));
            const ceiling = measure.materialCeiling(s.color);
            const upper = ceiling.map((v,c) => Math.min(v, sum(prior[1][c], after[c])));
            return [prior[0], measure.openings?.wall(s.id, s.side, cell, upper) ?? upper];
          },
        });
      }
      surfaces.set(s.id + ',' + s.side, {
        id: s.id,
        side: s.side,
        kind: s.law ? 'glossy' : 'diffuse',
        scatteredDonation: airBridge,
        gaps: s.gaps.map((g) => ({ other: g.other, height: g.h })),
        readUV,
        ...(s.within &&
          outdoor?.firstIngress && {
            settledCeiling() {
              return settledMeasure()?.materialCeiling(s.color);
            },
            limitOpenings(cell, upper) {
              return settledMeasure()?.openings?.wall(s.id, s.side, cell, upper) ?? upper;
            },
            afterDielectric(cell, wo, work) {
              const measure = settledMeasure();
              if (!measure) return;
              const outgoing = s.law?.direction(wo);
              const scale = s.law?.ratio(s.unit, outgoing)[1] ?? 1;
              // Normalize the glossy law once. Each last physical owner
              // can pay its own direction ceiling in the shared power proof.
              const angular = s.law && (box => Math.min(1, div(
                I(s.law.ratio(s.unit,outgoing,directionsBetween(cell,box))[1]), I(scale))[1]));
              const value = measure
                .read(cell, s.unit, s.id, work, undefined, angular)
                .map((v, c) => times(s.color[c], Math.min(measure.peak[c], times(scale, v))));
              return measure.limitCovered(s.id,s.unit,value);
            },
            ...(!s.law && {
              prepareTaggedRegion(u,v) {
                const aperture=sheetAperture(s,u,v);
                const measure=aperture && settledMeasure();
                if(!measure)return;
                const field=measure.prepareTagged(aperture.box,s.unit,s.id);
                function upper(cell,work){
                  const value=field.read(cell,work);
                  if(value)return measure.limitCovered(s.id,s.unit,value.map((x,c)=>times(s.color[c],x)));
                }
                const domain=s.lamps[0]?.t.d;
                const departure=domain && field.departure(aperture,domain,s.color,upper(aperture.box));
                return {pencils:field.pencils,upper,deficit:departure?.deficit,onto(id,side){
                  const next=sides.find(t=>t.id===id && t.side===side);
                  if(next?.within && !next.law)return departure?.onto(next.lamps[0]?.t.d,next.color);
                }};
              },
              prepareSheetTransfer(id, side, sourceRange, receiverRange) {
                return prepareTransfer(s, id, side, sourceRange, receiverRange, false);
              },
              prepareSheetFlight(id, side, sourceRange, receiverRange) {
                return prepareTransfer(s, id, side, sourceRange, receiverRange, true);
              },
              meanUpper(u, v) {
                const aperture = sheetAperture(s, u, v);
                return aperture && settledMeasure()?.mean(aperture.minimumArea, s.color, s.id);
              },
              fromSettledSheets(u, v, owners) {
                const aperture = sheetAperture(s, u, v),
                  measure = settledMeasure();
                if (!aperture || !measure) return;
                const result = settledDiffuseCollection(
                  s,
                  aperture,
                  sides,
                  owners,
                  measure,
                  weights,
                  outdoor.firstIngress,
                  boundBridges,
                  obstacles,
                  reachByEmitter,
                  excursions,
                  crossing,
                  nextLanding,
                );
                const admitted = new Set(result.rows.map((r) => r.id + ',' + r.side));
                result.onto = (id, side) => compareCrossing(
                  onwardCollection(s, aperture.inner, admitted, weights, id, side),
                  result.crossingOnto(id, side),
                );
                return result;
              },
            }),
          }),
        prepareFiniteSphereSource(emitter, u, v, extent = 1) {
          const aperture = sheetAperture(s, u, v);
          if (
            !aperture ||
            s.law ||
            !s.within ||
            !ids.includes(emitter) ||
            !(Number.isFinite(extent) && extent > 0 && extent <= 1)
          )
            return;
          const address = [s.id, s.side, emitter].join(','),
            signature = JSON.stringify([u, v, extent]);
          let resident = sphereRegions.get(address);
          const reused = resident?.signature === signature;
          if (!reused) {
            resident = { signature, rows: [] };
            const rows = resident.rows;
            for (const [body, o] of obstacles.entries())
              if (o.sphere)
                for (const [pane, r] of room.rectangles.entries())
                  if (r.material?.kind === 'thinGlass')
                    for (const through of [false, true])
                      rows.push({
                        body,
                        pane,
                        through,
                        ...finiteSphereSource({
                          room,
                          sheets,
                          obstacles: flightObstacles,
                          receiver: s.id,
                          normal: s.unit,
                          color: s.color,
                          emitter,
                          body,
                          pane,
                          cell: aperture.box,
                          through,
                          extent,
                        }),
                      });
            sphereRegions.set(address, resident);
          }
          const rows = resident.rows.map(({ at, upper, onward, ...data }) => ({
            ...structuredClone(data),
            at,
            upper,
            reused,
          }));
          // Only an inscribed world rectangle is a valid onward donor.
          // Require distinct axial UV directions and round inward from
          // the authored chart. The outer aperture above is for proof only.
          const d = s.lamps[ids.indexOf(emitter)].t.d,
            chart = s.geom.chart;
          const amplitude = weights[ids.indexOf(emitter)];
          const axial =
            d?.axis !== undefined &&
            [chart.axisU, chart.axisV].every((a) => a.filter((x) => x.n).length === 1);
          const box =
            axial &&
            axes.map((j) => {
              if (j === d.axis) return d.box[j];
              const a = chart.axisU[j].n ? chart.axisU : chart.axisV;
              const ends = (a === chart.axisU ? u : v).map((x) =>
                I(addQ(chart.center[j], mulQ(exact(x), a[j]))),
              );
              if (a[j].n < 0n) ends.reverse();
              return [ends[0][1], ends[1][0]];
            });
          for (const row of rows)
            if (row.bounds) {
              const power = row.bounds.map((q, c) => times(q[0], amplitude[c], 0));
              const domain = [u.slice(), v.slice()];
              const upper = row.upper;
              delete row.upper;
              const at = row.at;
              delete row.at;
              const origin = chart.center.map(I),
                U = chart.axisU.map(I),
                V = chart.axisV.map(I);
              row.lowerUV = (x, y) => {
                if (![x, y].every((t, j) => Number.isFinite(t) && t >= domain[j][0] && t <= domain[j][1]))
                  return;
                if (!at) return power.slice();
                const p = axes.map((j) => add(origin[j], add(mul(I(x), U[j]), mul(I(y), V[j]))));
                return at(p).map((q, c) => Math.max(power[c], times(q, amplitude[c], 0)));
              };
              row.boundsUV = (x, y) => {
                const lo = row.lowerUV(x, y);
                if (!lo) return;
                const point = axes.map((j) => add(origin[j], add(mul(I(x), U[j]), mul(I(y), V[j]))));
                return [lo, upper(point).map((q, c) => times(q, amplitude[c]))];
              };
              if (box && box.every(([l, h], j) => j === d.axis || l < h)) {
                const unit = resident.rows[rows.indexOf(row)];
                if (!unit.onward) {
                  const floor = unit.bounds.map((q) => q[0]);
                  const options = floor.some(Boolean) ? [uniformSphereLanding(box, floor)] : [];
                  for (const plane of unit.planes ?? [])
                    options.push(shadowLanding(box, plane, unit.fullLower));
                  unit.onward = { field: spatialSupply(s, [options, []], nextLanding, sigma) };
                }
                const wrap = (f, reused = false) =>
                  f && {
                    count: f.count,
                    work: { ...f.work, reused },
                    lower: (cell) => f.lower(cell)?.first.map((q, c) => times(q, amplitude[c], 0)),
                    onto: (id, side, ranges) => wrap(f.onto(id, side, ranges)),
                  };
                row.onto = (id, side, ranges) => {
                  const state = unit.onward;
                  // Reuse only unrestricted transfers with matching physical
                  // owners. Explicit restrictions always pass normal validation.
                  if (ranges !== undefined) return wrap(state.field.onto(id, side, ranges));
                  if (state.last && state.last.id === id && state.last.side === side)
                    return wrap(state.last.field, true);
                  const field = state.field.onto(id, side);
                  state.last = { id, side, field };
                  return wrap(field);
                };
              }
            }
          return rows;
        },
        explainUV(u, v, wo) {
          const terms = [],
            value = readUV(u, v, wo, false, terms);
          return value && { value, terms };
        },
        // Unit-emitter tagged first donation, also available to downstream
        // material checks without evaluating the other histories in term().
        // Each entry restricts to a real clear prism. Overlapping entries
        // compete. Weight integrates the returned radiance against the
        // product of the two positive transverse Dirichlet sines.
        confinedReturns(emitter) {
          const i = ids.indexOf(emitter);
          const bind = v => i<0 ? zero() : v?.map((x,c)=>times(weights[i][c],x,0));
          return {
            work: {...excursions.work},
            lower: (cell,counts) => i<0 ? zero() : bind(excursions.lower(s,i,cell,counts)),
            local: (cell,counts) => {
              const value=zero();
              excursions.lower(s,i,cell,counts,undefined,value);
              return bind(value);
            },
            tangent: (cell,counts) => bind(excursions.tangent(s,i,cell,counts)),
            hemisphere: (cell,counts) => bind(excursions.hemisphere(s,i,cell,counts)),
            departure: (cell,counts) => bind(excursions.departure(s,i,cell,zero(),counts)),
            regions: excursions.rows(s).filter(r=>r.i===i).map(r=>({
              box:r.box.map(x=>x.slice()), height:r.H, weight:bind(r.weight),
              drive:bind(r.drive.map(x=>Math.max(0,x[0]))),
              onto(id,side,cell) {
                const dest=sides.find(d=>d.id===id&&d.side===side&&!d.law);
                return dest && bind(excursions.onto(r,id,side,cell,dest.color));
              }
            }))
          };
        },
        illuminatedStrips(emitter, options) {
          const i = ids.indexOf(emitter);
          if (i < 0 || s.law || s.lamps[i].t.fields.length !== 1) return;
          const reach = options?.returns && reachByEmitter.get(i);
          const strips = s.lamps[i].t.lit.map(({ box, unit }) => {
            const strip = {
              box: box.map((r) => r.slice()),
              lower: unit.map((v, c) => times(v, weights[i][c], 0)),
            };
            // Each history has already visited another matte or gas.
            // Keep its emitter tag when different lamps overlap here.
            const prior = reach && reach.material(s, box);
            if (prior) strip.returned = axes.map((c) => times(weights[i][c],
              sum(sum(prior.first[c], prior.later[c], 0), prior.air[c], 0), 0));
            return strip;
          });
          return { lamp: structuredClone(sheets[emitter].chart), strips };
        },
        sheetDonation(emitter, donor, side) {
          const i = ids.indexOf(emitter);
          return s.lamps[i]?.t.sheetDonors.find((d) => d.id === donor && d.side === side)?.op;
        },
        // Lower source density per unit length and unit emitter after
        // this particular donation and one further gas collision.
        // One disjoint ordered history per request. Subsequent
        // apertures use the same radial field, with no new gas moments.
        landingAirSupply(emitter, donor, donorSide, landing, landingSide) {
          const law = s.lamps[ids.indexOf(emitter)]?.t.gasReturns.find(
            (q) =>
              q.donor === donor &&
              q.donorSide === donorSide &&
              q.landing === landing &&
              q.landingSide === landingSide,
          )?.spatial;
          const wrap = (f) =>
            f && {
              count: f.count,
              work: f.work,
              lower: (cell, counts) => f.lower(cell, counts)?.first,
              onto: (id, side, ranges) => wrap(f.onto(id, side, ranges)),
            };
          return law && wrap(spatialSupply(s, [[law], []], nextLanding, sigma));
        },
        landingAirInputs(emitter) {
          return s.lamps[ids.indexOf(emitter)]?.t.gasReturns.map(
            ({ donor, donorSide, landing, landingSide, stop }) => ({
              donor,
              donorSide,
              landing,
              landingSide,
              stop: stop.map((q) => q.slice()),
            }),
          );
        },
        prepareLandingAir(emitter, donor, side, stop, domain, work = {}) {
          const i = ids.indexOf(emitter),
            t = s.lamps[i]?.t;
          const op = t?.sheetDonors.find((d) => d.id === donor && d.side === side)?.op;
          if (!op?.profile?.landing || !t.d || s.law) return;
          const wrap = (field) =>
            field && {
              ...field,
              settled: field.settled.slice(),
              initial: field.initial.slice(),
              box: field.box.map((q) => q.slice()),
              domain: field.domain.map((q) => q.slice()),
              onto(id, sign, range) {
                const next = sides.find((q) => q.id === id && q.side === sign && !q.law);
                const d = next?.lamps[i]?.t.d;
                return (
                  d &&
                  field.onto(d, next.color, range ?? d.innerBox.map((x, j) => (j === d.axis ? d.box[j] : x)))
                );
              },
            };
          if (stop === undefined && domain === undefined) return wrap(t.landingAir.get(donor + ',' + side));
          if (
            !Array.isArray(stop) ||
            stop.length !== 3 ||
            !stop.every(
              (q, j) =>
                Array.isArray(q) &&
                q.length === 2 &&
                q.every(Number.isFinite) &&
                q[0] <= q[1] &&
                q[0] >= t.d.box[j][0] &&
                q[1] <= t.d.box[j][1] &&
                (j !== t.d.axis || (q[0] === t.d.box[j][0] && q[1] === t.d.box[j][1])),
            )
          )
            return;
          const law = op.profile.landing(stop, work);
          const key = [s.id, s.side, donor, side, emitter].join(',');
          const slot = landingVolumes.get(key) ?? {};
          const field = landingAirAngle(law, t.d, domain, medium, flightObstacles, slot, s.color);
          if (slot.shape) landingVolumes.set(key, slot);
          return wrap(field);
        },
        departureExpressions(emitter) {
          const t = s.lamps[ids.indexOf(emitter)]?.t;
          return (t?.departures ?? []).map(({ from, source, law }) =>
            structuredClone({ id: from.id, side: from.side, source, law }),
          );
        },
        scatteredDeparture(emitter, donor, side) {
          const t = s.lamps[ids.indexOf(emitter)]?.t;
          const law = t?.departures?.find((r) => r.from.id === donor && r.from.side === side)?.law;
          // The two air collision classes have already been summed.
          // Keep the combined field distinct from single-collision reports.
          const wrap = (field) =>
            field && {
              lower(cell, counts) {
                return field.lower(cell, counts)?.first;
              },
              onto(id, sign, ranges) {
                return wrap(field.onto(id, sign, ranges));
              },
              count: field.count,
              work: field.work,
            };
          return law && wrap(spatialSupply(s, [[law], []], nextLanding, sigma));
        },
        airDonors(emitter, { expressions = false, withSupport = false } = {}) {
          const t = s.lamps[ids.indexOf(emitter)]?.t;
          return t?.airLandings.map(({ source, groups }) => ({
            id: source.id,
            side: source.side,
            ...(expressions && {
              groups: groups.map((group) => group.map((law) => law.expression(withSupport))),
            }),
          }));
        },
        spatialDonation(emitter, donor, side, { commonOnly = false } = {}) {
          const i = ids.indexOf(emitter),
            source = sides.find((d) => d.id === donor && d.side === side);
          if (!source) return;
          const profiles = reachByEmitter.get(i)?.firstProfiles(s, source) ?? [[], [], [], []];
          const sheet = s.lamps[i]?.t.sheetDonors.find((d) => d.id === donor && d.side === side)?.op.profile;
          if (sheet && !commonOnly) profiles[0] = [...profiles[0], sheet];
          const added = s.lamps[i]?.t.airLandings.find((q) => q.source === source);
          if (added) for (const [j, group] of added.groups.entries()) profiles[j + 2].push(...group);
          if (!profiles.some((p) => p.length)) return;
          return spatialSupply(s, profiles, nextLanding, sigma);
        },
        // The straight comparison can be empty while scattered light
        // reaches the same stop. Include the donor's full upper footprint
        // (including partial illumination) independently of that comparison.
        prepareAirDonation(emitter, donor, side, ranges) {
          const i = ids.indexOf(emitter);
          const op = s.lamps[i]?.t.sheetDonors.find((d) => d.id === donor && d.side === side)?.op;
          const launch = s.lamps[i]?.t.airSources.find(
            (l) => l.source.id === donor && l.source.side === side,
          );
          const source = launch?.source;
          if (!source || source.law || s.law || !s.within) return;
          const a = source.lamps[i].t.d,
            b = s.lamps[i].t.d;
          if (a?.axis === undefined || b?.axis === undefined) return;
          const drive = launch.upper ?? skyDrive(a);
          if (!drive?.length) return;
          // Even opposed sides lacking straight exchange can receive
          // scattered light outside the gap. Use the unrestricted radial
          // comparison there, with the actual endpoint orientations.
          const g = op?.geometry ?? {
            a: a.axis,
            b: b.axis,
            donorSign: a.sign,
            sign: b.sign,
            plane: a.box[a.axis],
            uv: axes.filter((j) => j !== a.axis),
            height: (cell) => mul(I(a.sign), sub(cell[a.axis], a.box[a.axis])),
          };
          const box = apertureBox(b, ranges);
          if (!box) return;
          const area = ranges.reduce((v, [l, h]) => mul(v, sub(I(h), I(l))), I(1));
          const upper = slabScattering(g, drive, box, area, s.color, medium, sigma, insideAir);
          if (!upper) return;
          return {
            prepareLower() {
              const lower = launch.lower ?? drive;
              if (!lower?.length) return;
              const result = airLanding(source, s, i, lower, box);
              const meanLower = result.groups.map((group) => {
                const best = [0, 0, 0];
                for (const law of group) {
                  const mass = law.mean(law.box);
                  for (const c of axes) best[c] = Math.max(best[c], div(I(mass[c]), area)[0]);
                }
                return best;
              });
              const field = spatialSupply(s, [[], [], ...result.groups], nextLanding, sigma);
              return { field, meanLower, witness: result.witness, work: result.work };
            },
            terms: drive.length,
            endpoints: upper.endpoints,
            channels: upper.channels,
            onto(id, sign) {
              const next = sides.find((d) => d.id === id && d.side === sign);
              const flight = jointGeometry(s, next);
              return flight && upper.onto(flight.g, next.color);
            },
          };
        },
        prepareJointDonation(emitter, donor, side) {
          const i = ids.indexOf(emitter);
          const op = s.lamps[i]?.t.sheetDonors.find((d) => d.id === donor && d.side === side)?.op;
          const lower = op?.operands?.foot.lower;
          if (!lower?.length) return;
          if (!jointDrives.has(lower)) jointDrives.set(lower, jointSheetDrive(lower));
          const source = sides.find((d) => d.id === donor && d.side === side);
          return jointArrival(emitter, source, s, jointDrives.get(lower), op.geometry);
        },
        ...(complete && { beforeDielectric: (u, v, wo) => readUV(u, v, wo, true) }),
      });
    }
    const directional = pane?.pullback?.(paneDonors);
    function readPane(u, v, wo, work) {
      if (
        ![u, v].every((x) => Number.isFinite(x) && Math.abs(x) <= 1) ||
        wo?.length !== 3 ||
        !wo.every(Number.isFinite) ||
        !wo.some(Boolean)
      )
        return;
      const coord = wo[pane.axis] * pane.inward;
      if (coord <= 0) return [zero(), zero()];
      const length = sqrt(wo.reduce((r, x) => add(r, mul(I(x), I(x))), I(0)));
      const cosine = length[0] > 0 ? div(I(coord), length) : [0, 1];
      const R = pane.law.range([Math.max(0, cosine[0]), Math.min(1, cosine[1])]);
      const lower = directional?.readUV(u, v, wo, work)?.[0] ?? zero();
      return [lower.map((x) => times(x, R[0], 0)), fullPeak.map((x) => times(x, R[1]))];
    }
    return {
      flight,
      surfaces: [...surfaces.values()],
      surface: (id, side) => surfaces.get(id + ',' + side),
      airRedistributionWork: airWork,
      unitMatteReach(emitter) {
        const i = ids.indexOf(emitter);
        if (i < 0) return;
        return reachByEmitter.get(i);
      },
      lamps: lamps.map(({ power, ...l }) => ({ ...l })),
      paneReflection: pane && {
        axis: pane.axis,
        inward: pane.inward,
        law: pane.law,
        moment: pane.moment,
        peaks: pane.peaks,
        aperture: apertureIds[0],
        donors: pane.donors.map((s) => ({ id: s.id, side: s.side })),
        readUV: readPane,
      },
      exteriorMattes: outdoor,
      ...(outdoor?.firstIngress && {
        settledAbsorption: settledMeasure,
        spatialAbsorption() {
          const measure = settledMeasure();
          if (!measure) return;
          return (landingLosses ??= reserveLandings(sides, reachByEmitter)).bind(weights, measure.energy);
        },
        matteAirChords() {
          const bound = (airChords ??= matteAirChords(sides, obstacles, medium))(weights);
          return {
            ...bound,
            withReturns(p, v, length) {
              const { first, later } = bound.withReturns(p, v, length);
              // The original chord starts at one directly lit matte then stays
              // in gas. Renewal visits at least two mattes before entering gas.
              const renewed = zero();
              for (const [i, reach] of reachByEmitter) {
                if (!weights[i].some(Boolean)) continue;
                const value = reach.renewedAir().chord(p, v, length);
                for (const c of axes)
                  if (value[c] && weights[i][c])
                    renewed[c] = sum(renewed[c], times(weights[i][c], value[c], 0), 0);
              }
              for (const c of axes) if (renewed[c]) later[c] = sum(later[c], renewed[c], 0);
              return { first, later, renewed };
            },
          };
        },
      }),
      withExteriorMattes() {
        if (exteriorField) return exteriorField;
        if (!pane) return;
        const gate = sheets[pane.id];
        const near = addQ(
          exact(medium.center[pane.axis]),
          mulQ(exact(-pane.inward), exact(medium.half[pane.axis])),
        );
        if (BigInt(pane.inward) * subQ(near, gate.chart.center[pane.axis]).n < 0n) return;
        exteriorRoom ??= exteriorRoundedSupply(
          room,
          pane,
          sheets,
          lamps,
          obstacles,
          shell,
          sigma,
          air.sourceShutter,
          landingOwner,
        );
        if (!exteriorRoom) return;
        // Reaching any exterior material requires a first encounter with
        // this aperture, even when many interior reflections intervene.
        const terminal = {
          moment: [1, 1],
          ceiling: () => 1,
          pupil: (g, cell, n) => finitePupilMeasure(g, cell, n),
        };
        firstPane ??= preparePaneFeedback(
          gate,
          mirror,
          virtualGate,
          terminal,
          sides,
          Sbox,
          orientations,
          alpha,
          wVolume,
          silver,
        );
        return (exteriorField = firstPane && bind(weights, pane, exteriorRoom));
      },
      withPaneReflection() {
        if (paneField) return paneField;
        if (apertureIds.length !== 1 || rr.filter((r) => r.material?.kind === 'thinGlass').length !== 1)
          return;
        const id = apertureIds[0],
          law = reflectedPane?.law ?? plateReflector(rr[id].material.ior);
        if (!law) return;
        reflectedPane ??= preparePaneFeedback(
          sheets[id],
          mirror,
          virtualGate,
          law,
          sides,
          Sbox,
          orientations,
          alpha,
          wVolume,
          silver,
        );
        if (!reflectedPane) return;
        if (!reflectedPane.donors) {
          // Pull back the actual prepared lower from any matte with a
          // certified directly illuminated area. All other incident supply
          // is covered by the complete interior-material/volume ceiling.
          const gate = sheets[id],
            axis = gate.normal.findIndex((x) => x.n);
          if (gate.normal.filter((x) => x.n).length !== 1) return;
          const inward = !cmp(gate.chart.center[axis], shell[axis][0])
            ? 1
            : !cmp(gate.chart.center[axis], shell[axis][1])
              ? -1
              : 0;
          if (!inward) return;
          const donors = sides.filter(
            (s) => !s.law && s.lamps.some(({ t }) => t.lit.length && t.d?.axis !== undefined),
          );
          const domains = donors.map(
            (s) => s.lamps.find(({ t }) => t.lit.length && t.d?.axis !== undefined).t.d,
          );
          const plane = {
            ...room,
            rectangles: rr.map((r, i) =>
              i === id ? { ...r, material: { kind: 'mirror', reflectance: one } } : r,
            ),
          };
          const pullback = donors.length
            ? matteMirrorField(plane, id, domains, obstacles, () => [])
            : undefined;
          Object.assign(reflectedPane, { id, inward, axis, law, donors, pullback });
        }
        return (paneField = bind(weights, reflectedPane, exterior));
      },
      withPowers(changes) {
        const next = lamps.map(({ id }, i) => (changes.has(id) ? changes.get(id) : weights[i]));
        if (!next.every(rgb)) throw TypeError('Expected finite nonnegative RGB emitter powers');
        return bind(
          next.map((p) => p.slice()),
          pane,
          exterior,
        );
      },
    };
  }
  return bind(lamps.map((l) => l.power));
}
