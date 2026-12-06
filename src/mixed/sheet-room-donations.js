// Unit-emitter first donation. The recipient, source and opening are
// discovered during ordinary material preparation. An edited spectrum
// changes the final weights of the same physical histories.
import { sheetExchangeGeometry, bindSheetDonation } from './sheet-donation.js';
import { parallelSolarFootprint } from './parallel-solar-footprint.js';
import { sharedSkyDepth } from './shared-sky-depth.js';
import { skyDiffuseTransfer } from './sky-diffuse-transfer.js';
import { skySheetFlight } from './sky-sheet-flight.js';
// The shared pupil fixes the physical launch, medium and coating. A
// verified exchange fixes both orientations, extents and competing stops.
const sharedFootprints = new WeakMap(), sharedDonations = new WeakMap();
export function prepareSheetDonations(room, rows, emitter, obstacles, sigma, sheets, cache) {
  const start = performance.now(),
    sources = [];
  const work = {
    footprints: 0,
    footprintTrials: 0,
    retainedFootprintDecisions: 0,
    retainedOperations: 0,
    attempts: 0,
    boxesExamined: 0,
    hullTests: 0,
    built: 0,
    reused: 0,
    bindings: 0,
    sourceMoments: 0,
    regionalSpans: 0,
    anchorMeasures: 0,
    skyDepthTerms: 0,
    skyMoments: 0,
    depthEndpoints: 0,
    depthFallbacks: 0,
    newDepthIntegrals: 0,
    retainedDepthIntegrals: 0,
    repeatedDepthIntegrals: 0,
    poleEvaluations: 0,
    translatedMoments: 0,
    footprintMs: 0,
    bindMs: 0,
  };
  for (const row of rows) {
    if (!row.s.within || row.s.law || row.fields.length !== 1) continue;
    const d = row.d,
      key = [emitter, d.aperture, row.s.id, row.s.side].join(',');
    let footprint;
    if (d.clearSolarDomain) {
      work.footprintTrials++;
      if (cache?.footprints.has(key)) {
        footprint = cache.footprints.get(key);
        work.retainedFootprintDecisions++;
      } else {
        if (d.unitPupil && sharedFootprints.has(d.unitPupil)) {
          footprint = sharedFootprints.get(d.unitPupil);
          work.retainedFootprintDecisions++;
        } else {
          footprint = parallelSolarFootprint(d);
          if (d.unitPupil) sharedFootprints.set(d.unitPupil, footprint);
        }
        cache?.footprints.set(key, footprint);
      }
    }
    if ((footprint?.lower?.length || footprint?.partial?.length || footprint?.penumbrae?.length) && footprint.upper?.length) {
      sources.push({ row, key, footprint });
      work.footprints++;
    } else if (d.skyDonor) sources.push({ row, key, depth: sharedSkyDepth(d.skyDonor, cache, work) });
  }
  work.footprintMs = performance.now() - start;
  const measures = new WeakMap();
  function onto(target) {
    const links = [];
    if (
      !target.s.within ||
      target.s.law ||
      target.d?.axis === undefined ||
      target.d.sealed?.contains(target.d.box)
    )
      return links;
    const begin = performance.now();
    for (const { row, key: sourceKey, footprint, depth } of sources) {
      const key = [row.s.id, row.s.side, target.s.id, target.s.side].join(',');
      const unitKey = [sourceKey, target.s.id, target.s.side].join('/');
      let op;
      if (cache?.operations.has(unitKey)) {
        op = cache.operations.get(unitKey);
        if (op) {
          cache.current.set(key, op.geometry);
          work.retainedOperations++;
        }
      } else {
        const prior = cache?.current.get(key) ?? cache?.previous?.get(key);
        work.attempts++;
        const g = sheetExchangeGeometry(room, row.d, target.d, obstacles, prior, work, sheets);
        if (g) {
          cache?.current.set(key, g);
          const pupil = row.d.unitPupil;
          if (pupil && !sharedDonations.has(pupil)) sharedDonations.set(pupil, new WeakMap());
          const peers = sharedDonations.get(pupil);
          const peer = peers?.get(g);
          if (peer && peer.target === room.rectangles[target.s.id] &&
              peer.color.every((v,c) => v === target.s.color[c])) {
            op = peer.op;
            work.retainedOperations++;
          } else if (footprint) {
            op = bindSheetDonation(g, footprint, sigma, target.s.color, measures);
            if (op) {
              work.sourceMoments += op.work.sourceMoments;
              work.regionalSpans += op.work.region?.spans ?? 0;
              work.anchorMeasures += op.work.region?.anchorMeasures ?? 0;
            }
          } else {
            const sky =
              row.d.skyDonor.x === target.d.axis
                ? skyDiffuseTransfer(row.d, target.d, g.blocks, depth)
                : skySheetFlight(row.d, target.d, g, depth);
            if (sky) {
              op = { ...sky, geometry: g };
              work.skyDepthTerms += sky.depthTerms;
              work.skyMoments += sky.moments;
            }
          }
          if (op && op !== peer?.op) {
            work.bindings++;
            peers?.set(g, {target:room.rectangles[target.s.id], color:target.s.color.slice(), op});
          }
        }
        cache?.operations.set(unitKey, op);
      }
      if (op) links.push({ id: row.s.id, side: row.s.side, op });
    }
    work.bindMs += performance.now() - begin;
    return links;
  }
  // A scattering path may turn between two sides that have no straight
  // exchange. Keep the physical launch independent of that decision.
  const launches = sources.map(({row, footprint}) => ({ source: row.s, lower: footprint?.lower, upper: footprint?.upper }));
  return { onto, work, launches };
}
