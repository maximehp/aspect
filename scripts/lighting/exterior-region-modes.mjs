import {prismSeed,readColumns} from './prism-budget-file.mjs';
import { mediumDriveControls } from './exterior-medium.mjs';
import {
  closedNominalResponse,
  feedbackEnvelope,
  prepareRegionFeedback,
  restoreRegionFeedback,
  regionSourceResponse,
  supportedErrorGain,
  supportedDriveBudgets,
} from './region-feedback.mjs';

// Split a drive into the mean on each completely commissioned physical side
// and its varying remainder. Apply a common projected inverse to the varying remainder. A full
// settlement still requires the other summands from every interior region.
export function completeSideModes(base, commission, archive, fixedRows, saveColumns) {
  const start = performance.now(),
    sides = new Map(),
    saved = new Map(commission.map(([i, r]) => [i, r.source]));
  for (const [i, r] of base.rows.entries())
    if (r.s) {
      const side = 2 * r.s.index + (r.side ?? 0);
      if (!sides.has(side)) sides.set(side, []);
      sides.get(side).push(i);
    }
  const groups = [...sides.values()]
    .map((ids) => ids.filter((i) => !fixedRows?.has(i)))
    .filter((ids) => ids.length && ids.every((i) => saved.get(i)));
  // The large-system path budgets two geometry columns per optional commission.
  if (!groups.length || groups.length > 2) return;
  const envelope = feedbackEnvelope(archive.equations);
  if (!envelope) return;
  let cols;
  try {
    const saved=saveColumns && readColumns(archive);
    cols = groups.map((ids) =>
      restoreRegionFeedback(archive.equations,ids,envelope,saved?.find(c=>c.ids?.[0]===ids[0])) ?? prepareRegionFeedback(archive.equations, ids, envelope, { maxModes: 32, tolerance: 1e-7 }),
    );
  } catch (error) {
    if (error instanceof RangeError) return;
    throw error;
  }
  saveColumns?.(cols);
  const nominalAir = mediumDriveControls(base, archive.nominal),
    owned = new Set(groups.flat());
  const polynomial = cols.reduce((a, b) => (a.dimension >= b.dimension ? a : b)).recurrence;
  let fixedDrive, fixedResponse;
  if (fixedRows?.size) {
    fixedDrive = new Float64Array(archive.nominal.values.length);
    for (const i of fixedRows)
      for (let k = 0; k < 3; k++) fixedDrive[3 * i + k] = -archive.nominal.values[3 * i + k];
    const attempt = { products: 0 }, begin = performance.now();
    const packed = archive.closedGuess && closedNominalResponse(
      archive.equations, archive.nominal.values, fixedRows, 2e-9,
      { guess: archive.closedGuess, envelope, maxProducts: 12, work: attempt },
    );
    if (packed) {
      const { delta, ...stats } = packed;
      fixedResponse = { out: delta, stats: { ...stats, packedSeed: true, sparseProducts: stats.products } };
    } else {
      fixedResponse = regionSourceResponse(
        archive.equations, polynomial, fixedDrive, new Float64Array(fixedDrive.length),
        fixedDrive, envelope, fixedRows,
      );
      if (archive.closedGuess) {
        fixedResponse.stats.seedAttemptProducts = attempt.products;
        fixedResponse.stats.products += attempt.products;
        fixedResponse.stats.sparseMultiplyAdds += attempt.products * 3 * envelope.terms;
        fixedResponse.stats.ms = performance.now() - begin;
      }
    }
  }
  const setup = {
    ms: performance.now() - start,
    envelopePasses: envelope.passes,
    margin: envelope.margin,
    maximumWeight: envelope.w.reduce((m, x) => Math.max(m, x), 0),
    fixedResponse: fixedResponse && {
      ...fixedResponse.stats,
      rows: fixedRows.size,
      bytes: 2 * fixedDrive.byteLength,
    },
    terms: envelope.terms,
    columns: cols.map(({ response, recurrence, ids, ...detail }) => ({ ...detail, ids })),
    retainedBytes: cols.reduce(
      (n, c) =>
        n +
        c.bytes +
        c.recurrence.polynomial.reduce((a, v) => a + v.byteLength, 0) +
        c.recurrence.h.flat().reduce((a, v) => a + v.byteLength, 0),
      (fixedResponse ? 2 * fixedDrive.byteLength : 0) +
        envelope.w.byteLength +
        nominalAir.affine.byteLength +
        nominalAir.sites.byteLength +
        nominalAir.error.byteLength,
    ),
  };
  return {
    setup,
    supportedBudgets(ids) {
      return supportedDriveBudgets(archive.equations, ids, envelope, {seed:prismSeed(archive.receipt.field,archive.equations.length)});
    },
    supportedGain(ids) {
      return supportedErrorGain(archive.equations, ids, envelope);
    },
    apply(rhs, field, liveControls, chartChange, absolute) {
      const start = performance.now(),
        weights = [],
        bounds = fixedResponse?.stats.bound.slice() ?? [0, 0, 0];
      let delta = fixedResponse?.out.slice() ?? new Float64Array(field.values.length);
      const drive = fixedDrive?.slice() ?? new Float64Array(delta.length),
        varying = new Float64Array(delta.length);
      for (const col of cols) {
        const a = [0, 0, 0];
        for (const i of col.ids) {
          if (!rhs[i]) return;
          for (let k = 0; k < 3; k++) a[k] += (rhs[i][k] - saved.get(i)[k]) / col.ids.length;
        }
        for (const i of col.ids)
          for (let k = 0; k < 3; k++) {
            drive[3 * i + k] = rhs[i][k] - saved.get(i)[k];
            varying[3 * i + k] = drive[3 * i + k] - a[k];
          }
        weights.push(a);
        for (let k = 0; k < 3; k++) bounds[k] += Math.abs(a[k]) * col.bound[k];
        for (let i = 0; i < delta.length; i++) delta[i] += a[i % 3] * col.response[i];
      }
      // Every equation reads this same affine volume field. The quadratic
      // correction, terminal material and escaped drive remain independent
      // source operands. The complete sides above already include them.
      const vertices = liveControls?.vertices ?? mediumDriveControls(base, field).affine;
      const air = Float64Array.from(vertices, (v, i) => v - nominalAir.affine[i]);
      let airTerms = 0,
        airRows = 0,
        airPeak = 0,
        inspected = 0;
      for (const [i, row] of archive.equations.entries()) {
        if (owned.has(i) || fixedRows?.has(i)) continue;
        inspected += row.indices.length;
        for (let j = 0; j < row.indices.length; j++) {
          const id = row.indices[j];
          if (nominalAir.sites[id] < 0) continue;
          airTerms++;
          for (let k = 0; k < 3; k++) drive[3 * i + k] += row.weights[3 * j + k] * air[3 * id + k];
        }
        let changed = false;
        for (let k = 0; k < 3; k++) {
          const airValue = drive[3 * i + k];
          if (chartChange) drive[3 * i + k] += chartChange.drive[3 * i + k];
          if (absolute?.rows.has(i))
            drive[3 * i + k] = absolute.rows.get(i).value[k] - absolute.balance[i][k];
          const v = drive[3 * i + k];
          varying[3 * i + k] = v;
          if (airValue) changed = true;
          airPeak = Math.max(airPeak, Math.abs(airValue));
        }
        if (changed) airRows++;
      }
      const combined = regionSourceResponse(
        archive.equations,
        polynomial,
        varying,
        delta,
        drive,
        envelope,
        fixedRows,
      );
      const chartError = ((chartChange?.radius ?? 0) * setup.maximumWeight) / setup.margin;
      const absoluteError = absolute?.bound ?? 0;
      const complete = combined.stats.bound.every((e) => e + chartError + absoluteError <= 1e-6);
      const meanBounds = bounds.slice();
      if (complete) {
        delta = combined.out;
        for (let k = 0; k < 3; k++) bounds[k] = combined.stats.bound[k] + chartError + absoluteError;
      }
      for (let i = 0; i < delta.length; i++) field.values[i] = archive.nominal.values[i] + delta[i];
      // The initial vector includes the returned component. The full solver
      // must still check every row against the current complete source.
      return {
        delta,
        stats: {
          weights,
          chartError,
          absoluteError,
          absoluteRows: absolute?.rows.size ?? 0,
          meanBounds,
          completeSideDrive: complete,
          varying: combined.stats,
          airTerms,
          airRows,
          airPeak,
          inspected,
          bounds,
          ms: performance.now() - start,
          multiplyAdds: delta.length * cols.length,
          peak: delta.reduce((a, x) => Math.max(a, Math.abs(x)), 0),
        },
      };
    },
  };
}
