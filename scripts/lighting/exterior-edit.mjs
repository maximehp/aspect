// Source motion on a fixed physical registration. Small systems retain their
// complete inverse. Large systems retain the sparse coupling and as many
// source functionals as fit. Charge every RHS replay and collective solve.
import { geometry } from '../../src/mixed/geometry.js';
import { opaqueEnclosures, closedSide, bindClosedReads } from '../../src/mixed/opaque-domains.js';
import {
  bindExteriorField,
  exteriorCertificate,
  exteriorRows,
  unsupportedReturnSides,
} from '../../src/mixed/exterior-supply.js';
import { mixedSystem, registerRow, settleMixed } from '../../src/mixed/transport.js';
import { factorSystem } from '../../src/linear-system.js';
import { sceneHash } from '../studio-response-file.mjs';
import { loadExteriorBasis, nominalPrismSources } from './exterior-basis-file.mjs';
import { readPrisms, unchangedPrismDrives } from './exterior-prisms.mjs';
import { emptyExteriorDrives } from './finite-shadow-drive.mjs';
import { escapeTravel, escapeWork } from './moving-escape.mjs';
import { prepareChartChange } from './read-chart-drive.mjs';
import { nearFloorSky } from './near-floor-sky.mjs';
import { prepareFloorSource } from './distant-floor-supply.mjs';
import { prepareSphereCarrier } from '../../src/mixed/sphere-carrier-field.js';
import { prepareNearFloorReturn } from './near-floor-return.mjs';
import { prepareFloorReturn } from './aperture-floor-return.mjs';
import { preparePrismAir, prismMomentEnvelope } from './prism-air-response.mjs';
import { prismBalances } from './prism-balance.mjs';
import { translationFamily, translationWork } from './moving-aperture-weights.mjs';
import { apertureChange } from './exterior-aperture-change.mjs';
import { completeSideModes } from './exterior-region-modes.mjs';
import { compileSourceRecord, readCompiledSource, bindSourceControls } from './exterior-source-record.mjs';
import { feedbackEnvelope } from './region-feedback.mjs';
import { tables } from './ltc.mjs';

function feedback(equations) {
  const n = equations.length;
  return Array.from({ length: 3 }, (_, k) => {
    const matrix = equations.map(({ indices, weights }, i) => {
      const row = new Float64Array(n);
      row[i] = 1;
      indices.forEach((id, j) => (row[id] -= weights[3 * j + k]));
      return row;
    });
    const solve = factorSystem(matrix);
    return Array.from({ length: n }, (_, i) => {
      const unit = new Float64Array(n);
      unit[i] = 1;
      return solve(unit);
    });
  });
}

// Eliminate the feedback internal to a retained set of physical rows. Outside
// coefficients stay explicit inputs to this block of the complete equation.
export function exteriorFeedbackBlock(base, ids, rows) {
  const index = new Map(ids.map((id, i) => [id, i])),
    outside = new Set();
  const internal = rows.map((row) => {
    const indices = [],
      weights = [];
    for (const [j, id] of row.indices.entries()) {
      if (!index.has(id)) {
        outside.add(id);
        continue;
      }
      indices.push(index.get(id));
      weights.push(...row.weights.subarray(3 * j, 3 * j + 3));
    }
    return { indices, weights };
  });
  const inverse = feedback(internal);
  return {
    outside: outside.size,
    internalTerms: internal.reduce((n, r) => n + r.indices.length, 0),
    apply(rhs, field, readOutside) {
      if (field.basis !== base || (outside.size && !readOutside))
        throw Error('Missing exterior block inputs');
      for (const id of ids) field.values.fill(0, 3 * id, 3 * id + 3);
      for (let j = 0; j < ids.length; j++) {
        const drive = rhs[j].slice(),
          row = rows[j];
        if (outside.size)
          for (let m = 0; m < row.indices.length; m++) {
            const id = row.indices[m];
            if (index.has(id)) continue;
            for (let k = 0; k < 3; k++) drive[k] += row.weights[3 * m + k] * readOutside(id, k);
          }
        for (let k = 0; k < 3; k++) {
          const column = inverse[k][j];
          for (let i = 0; i < ids.length; i++) field.values[3 * ids[i] + k] += column[i] * drive[k];
        }
      }
    },
  };
}

export function prepareExteriorSession(previous, next, samples, seed) {
  const start = performance.now(),
    g = geometry(previous);
  const proof = exteriorCertificate(g, previous, next);
  if (!proof) return;
  const saved = loadExteriorBasis(previous, g, samples, seed);
  const base = saved?.base ?? mixedSystem(previous, tables, g.planes, true, true);
  return sessionOnBasis(previous, base, proof, samples, seed, start, saved);
}

export function captureExteriorRegistration(room, base, samples, seed) {
  // Bound the optional dense complete response and source operand storage.
  if (base.rows.length > 192 || base.g.regions.some((r) => r.knownDirect && !r.supplyLayout)) return;
  const proof = exteriorCertificate(base.g, room, room);
  if (!proof || proof.ids.length !== base.g.lamps.length) return;
  return sessionOnBasis(room, base, proof, samples, seed, performance.now());
}
function sessionOnBasis(previous, base, proof, samples, seed, start, saved) {
  const capture = exteriorRows(base, samples, seed);
  const empty = unsupportedReturnSides(base.g, proof),
    equations = new Array(base.rows.length),
    sources = new Map();
  const zero = { indices: new Uint32Array(), weights: new Float64Array() };
  const absent = base.rows.map((row) => row.s && empty.has(2 * row.s.index + row.side));
  for (const [i, skip] of absent.entries()) if (skip) equations[i] = zero;
  let archive,
    modes,
    prisms,
    nominalBalance,
    boundedPrisms,
    prismAir,
    chart,
    compactAllowed = false;
  const emptySourceIds = new Set();
  let closedBoxes = saved ? [] : (base.closedDomains ?? opaqueEnclosures(base.g));
  const fixedRows = new Set();
  if (closedBoxes.length)
    for (const [i, r] of base.rows.entries())
      if (closedSide(closedBoxes, r.p, r.n, r.s) >= 0) {
        fixedRows.add(i);
        equations[i] = zero;
      }
  const constantSource = new Map(),
    nominalRecords = new WeakSet(),
    translations = new Map(),
    escapes = new Map();
  let sourceBytes = 0,
    inverse,
    capacity = true;
  for (const [i, row] of saved?.commission ?? []) {
    equations[i] = { indices: row.indices, weights: row.weights };
    retain(i, row);
  }
  // Finish the commissioned regions before extending the room operator.
  const originalIds = new Set(saved?.commission.map(([id]) => id));
  const order = base.rows.map((_, i) => i);
  if (saved) order.sort((a, b) => Number(!equations[a]) - Number(!equations[b]));
  const setupMs = performance.now() - start;
  function retain(i, row) {
    const compact = compactAllowed && compileSourceRecord(row, equations[i], base, capture.members);
    const record = compact || {
      prior: row.prior,
      sides: row.sides,
      surface: row.surface,
      escape: row.escape,
      medium: row.medium,
      constant: row.constant,
    };
    const bytes =
      compact?.bytes ??
      record.sides.byteLength +
        record.surface.byteLength +
        record.escape.byteLength +
        record.medium.byteLength +
        24;
    if (sourceBytes + bytes > 16 * 1024 * 1024) {
      capacity = false;
      return;
    }
    sources.set(i, record);
    sourceBytes += bytes;
  }
  function record(i, field = base, checks) {
    if (absent[i] || fixedRows.has(i) || !capacity) return;
    const { supply, finish } = capture.recorder(field);
    return {
      supply,
      done: () => {
        const row = finish();
        if (chart && checks) {
          const start = performance.now();
          checks.push({ i, ...chart.checkRow(i, row), ms: performance.now() - start });
        }
        retain(i, row);
      },
    };
  }
  function installNominal(data) {
    if (!data || !saved || data.nominal.basis !== base) return;
    for (const [i, row] of data.equations.entries()) {
      if (absent[i] && row.indices.length) return;
    }
    archive = data;
    const emptyDrives = emptyExteriorDrives(data);
    if (emptyDrives) {
      let added = 0;
      for (const id of emptyDrives.rows)
        if (!absent[id] && !originalIds.has(id)) {
          constantSource.set(id, [0, 0, 0]);
          emptySourceIds.add(id);
          added++;
        }
      data.receipt.exteriorZeros = { ...emptyDrives.stats, added };
    }
    prisms = readPrisms(data);
    const chartStart = performance.now();
    chart = prepareChartChange(data, originalIds);
    if (chart)
      data.receipt.chart = {
        ms: performance.now() - chartStart,
        bytes: chart.bytes,
        retainedNumericBytes: chart.retainedNumericBytes,
        counts: chart.counts,
      };
    const calibration = prisms && nominalPrismSources(data.receipt.field, sceneHash(previous), samples, seed);
    if (calibration) {
      for (const [i, rgb] of calibration.rows) constantSource.set(i, rgb);
      data.receipt.prismCalibrationBytes = calibration.bytes;
    }
    nominalBalance = data.equations.map((row, i) => {
      const balance = Array.from(data.nominal.values.subarray(3 * i, 3 * i + 3));
      for (let j = 0; j < row.indices.length; j++)
        for (let k = 0; k < 3; k++)
          balance[k] -= row.weights[3 * j + k] * data.nominal.values[3 * row.indices[j] + k];
      return balance;
    });
    data.receipt.nominalBalanceMultiplyAdds = 3 * data.receipt.terms;
    // Authenticate the nominal operator before changing an equation. The
    // sealed homogeneous component has no incident term from the room.
    const closedStart = performance.now();
    closedBoxes = opaqueEnclosures(data.nominal.g);
    const coupled = data.equations.slice();
    let removed = 0,
      outsideTerms = 0,
      peak = 0;
    for (const [i, r] of base.rows.entries())
      if (closedSide(closedBoxes, r.p, r.n, r.s) >= 0) {
        fixedRows.add(i);
        coupled[i] = zero;
        removed += data.equations[i].indices.length;
        nominalBalance[i] = Array.from(data.nominal.values.subarray(3 * i, 3 * i + 3));
        peak = Math.max(peak, ...nominalBalance[i]);
      }
    for (const i of fixedRows)
      for (const id of data.equations[i].indices) outsideTerms += Number(!fixedRows.has(id));
    data.receipt.closedDomains = {
      boxes: closedBoxes,
      rows: fixedRows.size,
      removed,
      outsideTerms,
      peak,
      ms: performance.now() - closedStart,
    };
    modes = completeSideModes(base, saved.commission, { ...archive, equations: coupled }, fixedRows);
    archive.closedGuess=undefined;
    const calibrationStart = performance.now();
    const envelope = prismMomentEnvelope(data.nominal);
    boundedPrisms = prismBalances(archive, prisms, nominalBalance, modes?.setup, envelope);
    let checked = 0,
      largestError = 0,
      excess = 0;
    for (const [i, rgb] of calibration?.rows ?? []) {
      const interval = boundedPrisms.get(i);
      if (!interval) continue;
      checked++;
      for (let k = 0; k < 3; k++) {
        const error = Math.abs(rgb[k] - interval.value[k]);
        largestError = Math.max(largestError, error);
        excess = Math.max(excess, error - interval.radius[k]);
      }
    }
    if (excess > 0) boundedPrisms.clear();
    if (prisms && envelope && boundedPrisms.size)
      prismAir = preparePrismAir(
        archive,
        prisms,
        boundedPrisms,
        envelope,
        modes?.supportedGain(prisms.rows.map((r) => r.i)),
      );
    data.receipt.prismAir = prismAir?.setup;
    data.receipt.prismBalanceCalibration = { checked, largestError, excess };
    data.receipt.prismBalanceMs = performance.now() - calibrationStart;
    data.receipt.prismBalanceRows = boundedPrisms.size;
    const originalSourceBytes = sourceBytes;
    compactAllowed = !!bindSourceControls(data.nominal, capture.members);
    sourceBytes = 0;
    sources.clear();
    for (let i = 0; i < equations.length; i++) equations[i] = coupled[i];
    for (const [i, row] of saved.commission) {
      retain(i, row);
      if (sources.get(i)?.affine) nominalRecords.add(sources.get(i));
    }
    data.receipt.originalSourceBytes = originalSourceBytes;
    data.receipt.compactSourceBytes = sourceBytes;
    data.receipt.regionFeedback = modes?.setup;
    saved.commission = saved.commission.map(([id]) => [id]);
  }
  let active,
    attempted = false;
  function factorResponse() {
    active = equations.flatMap((_, i) => (absent[i] || fixedRows.has(i) ? [] : [i]));
    attempted = true;
    try {
      inverse = exteriorFeedbackBlock(
        base,
        active,
        active.map((i) => equations[i]),
      );
    } catch (error) {
      if (!(error instanceof RangeError)) throw error;
    }
  }
  function commission(rows, stats) {
    for (const [i, e] of rows.entries()) {
      if (absent[i] && (e.indices.length || e.source.some((v) => v !== 0))) absent[i] = false;
      equations[i] = { indices: e.indices, weights: e.weights };
    }
    const t = performance.now();
    factorResponse();
    Object.assign(stats, {
      motionFactorMs: performance.now() - t,
      motionFactorBackSubstitutions: inverse ? 3 * active.length : 0,
      motionSourceBytes: sourceBytes,
      motionInverseBytes: inverse ? 24 * active.length ** 2 : 0,
      newGeometryFactors: (stats.newGeometryFactors ?? 0) + 3,
    });
  }
  function bind(room) {
    const field = bindExteriorField(base, previous, room);
    if (field) {
      // exteriorCertificate pins every non-emitter and keeps moving lamps
      // strictly outside the interior bounds of the nominal field.
      bindClosedReads(field, closedBoxes);
      const sceneOperands = ({ lamp, gate, floor, receiver, ...domain }) => ({
        ...domain,
        g: field.g,
        lamp: field.g.shapes[lamp],
        gate: field.g.shapes[gate],
        floor: field.g.shapes[floor],
        receiver: field.g.shapes[receiver],
      });
      field.prepareFloorReturn = (operands) => prepareFloorReturn(sceneOperands(operands));
      field.prepareFloorBackground = (operands) => nearFloorSky({
        ...sceneOperands(operands), background: field.g.shapes[operands.background],
      });
      field.prepareFloorSource = (operands) => prepareFloorSource(sceneOperands(operands));
      field.prepareSphereCarrier = (operands) => {
        const source = field.prepareFloorSource(operands);
        const sphere = prepareSphereCarrier(field.g,field.g.shapes[operands.ball],source?.incidentRegions());
        if (sphere) sphere.sourceStats = source.stats;
        return sphere;
      };
      field.prepareNearFloorReturn = (operands) => prepareNearFloorReturn(sceneOperands(operands));
    }
    return field;
  }
  function update(field, onProgress) {
    const start = performance.now(),
      before = sourceBytes;
    const work = {
      surfaceReads: 0,
      mediumMoments: 0,
      escapeTests: 0,
      packagedRows: saved?.commission.length ?? 0,
      packageBytes: saved?.bytes ?? 0,
    };
    let builds = 0,
      replays = 0,
      applications = 0,
      terms = 0,
      factors = 0;
    const rhs = Array(equations.length);
    for (const i of fixedRows) rhs[i] = [0, 0, 0];
    work.closedRows = fixedRows.size;
    if (archive) work.nominal = archive.receipt;
    const change = archive && apertureChange(archive.nominal, field);
    const family = archive && translationFamily(archive.nominal, field);
    let motion, chartChange;
    if (family) {
      // Bound the number of optional translation directories in a session.
      if (!translations.has(family.key) && translations.size < 2)
        translations.set(family.key, family.create());
      const evaluator = translations.get(family.key);
      if (evaluator) {
        if (chart) {
          work.chartTranslation = translationWork();
          chartChange = chart.read(evaluator, family.t, field, work.chartTranslation);
          work.chartChange = chartChange.stats;
        }
        work.translation = translationWork();
        motion = (...args) => evaluator(...args, family.t, field, work.translation);
      }
    }
    let readEscape;
    const travel = archive && escapeTravel(archive.nominal, field);
    if (travel) {
      if (!escapes.has(travel.key) && escapes.size < 2) escapes.set(travel.key, travel.build());
      const bound = escapes.get(travel.key);
      if (bound) {
        work.escapeTravel = escapeWork();
        readEscape = (row) => bound(row, travel.t, work.escapeTravel);
      }
    }
    const controls = compactAllowed && bindSourceControls(field, capture.members);
    if (compactAllowed && !controls) throw Error('Changed one-sided volume control addresses');
    if (controls)
      Object.assign(work, {
        controlReads: capture.members.length,
        controlBytes: controls.values.byteLength + controls.vertices.byteLength,
      });
    const prism = prisms && unchangedPrismDrives(prisms, archive, field);
    const stableRows = new Set([...(prism?.unchanged ?? []), ...emptySourceIds]);
    for (const id of fixedRows) stableRows.delete(id);
    if (prism) work.prisms = { ...prism.stats, constantReads: 0, calibrated: 0 };
    // Evaluate the known change on every invariant equation before asking
    // for any missing source. The nominal absolute defect is separate.
    if (prism || emptySourceIds.size) {
      work.prisms ??= { constantReads: 0, calibrated: 0 };
      work.prisms.zeroDriveDeltas = prism?.unchanged.length ?? 0;
      work.exteriorZeroReads = 0;
      work.prisms.boundedReads = 0;
      work.prisms.maximumDriveRadius = 0;
      for (const i of stableRows)
        if (constantSource.has(i)) {
          rhs[i] = constantSource.get(i);
          if (emptySourceIds.has(i)) work.exteriorZeroReads++;
          else work.prisms.constantReads++;
        } else if (boundedPrisms?.has(i)) {
          const calibration = boundedPrisms.get(i);
          rhs[i] = calibration.value;
          work.prisms.boundedReads++;
          work.prisms.maximumDriveRadius = Math.max(work.prisms.maximumDriveRadius, ...calibration.radius);
        }
      work.prisms.transportedRadius =
        (work.prisms.maximumDriveRadius || 0) * (modes ? modes.setup.maximumWeight / modes.setup.margin : 0);
    }
    const airResponse = prismAir?.read(
      field,
      fixedRows.size ? new Set([...stableRows, ...fixedRows]) : stableRows,
      modes?.setup,
      new Map([...stableRows].filter(i=>!constantSource.has(i) && boundedPrisms?.has(i)).map(i=>[i,boundedPrisms.get(i).radius])),
    );
    if (airResponse) {
      work.prismAir = airResponse.stats;
      for (const [i, interval] of airResponse.admitted) rhs[i] = interval.value;
      work.prisms.maximumDriveRadius = Math.max(
        work.prisms.maximumDriveRadius,
        airResponse.stats.maximumRadius,
      );
      work.prisms.transportedRadius =
        airResponse.stats.transportedRadius ?? work.prisms.transportedRadius;
    }
    function checkKnown(rowId) {
      const row = equations[rowId],
        value = rhs[rowId];
      const t = performance.now(),
        test = work.knownResidual;
      for (let k = 0; k < 3; k++) {
        let v = value[k],
          magnitude = Math.abs(v) + Math.abs(field.values[3 * rowId + k]);
        for (let j = 0; j < row.indices.length; j++) {
          const term = row.weights[3 * j + k] * field.values[3 * row.indices[j] + k];
          v += term;
          magnitude += Math.abs(term);
        }
        const radius =
          airResponse?.admitted.get(rowId)?.radius[k] ??
          (!constantSource.has(rowId) && stableRows.has(rowId)
            ? (boundedPrisms?.get(rowId)?.radius[k] ?? 0)
            : 0);
        const lower =
          Math.abs(v - field.values[3 * rowId + k]) -
          radius -
          magnitude * (2 * row.indices.length + 8) * Number.EPSILON;
        if (lower > test.lower) Object.assign(test, { lower, row: rowId, channel: k });
      }
      test.rows++;
      test.multiplyAdds += 3 * row.indices.length;
      test.ms += performance.now() - t;
    }
    for (const i of order) {
      if (fixedRows.has(i) && !originalIds.has(i)) continue;
      if (airResponse?.admitted.has(i) || (stableRows.has(i) && (rhs[i] || !sources.has(i)))) {
        terms += archive.equations[i].indices.length;
        continue;
      }
      if (absent[i]) {
        rhs[i] = [0, 0, 0];
      } else if (sources.has(i)) {
        const source = sources.get(i);
        rhs[i] = fixedRows.has(i)
          ? [0, 0, 0]
          : source.affine
            ? readCompiledSource(
                source,
                field,
                controls,
                capture,
                work,
                change,
                archive.nominal,
                nominalRecords.has(source) && motion,
                readEscape,
              )
            : capture.read(source, field, work);
        if (stableRows.has(i)) constantSource.set(i, rhs[i]);
        applications++;
        if (modes && applications === saved.commission.length) {
          const absolute = airResponse && {
            rows: airResponse.admitted,
            balance: nominalBalance,
            bound: work.prisms.transportedRadius,
          };
          const result = modes.apply(rhs, field, controls, chartChange, absolute);
          if (result) {
            work.regionComponent = result.stats;
            work.knownResidual = { rows: 0, lower: 0, multiplyAdds: 0, ms: 0 };
            rhs.forEach((value, id) => {
              if (value) checkKnown(id);
            });
          }
        }
      } else if (!equations[i]) {
        const keep = capacity;
        const row = keep
          ? capture.prepare(i, field)
          : registerRow(field, i, samples, seed, { proposalField: base, proposalRow: base.rows[i] });
        equations[i] = { indices: row.indices, weights: row.weights };
        builds++;
        if (keep) retain(i, row);
        rhs[i] = row.source;
      } else {
        const recording = record(i, field, (work.chartChecks ??= []));
        rhs[i] = registerRow(field, i, samples, seed, {
          supply: recording?.supply,
          sourceOnly: true,
          proposalField: base,
          proposalRow: base.rows[i],
        }).source;
        recording?.done();
        const check = work.chartChecks?.at(-1);
        if (chartChange && check?.i === i)
          check.recoveredChange = Array.from(chartChange.drive.subarray(3 * i, 3 * i + 3));
        replays++;
      }
      if (work.knownResidual && !absent[i] && !stableRows.has(i) && !originalIds.has(i)) checkKnown(i);
      terms += equations[i].indices.length;
      onProgress?.('exterior supply', i + 1, equations.length, {
        builds,
        replays,
        applications,
        sourceBytes,
      });
    }
    // The archived RGB bank has a finite nominal defect. Defer these
    // source-only measurements until the variable drives are complete.
    // No outside coefficient is fixed to its nominal value.
    for (const i of stableRows)
      if (!rhs[i]) {
        rhs[i] = registerRow(field, i, samples, seed, {
          sourceOnly: true,
          proposalField: base,
          proposalRow: base.rows[i],
        }).source;
        constantSource.set(i, rhs[i]);
        replays++;
        work.prisms.calibrated++;
      }
    const sourceMs = performance.now() - start,
      solveStart = performance.now();
    if (equations.length <= 192 && !attempted) {
      factorResponse();
      factors = 3;
    }
    if (inverse) {
      inverse.apply(
        active.map((i) => rhs[i]),
        field,
        () => 0,
      );
      let residual = 0;
      for (const [i, e] of equations.entries())
        for (let k = 0; k < 3; k++) {
          let v = rhs[i][k];
          for (let j = 0; j < e.indices.length; j++)
            v += e.weights[3 * j + k] * field.values[3 * e.indices[j] + k];
          residual = Math.max(residual, Math.abs(v - field.values[i * 3 + k]));
        }
      if (!(residual <= 1e-9)) {
        inverse = undefined;
        field.values.fill(0);
      }
      Object.assign(field.stats, {
        residual,
        collectiveSolves: Number(factors > 0),
        newGeometryFactors: factors,
        factorBackSubstitutions: factors * active.length,
        residualMultiplyAdds: 3 * terms,
        responseMultiplyAdds: 3 * active.length ** 2,
      });
    }
    if (!inverse) {
      if (archive) {
        // (I-K) delta = E_new - (I-K) L_stored. This expression also
        // corrects any difference between the archived and current RHS.
        if (work.regionComponent) {
          for (let j = 0; j < field.values.length; j++) field.values[j] -= archive.nominal.values[j];
        } else field.values.fill(0);
      }
      settleMixed(
        field,
        equations.map((row, i) => ({
          ...row,
          source: archive ? rhs[i].map((v, k) => v - nominalBalance[i][k]) : rhs[i],
        })),
        samples,
      );
      if (archive) for (let j = 0; j < field.values.length; j++) field.values[j] += archive.nominal.values[j];
      for (const i of fixedRows) field.values.fill(0, 3 * i, 3 * i + 3);
      field.stats.collectiveSolves = 1;
      if ((archive && fixedRows.size) || work.prisms?.boundedReads || work.prismAir?.admitted) {
        let residual = 0;
        for (const [i, eq] of equations.entries())
          for (let k = 0; k < 3; k++) {
            let v = rhs[i][k],
              magnitude = Math.abs(v) + Math.abs(field.values[3 * i + k]);
            for (let j = 0; j < eq.indices.length; j++) {
              const term = eq.weights[3 * j + k] * field.values[3 * eq.indices[j] + k];
              v += term;
              magnitude += Math.abs(term);
            }
            residual = Math.max(
              residual,
              Math.abs(v - field.values[3 * i + k]) +
                magnitude * (2 * eq.indices.length + 8) * Number.EPSILON,
            );
          }
        work.completeResidualMultiplyAdds = 3 * terms;
        const envelope = modes ? undefined : feedbackEnvelope(equations);
        const gain = modes
          ? modes.setup.maximumWeight / modes.setup.margin
          : envelope
            ? envelope.w.reduce((a, b) => Math.max(a, b), 0) / envelope.margin
            : Infinity;
        work.completeRegisteredReturnBound = residual * gain + (work.prisms?.transportedRadius ?? 0);
        if (!(work.completeRegisteredReturnBound <= 1e-6))
          throw Error('Unresolved complete exterior drive residual');
      }
    }
    Object.assign(field.stats, {
      ...work,
      oneLegIntegrations: (builds + replays) * samples,
      terms,
      exteriorMotion: true,
      zeroRows: absent.filter(Boolean).length,
      zeroSides: empty.size,
      couplingBuilds: builds,
      sourceReplays: replays,
      sourceApplications: applications,
      sourceBytes,
      newSourceBytes: sourceBytes - before,
      inverseBytes: inverse ? 24 * active.length ** 2 : 0,
      couplingBytes: terms * 28,
      coefficientBytes: field.values.byteLength,
      sourceMs,
      solveOrApplyMs: performance.now() - solveStart,
      bindMs: field.bindMs,
      preparationMs: performance.now() - field.start,
    });
    return field;
  }
  return {
    bind,
    update,
    record,
    commission,
    setupMs,
    get commissioned() {
      return saved?.commission;
    },
    installNominal,
  };
}
