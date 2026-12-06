import { shadowDomain } from './finite-shadow-drive.mjs';
import { createHash } from 'node:crypto';
import { readFileSync, existsSync, statSync } from 'node:fs';
import { brotliDecompressSync } from 'node:zlib';
import { deserialize } from 'node:v8';
export function chartVersion() {
  const h = createHash('sha256');
  for (const path of [
    './floor-transfer-weights.mjs',
    './straight-chart-drive.mjs',
    '../../src/mixed/transport.js',
    './terminal-directory.mjs',
    '../../src/mixed/basis.js',
    '../../src/mixed/sheet-coordinates.js',
  ])
    h.update(readFileSync(new URL(path, import.meta.url)));
  return h.digest('hex');
}
export function readChartDrive(archive) {
  const { field, digest, sourceReceipt, coordinates } = archive.receipt;
  const path = new URL('../../assets/lighting/' + field + '.chart-drive.br', import.meta.url);
  if (!existsSync(path) || statSync(path).size > 16 * 1024 ** 2) return;
  const bytes = readFileSync(path),
    body = bytes.subarray(32);
  if (!createHash('sha256').update(body).digest().equals(bytes.subarray(0, 32))) return;
  let saved;
  try {
    saved = deserialize(brotliDecompressSync(body, { maxOutputLength: 24 * 1024 ** 2 }));
  } catch {
    return;
  }
  if (
    !saved ||
    !(saved.radius instanceof Float64Array) ||
    saved.radius.length !== 3 * coordinates ||
    !(saved.terms instanceof Float64Array) ||
    !(saved.boxes instanceof Float64Array) ||
    !(saved.offsets instanceof Uint32Array) ||
    !(saved.boxOffsets instanceof Uint32Array) ||
    !(saved.unknown instanceof Uint16Array) ||
    saved.unknown.length !== coordinates ||
    saved.boxOffsets.length !== coordinates + 1 ||
    saved.boxOffsets[coordinates] * 6 !== saved.boxes.length ||
    !Number.isSafeInteger(saved.side) ||
    saved.side < 0 ||
    !archive.nominal.g.shapes[saved.side >> 1]?.vertices
  )
    return;
  if (
    saved.field !== field ||
    saved.donor !== digest ||
    saved.audit?.digest !== sourceReceipt.digest ||
    saved.format !== chartVersion() ||
    saved.offsets.length !== coordinates + 1 ||
    saved.offsets[coordinates] * 6 !== saved.terms.length
  )
    return;
  return { ...saved, bytes: bytes.length };
}

// One spatial source directory scatters the selected floor apertures into
// every equation whose donor moments identified a weight.
export function prepareChartChange(archive, commissioned) {
  const data = readChartDrive(archive);
  if (!data) return;
  const record = { surface: data.terms },
    rows = new Uint32Array(data.terms.length / 6);
  for (let i = 0; i + 1 < data.offsets.length; i++) rows.fill(i, data.offsets[i], data.offsets[i + 1]);
  let oldDomain;
  const oldMiss = new Int8Array(data.boxes.length / 6).fill(-1),
    complete = new Uint8Array(archive.equations.length);
  function classify(field) {
    const start = performance.now(),
      id = field.certificate.moved,
      domain = shadowDomain(field, id);
    if (!domain) return;
    if (oldDomain?.id !== id) {
      oldDomain = { id, test: shadowDomain(archive.nominal, id) };
      oldMiss.fill(-1);
    }
    if (!oldDomain.test) return;
    const body = field.g.shapes[data.side >> 1],
      side = data.side % 2;
    let excludedRows = 0,
      unresolvedRows = 0,
      newNominalBoxes = 0,
      boxesTested = 0;
    for (let i = 0; i < data.unknown.length; i++) {
      complete[i] = Number(!data.unknown[i] && !commissioned.has(i));
      if (!data.unknown[i]) continue;
      let possible = false;
      for (let j = data.boxOffsets[i]; j < data.boxOffsets[i + 1]; j++) {
        const lo = data.boxes.subarray(6 * j, 6 * j + 3),
          hi = data.boxes.subarray(6 * j + 3, 6 * j + 6);
        if (oldMiss[j] === -1) {
          newNominalBoxes++;
          oldMiss[j] = Number(oldDomain.test.excludes(body, side, lo, hi));
        }
        boxesTested++;
        if (!oldMiss[j] || !domain.excludes(body, side, lo, hi)) {
          possible = true;
          break;
        }
      }
      if (possible) unresolvedRows++;
      else {
        complete[i] = 1;
        excludedRows++;
      }
    }
    return {
      excludedRows,
      unresolvedRows,
      boxesTested,
      newNominalBoxes,
      ms: performance.now() - start,
      current: domain.stats,
      nominalTotal: { ...oldDomain.test.stats },
    };
  }
  return {
    bytes: data.bytes,
    counts: data.counts,
    retainedNumericBytes:
      rows.byteLength +
      data.terms.byteLength +
      data.radius.byteLength +
      data.unknown.byteLength +
      data.boxes.byteLength +
      data.boxOffsets.byteLength +
      data.offsets.byteLength +
      oldMiss.byteLength +
      complete.byteLength,
    checkRow(i, registration) {
      const first = data.offsets[i],
        last = data.offsets[i + 1];
      if (first === last) return { points: 0 };
      const actual = new Map();
      let floor;
      for (let j = 0; j < registration.sides.length; j += 6) {
        const [id, at, length] = registration.sides.subarray(j, j + 3);
        if (id !== data.side) continue;
        floor = [...registration.sides.subarray(j + 3, j + 6)];
        for (let q = at; q < at + length; q += 9) {
          const key = registration.surface.subarray(q, q + 3).join('/');
          if (!actual.has(key)) actual.set(key, []);
          actual.get(key).push(registration.surface.subarray(q + 6, q + 9));
        }
      }
      let maxError = 0;
      for (let j = first; j < last; j++) {
        const p = data.terms.subarray(6 * j, 6 * j + 3),
          w = data.terms.subarray(6 * j + 3, 6 * j + 6);
        const matches = actual.get(p.join('/'));
        const match = matches?.findIndex((a) =>
          a.every((x, c) => Math.abs(x - w[c]) <= data.radius[3 * i + c]),
        );
        if (match === undefined || match < 0)
          throw Error('Physical chart weight differs from its registration at ' + i);
        const [value] = matches.splice(match, 1);
        for (let k = 0; k < 3; k++) maxError = Math.max(maxError, Math.abs(w[k] - value[k]));
      }
      return { points: last - first, unresolved: data.unknown[i], maxError, absoluteSurface: floor };
    },
    read(evaluate, t, field, stats) {
      const start = performance.now(),
        drive = new Float64Array(field.values.length),
        peak = [0, 0, 0];
      let absTerms = 0;
      evaluate(record, data.side, 0, rows.length, 6, t, field, stats, (j, c, term, delta) => {
        peak[c] = Math.max(peak[c], Math.abs(delta));
        absTerms += Math.abs(term);
        drive[3 * rows[j] + c] += term;
      });
      let radius = 0,
        affected = 0;
      for (let i = 0; i < drive.length; i++) {
        radius = Math.max(radius, peak[i % 3] * data.radius[i]);
        if (i % 3 === 0 && (drive[i] || drive[i + 1] || drive[i + 2])) affected++;
      }
      // Include rounding of the sparse accumulation and of the recovered
      // uncertainty sums. The maximum row length is the registration count.
      radius =
        (radius + absTerms * 8 * Number.EPSILON * data.audit.samples) *
        (1 + 8 * Number.EPSILON * data.audit.samples);
      const coverage = classify(field);
      return {
        drive,
        radius,
        complete,
        stats: {
          coverage,
          ms: performance.now() - start,
          peak,
          affected,
          radius,
          largestDrive: drive.reduce((m, v) => Math.max(m, Math.abs(v)), 0),
        },
      };
    },
  };
}
