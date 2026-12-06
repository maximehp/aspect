import './aperture-cells.mjs';
import {closedEquation} from '../../src/mixed/opaque-domains.js';
import { parentPort, workerData } from 'node:worker_threads';
import { settledEvaluator, registerRow } from '../../src/mixed/transport.js';
import {registrationSourceRecorder} from '../../src/mixed/registration-source-reuse.js';
import { certifiedRegistration } from './donor-witness.mjs';
const { geometry, rows, paths, samples, seed, cursor, certify, certificates } = workerData;
const stats = { discardedTerms: [] };
const field = { ...settledEvaluator(geometry, paths, new Float64Array(3 * rows.length), stats), rows };
field.sourceRecorder=registrationSourceRecorder(field,workerData.sourceBuffers);
const next = new Int32Array(cursor);
for (let start = Atomics.add(next, 0, 16); start < rows.length; start = Atomics.add(next, 0, 16)) {
  const batch = [];
  for (let i = start; i < Math.min(start + 16, rows.length); i++)
    batch.push(workerData.closed?.[i]?closedEquation():certify ? certifiedRegistration(field, i, samples, seed, certificates?.[i])
                       : registerRow(field, i, samples, seed));
  const discarded = Float64Array.from(stats.discardedTerms);
  stats.discardedTerms.length = 0;
  parentPort.postMessage({ start, batch, discarded }, [
    discarded.buffer, ...batch.flatMap((r) => r.reused ? [] : [r.indices.buffer, r.weights.buffer]),
  ]);
}
