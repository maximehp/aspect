import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { createPoolEcho } from '../src/fluid/pool-echo.js';

function unpack(file) {
  return gunzipSync(readFileSync(new URL('../benchmarks/' + file, import.meta.url)));
}
const operator = unpack('pool-wave-operator.bin.gz');
const model = createPoolEcho(operator.buffer.slice(operator.byteOffset, operator.byteOffset + operator.byteLength));
const { modes, length, width, cork } = model.geometry;
const gauges = [[5.85, 2.15], [5.2, 4.45], [12, 2.15], [cork[0], cork[1] + .1]];
const basis = gauges.map(([x, z]) => modes.map(([i, j]) =>
  Math.cos(i * Math.PI * x / length) * Math.cos(j * Math.PI * z / width)));

// Generate the browser trace first. The independent comparison consumes it
// and supplies the synchronized reference for the full regression.
const generate = process.argv[2] === '--generate';
if (!process.argv[2] || (generate && !process.argv[3]))
  throw Error('Pass --generate OUTPUT.csv or a regenerated pool-wave-traces.csv.gz (see FLUID.md)');
const [header, ...lines] = (generate ? '' : gunzipSync(readFileSync(process.argv[2])).toString()).trimEnd().split('\n');
const columns = header.split(',');
const reference = lines.map(line => Object.fromEntries(line.split(',').map((v, i) => [columns[i], Number(v)])));
const rows = ['time,force_x,near,across,wall,cork_water,cork'];
const errors = new Map(), stepTimes = [];
function compare(key, actual, expected) {
  const totals = errors.get(key) ?? { squaredError: 0, squaredReference: 0 };
  totals.squaredError += (actual - expected) ** 2;
  totals.squaredReference += expected ** 2;
  errors.set(key, totals);
}
let driven = model.initial(), quiet = model.initial();
let peak = 0, corkPeak = 0, lateForce = 0, returnCrest = 0, binForce = 0;
for (let k = 0; k < 1080; k++) {
  const phase = Math.floor(k / 18);
  const drive = phase < 4 ? [1, -1, -1, 1][phase] * .1 / .18 ** 2 : 0;
  const tick = performance.now();
  driven = model.step(driven, .01, drive);
  stepTimes.push(performance.now() - tick);
  quiet = model.step(quiet, .01, 0);
  assert.equal(quiet.force, 0);
  assert.ok(quiet.data.every(v => v === 0));
  const heave = driven.data[2 * modes.length];
  peak = Math.max(peak, Math.abs(driven.force));
  corkPeak = Math.max(corkPeak, Math.abs(heave));
  const elevation = basis.map(weights => weights.reduce((v, w, i) => v + w * driven.data[i], 0));
  rows.push([driven.time, driven.force, ...elevation, heave].join(','));
  if (k === 35) assert.ok(Math.abs(driven.travel - .1) < 1e-10);
  if (k >= 71) assert.ok(Math.abs(driven.travel) + Math.abs(driven.speed) < 1e-10);
  binForce += driven.force / 3;
  if ((k + 1) % 3 === 0) {
    if (generate) { binForce = 0; continue; }
    const ref = reference[(k + 1) / 3 - 1];
    assert.ok(Math.abs(ref.time_s - driven.time) < 1e-8);
    if (k <= 71) compare('drive force', binForce, ref.reference_12_force_x);
    if (ref.time_s >= 3.5 && ref.time_s <= 9.5) {
      const observations = {force_x: binForce, near: elevation[0], wall: elevation[2], cork: heave};
      for (const [key, value] of Object.entries(observations)) {
        const actual = value - ref['aspect_24_' + key];
        const target = ref['reference_12_' + key] - ref['reference_24_' + key];
        compare('return ' + key, actual, target);
        if (key === 'cork' && ref.time_s >= 8.5 && ref.time_s <= 9.25) returnCrest = Math.max(returnCrest, actual);
      }
      lateForce = Math.max(lateForce, Math.abs(binForce));
    }
    binForce = 0;
  }
}
for (const [key, {squaredError, squaredReference}] of errors) {
  const relativeRms = Math.sqrt(squaredError / squaredReference);
  assert.ok(relativeRms < .05, key + ' relative RMS error ' + relativeRms);
}
assert.ok(Math.abs(corkPeak - .0031044) < .0001);
if (!generate) assert.ok(Math.abs(returnCrest - .0013733) < .0001);
if (generate) {
  writeFileSync(process.argv[3], rows.join('\n') + '\n');
  console.log('Generated browser trace only. Run the reference check separately.');
  process.exit(0);
}
stepTimes.sort((a, b) => a - b);
console.log({modes: modes.length, peakHorizontalN: peak, heldPeakN: lateForce, corkPeakMm: corkPeak * 1000,
  corkReturnMm: returnCrest * 1000, quietHeave: quiet.data[2 * modes.length],
  medianStepMs: stepTimes[540], p95StepMs: stepTimes[1026]});
