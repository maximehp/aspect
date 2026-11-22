import assert from 'node:assert/strict';
import { cpus } from 'node:os';
import { performance } from 'node:perf_hooks';
import { createForcedShear } from '../src/fluid/forced-shear.js';

const period = 2 * Math.PI;
const profiles = {
  U: (y, z) => Math.sin(y + 0.2 * Math.cos(z)) + 0.25 * Math.cos(3 * y - z),
  V: z => Math.cos(2 * z) + 0.3 * Math.sin(5 * z),
  H: z => Math.sin(z) - 0.4 * Math.cos(3 * z)
};
const { U, V, H } = profiles;
const ticks = 120, dt = 1 / 60;
const amplitudes = Array.from({ length: ticks }, (_, i) => Math.sin(i / 9) + 0.5 * Math.cos(i / 13));

// Independent reference: superpose the contribution of each earlier input at
// the observation time. No recursive impulse/displacement updates are used.
const reference = amplitudes.map((_, k) => {
  const time = (k + 1) * dt;
  let impulse = 0, travel = 0;
  for (let j = 0; j <= k; j++) {
    impulse += amplitudes[j] * dt;
    travel += amplitudes[j] * dt * (time - (j + 0.5) * dt);
  }
  return { time, impulse, travel };
});

function checkTransitions() {
  const shear = createForcedShear(profiles);
  const layer = shear.prepareLayer(0.7);
  const longDt = 0.0001, steps = 1_000_000;
  for (let i = 0; i < steps; i++) shear.advance(longDt, i % 2 ? -1 : 1);
  const { time, impulse, travel } = shear.snapshot();
  const clockError = Math.abs(time - steps * longDt);
  const travelError = Math.abs(travel - steps / 2 * longDt ** 2);
  assert.ok(clockError < 1e-8 && impulse === 0 && travelError < 1e-12);
  assert.deepEqual(layer(-0.5), shear.velocityAt(-0.5, 0.7));
  const restored = createForcedShear(profiles, JSON.parse(JSON.stringify(shear.snapshot())));
  restored.advance(0.31, -0.8);
  shear.advance(0.31, -0.8);
  assert.deepEqual(restored.velocityAt(1.7, -2.3), shear.velocityAt(1.7, -2.3));
  const saved = shear.snapshot();
  for (const args of [[-1, 0], [Infinity, 0], [1, NaN], [1e200, 1e200]]) {
    assert.throws(() => shear.advance(...args), RangeError);
  }
  assert.throws(() => shear.advanceIntegrated(0, 1, 0), RangeError);
  assert.deepEqual(shear.snapshot(), saved);
  const split = createForcedShear(profiles), whole = createForcedShear(profiles);
  for (const h of [0.25, 0.625, 0.125]) split.advance(h, 3);
  whole.advance(1, 3);
  assert.deepEqual(split.snapshot(), whole.snapshot());

  // Smooth a(t) = 2t, supplied as interval integrals on unequal intervals.
  const driven = createForcedShear(profiles);
  let elapsed = 0;
  for (const h of [0.07, 0.43, 0.19, 0.31]) {
    driven.advanceIntegrated(h, 2 * elapsed * h + h * h, elapsed * h * h + h ** 3 / 3);
    elapsed += h;
  }
  const expected = [U(-V(0.4) - H(0.4) / 3, 0.4), V(0.4) + H(0.4), 0];
  driven.velocityAt(0, 0.4).forEach((v, i) => assert.ok(Math.abs(v - expected[i]) < 1e-14));
  return { steps, clockError, travelError };
}

// LeVeque's Clawpack ch. 6 wave packet. The transported quantity becomes
// x-velocity, y is the unit-speed periodic transport direction. The configured
// unlimited second-order method is Lax-Wendroff for this scalar equation.
function checkWavePacket() {
  const cells = 100, courant = 0.8, stepsPerPeriod = 125;
  const center = i => (i + 0.5) / cells;
  const packet = y => {
    y -= Math.floor(y);
    return Math.exp(-200 * (y - 0.5) ** 2) * Math.sin(80 * y);
  };
  const shear = createForcedShear({ U: packet, V: () => 1, H: () => 0 });
  let current = Float64Array.from({ length: cells }, (_, i) => packet(center(i)));
  let next = new Float64Array(cells);
  let worstExact = 0, gridMaxAtTen = 0;
  for (let step = 1; step <= 10 * stepsPerPeriod; step++) {
    shear.advance(1 / stepsPerPeriod);
    for (let i = 0; i < cells; i++) {
      const left = current[(i + cells - 1) % cells], right = current[(i + 1) % cells];
      next[i] = current[i] - 0.5 * courant * (right - left) +
        0.5 * courant ** 2 * (right - 2 * current[i] + left);
    }
    [current, next] = [next, current];
    for (let i = 0; i < cells; i++) {
      const exact = packet(center(i) - (step % stepsPerPeriod) / stepsPerPeriod);
      worstExact = Math.max(worstExact, Math.abs(shear.velocityAt(center(i), 0)[0] - exact));
      if (step === 10 * stepsPerPeriod) gridMaxAtTen = Math.max(gridMaxAtTen, Math.abs(current[i] - exact));
    }
  }
  assert.ok(worstExact < 1e-9 && gridMaxAtTen > 0 && gridMaxAtTen < 2);
  return { cells, periods: 10, worstExact, gridMaxAtTen };
}

// Semi-Lagrangian grid, specialized to the same symmetry and exact departure
// under constant acceleration. Only x-velocity needs a remap along y.
function gridSolver(n, coordinates) {
  let current = new Float64Array(n * n), next = new Float64Array(n * n);
  const velocity = coordinates.map(V), weight = coordinates.map(H), mask = n - 1;
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    current[j * n + i] = U(coordinates[i], coordinates[j]);
  }
  return {
    advance(a) {
      for (let j = 0; j < n; j++) {
        const dv = dt * a * weight[j];
        const shift = (velocity[j] + 0.5 * dv) * dt * n / period;
        const whole = Math.floor(shift), fraction = shift - whole, row = j * n;
        velocity[j] += dv;
        for (let i = 0; i < n; i++) {
          const source = i - whole;
          const v = current[row + (source & mask)];
          next[row + i] = v + fraction * (current[row + ((source - 1) & mask)] - v);
        }
      }
      [current, next] = [next, current];
    },
    sample(i, j, out, offset) {
      out[offset] = current[j * n + i];
      out[offset + 1] = velocity[j];
      out[offset + 2] = 0;
    }
  };
}

function momentSolver(coordinates, cached) {
  const flow = createForcedShear(profiles);
  const rows = cached && Array.from(coordinates, z => flow.prepareLayer(z));
  return {
    advance: a => flow.advance(dt, a),
    sample: rows
      ? (i, j, out, offset) => rows[j](coordinates[i], out, offset)
      : (i, j, out, offset) => flow.velocityAt(coordinates[i], coordinates[j], out, offset)
  };
}

function compare(n, count) {
  assert.equal(n & (n - 1), 0);
  const coordinates = Float64Array.from({ length: n }, (_, i) => period * i / n);
  // Preserve the physical probes when refining the baseline grid.
  const probeSide = count === 64 ? 64 : 128;
  const stride = n / probeSide;
  const locations = new Uint32Array(count * ticks);
  let seed = 51;
  for (let p = 0; p < locations.length; p++) {
    seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
    const site = count === probeSide ** 2 ? p % count : Math.floor(seed / 2 ** 32 * probeSide ** 2);
    locations[p] = stride * ((site % probeSide) + n * Math.floor(site / probeSide));
  }
  const out = new Float64Array(3 * count);
  const solvers = {
    direct: () => momentSolver(coordinates, false),
    cached: () => momentSolver(coordinates, true),
    grid: () => gridSolver(n, coordinates)
  };
  function replay(make, check) {
    const flow = make();
    let maxError = 0, witness = 0;
    for (let k = 0; k < ticks; k++) {
      flow.advance(amplitudes[k]);
      for (let p = 0; p < count; p++) {
        const at = locations[k * count + p];
        flow.sample(at & (n - 1), Math.floor(at / n), out, 3 * p);
      }
      witness += out[(k % count) * 3];
      if (check) {
        const { time, impulse, travel } = reference[k];
        for (let p = 0; p < count; p++) {
          const at = locations[k * count + p];
          const y = coordinates[at % n], z = coordinates[Math.floor(at / n)];
          const vx = U(y - (time * V(z) + travel * H(z)), z);
          maxError = Math.max(maxError, Math.abs(out[3 * p] - vx),
            Math.abs(out[3 * p + 1] - (V(z) + impulse * H(z))), Math.abs(out[3 * p + 2]));
        }
      }
    }
    return { maxError, witness };
  }
  const kinds = Object.keys(solvers), results = {};
  for (const kind of kinds) {
    const result = replay(solvers[kind], true);
    const gridTolerance = { 64: 0.25, 128: 0.11, 256: 0.03 }[n];
    assert.ok(result.maxError < (kind === 'grid' ? gridTolerance : 1e-12));
    results[kind] = { ...result, times: [] };
  }
  for (let run = 0; run < 9; run++) for (let j = 0; j < kinds.length; j++) {
    const kind = kinds[(run + j) % kinds.length], start = performance.now();
    const { witness } = replay(solvers[kind], false);
    const ms = performance.now() - start;
    assert.equal(witness, results[kind].witness);
    if (run >= 2) results[kind].times.push(ms);
  }
  return Object.fromEntries(kinds.map(kind => [kind, {
    medianMs: results[kind].times.sort((a, b) => a - b)[3], maxError: results[kind].maxError
  }]));
}

console.log({ cpu: cpus()[0].model, node: process.version, ticks, dt });
console.log('Long run', checkTransitions());
console.log('Clawpack wave packet', checkWavePacket());
for (const [n, count] of [[64, 64], [128, 64], [256, 64], [128, 128 ** 2], [256, 128 ** 2]]) {
  console.log({ n, queriesPerTick: count, ...compare(n, count) });
}
