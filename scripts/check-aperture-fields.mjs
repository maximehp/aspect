// Independent finite-area and moving-boundary tests on tilted opaque sheets.
import assert from 'node:assert/strict';
import { compileIncidence } from '../src/optical-incidence.js';
import { roundedBox } from '../src/rounded-box.js';
import { prepareMovingAperture } from '../research/lighting/moving-aperture.js';
import { exact, roundedNumber } from '../src/authored-scalar.js';
import { referenceGeometry, dot, advance } from './reference-geometry.mjs';
const axes = [
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1],
];
const sheet = (id, center, axisU, axisV) => ({ id, center, axisU, axisV, color: [0.5, 0.4, 0.3] });
const source = sheet('luminous', [0, 0.25, 4], [1.5, 0, 0.25], [0, 1, 0.125]);
const receiver = sheet('target', [0, 0, 0], [2, 0, 0], [0, 2, 0]);
const box = (center, rad) =>
  roundedBox('curved receiver', center, axes, [rad, rad, rad], rad, [0.5, 0.4, 0.3]);
function fixture(name, rectangles, roundedBoxes, owner, probes) {
  const shapes = [...rectangles, ...roundedBoxes],
    geom = compileIncidence(shapes);
  const s = rectangles.indexOf(source),
    law = prepareMovingAperture(shapes, geom, owner, s);
  const ref = referenceGeometry({ rectangles, roundedBoxes }),
    emitter = ref.faces[s],
    results = [];
  for (const [pos, normal] of probes) {
    const value = law.planarCosine(pos, normal),
      groups = [];
    const p = pos.map((x) => roundedNumber(exact(x))),
      n = normal.map((x) => roundedNumber(exact(x)));
    let seed = 127374;
    const rnd = () => {
      seed ^= seed << 13;
      seed ^= seed >>> 17;
      seed ^= seed << 5;
      return ((seed >>> 0) + 0.5) / 4294967296;
    };
    for (let k = 0; k < 8; k++) {
      let sum = 0;
      for (let i = 0; i < 64; i++)
        for (let j = 0; j < 64; j++) {
          const u = (i + rnd()) / 32 - 1,
            v = (j + rnd()) / 32 - 1;
          const q = advance(advance(source.center, source.axisU, u), source.axisV, v),
            d = q.map((x, j) => x - p[j]);
          const cos = dot(d, n),
            h = Math.abs(dot(d, emitter.normal));
          if (cos > 0 && !ref.trace(p, d, owner, true)) sum += (cos * h) / (Math.PI * dot(d, d) ** 2);
        }
      groups.push((4 * emitter.jacobian * sum) / 4096);
    }
    const mean = groups.reduce((x, y) => x + y) / 8,
      se = Math.sqrt(groups.reduce((a, y) => a + (y - mean) ** 2, 0) / 56);
    assert(Math.abs(value - mean) < 6 * se + 2e-13, [name, p, value, mean, se].join(' '));
    results.push({ p, n, value, independent: mean, standardError: se });
  }
  return { name, instructions: law.pairInstructions, programBytes: law.programBytes, results };
}
const blockers = [
  sheet('first', [-0.5, 0.375, 1.5], [0.75, 0.25, 0.125], [-0.125, 0.625, 0.125]),
  sheet('second', [0.5, 0.125, 2.25], [0.25, 0.25, -0.25], [0.375, -0.5, 0.125]),
];
const probes = [
  [-1, -1, 0],
  [0, 0, 0],
  [0.5, 0.5, 0],
  [1.75, -0.75, 0],
].map((p) => [p, [0, 0, 1]]);
const shifted = structuredClone(blockers);
shifted[1].center[0] -= 0.875;
const rows = [
  fixture('tilted source and two screens', [source, receiver, ...blockers], [], 1, probes),
  fixture('independently moved screen', [source, receiver, ...shifted], [], 1, probes),
  fixture(
    'reordered renamed screens',
    [{ ...blockers[1], id: 'q' }, source, { ...blockers[0], id: 'u' }, receiver],
    [],
    3,
    probes,
  ),
  fixture('curved receiver', [source, ...blockers], [box([0, 0, -1], 1)], 3, [
    [
      [0, 0, 0],
      [0, 0, 1],
    ],
    [
      ['3/5', 0, '-1/5'],
      ['3/5', 0, '4/5'],
    ],
  ]),
];
assert.deepEqual(
  rows[0].results.map((r) => r.value),
  rows[2].results.map((r) => r.value),
);
assert(rows[0].results.some((r, i) => r.value !== rows[1].results[i].value));
console.log(JSON.stringify(rows, null, 2));
