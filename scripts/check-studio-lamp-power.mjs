// Independent angular power and per-sheet measure. All sampled quantities in
// this file are comparisons with the analytical boundary calculation.
import assert from 'node:assert/strict';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { roundedNumber } from '../src/authored-scalar.js';
import { referenceGeometry } from './reference-geometry.mjs';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
import { lampPowerCertificate } from '../research/lighting/lamp-power.js';
import { planarLampAngles } from '../research/lighting/lamp-solid-angle.js';
const s = { center: [1, 0, 0], axisU: [0, 1, 0], axisV: [0, 0, 1], color: [1, 1, 1] };
const angles = (shapes) => planarLampAngles({ shapes, lightPosition: [0, 0, 0] });
const test = angles([s, { ...s, center: [2, 0, 0] }]);
assert(
  test[1].upper.n === 0n &&
    roundedNumber(test[0].lower) <= (2 * Math.PI) / 3 &&
    roundedNumber(test[0].upper) >= (2 * Math.PI) / 3,
);
const overlap = angles([s, s]);
assert.equal(overlap, null);
const studies = studioStudies.map(([study, edits]) => {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    certificate = lampPowerCertificate(pose);
  if (!room.lampRGB.some(Boolean)) return { study, sceneHash: sceneHash(room), lampPower: [0, 0, 0] };
  const physical = referenceGeometry(room),
    planar = referenceGeometry({ ...room, roundedBoxes: [] });
  const N = 262144,
    byFace = Array(room.rectangles.length).fill(0),
    sum = [0, 0, 0],
    squares = [0, 0, 0];
  let seed = 27364591;
  function random() {
    seed ^= seed << 13;
    seed ^= seed >>> 17;
    seed ^= seed << 5;
    return ((seed >>> 0) + 0.5) / 4294967296;
  }
  for (let i = 0; i < N; i++) {
    const z = 2 * random() - 1,
      angle = 2 * Math.PI * random(),
      r = Math.sqrt(1 - z * z);
    const d = [r * Math.cos(angle), r * Math.sin(angle), z];
    const [owner] = physical.trace(room.lightPosition, d, -1),
      [sheet] = planar.trace(room.lightPosition, d, -1);
    if (sheet >= 0) byFace[sheet]++;
    if (owner >= 0)
      for (let k = 0; k < 3; k++) {
        const x = 4 * Math.PI * room.lampRGB[k] * pose.shapes[owner].color[k];
        sum[k] += x;
        squares[k] += x * x;
      }
  }
  const mean = sum.map((x) => x / N),
    se = squares.map((x, k) => Math.sqrt((x / N - mean[k] ** 2) / (N - 1)));
  const lower = certificate.lower.map(roundedNumber),
    upper = certificate.upper.map(roundedNumber);
  assert(mean.every((x, k) => x + 5 * se[k] >= lower[k] && x - 5 * se[k] <= upper[k]));
  const planeMeasures = certificate.planar.map((s) => {
    const lo = roundedNumber(s.lower),
      hi = roundedNumber(s.upper),
      p = (lo + hi) / (8 * Math.PI);
    const residual = Math.abs(byFace[s.owner] - N * p);
    assert(residual < 7 * Math.sqrt(N * p * (1 - p)) + 3);
    return { owner: s.id, solidAngle: [lo, hi], referenceDirections: byFace[s.owner] };
  });
  // The actual room specifies that both window jambs meet the lintel.
  assert.equal(certificate.planar.find((s) => s.id === 'south-wall').upper.n, 0n);
  return {
    study,
    sceneHash: sceneHash(room),
    directions: N,
    nativeSolidPower: [lower, upper],
    formerCeiling: certificate.enclosing.map(roundedNumber),
    independentMean: mean,
    standardError: se,
    planeMeasures,
  };
});
console.log(
  JSON.stringify(
    {
      scope:
        'Whole-boundary area norm of direct point-lamp supply. Per-sheet solid angles refer to the planar scene. Native solids enter the power enclosure and independent reference.',
      studies,
    },
    null,
    2,
  ),
);
