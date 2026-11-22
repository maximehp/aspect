// The oracle measures reflected radiance at a point, not an average over a patch.
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
import { buildRoom } from '../src/room.js';
import { sceneGeometry, unit, cross, dot, sub } from '../src/cpu-geometry.js';
import { prepareSettledField, settledRadiance } from '../src/settled-field.js';
import { sceneHash } from './studio-response-file.mjs';

const path = 'benchmarks/studio-paper-points.json';
const results = JSON.parse(readFileSync(path)).map((ref) => {
  const room = buildRoom(ref.edits);
  assert.equal(sceneHash(room), ref.sceneHash, 'Paper reference belongs to a different scene');
  const pose = sceneGeometry(room),
    owner = pose.shapes.findIndex((s) => s.id === ref.id);
  const surface = pose.shapes[owner];
  assert(surface && !surface.emission);
  assert.equal(ref.side, 'back');
  const n = unit(cross(surface.axisU, surface.axisV)).map((x) => -x);
  const [u, v] = ref.pointUV.map((x) => 2 * x - 1);
  const p = surface.center.map((x, k) => x + u * surface.axisU[k] + v * surface.axisV[k]);
  assert(
    pose.lampRGB.every((v) => !v) || dot(n, sub(pose.lightPosition, p)) <= 0,
    'The paper oracle measures reflected-only radiance',
  );
  const field = prepareSettledField(pose);
  const value = field.published ? settledRadiance(field, owner, p, n) : null;
  const passed =
    !!value &&
    value.every((x, k) => Number.isFinite(x) && Math.abs(x - ref.reference[k]) <= 5 * ref.standardError[k]);
  return {
    sceneHash: ref.sceneHash,
    p,
    n,
    paths: ref.paths,
    reference: ref.reference,
    standardError: ref.standardError,
    value,
    passed,
    reason: field.reason,
  };
});
assert(results.length > 0);
console.log(JSON.stringify({ oracle: path, results }, null, 2));
if (!results.every((r) => r.passed)) process.exitCode = 1;
