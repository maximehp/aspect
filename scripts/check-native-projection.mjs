// Independently intersect finite segments with the original sheet and rounded
// core equations. Compare ownership near a silhouette and sub-ulp depth ties.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { projectSurfaces } from '../src/projected-surfaces.js';
import { compileIncidence } from '../src/optical-incidence.js';
import { Scanlines } from '../src/fillet-transport.js';
import { roundedBox } from '../src/rounded-box.js';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { firstBlocker } from './reference-segment.mjs';
import { studioStudies } from './studio-response-file.mjs';
import { exact, addQ, mulQ } from '../src/authored-scalar.js';
const axes = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ],
  grey = [0.5, 0.5, 0.5];
const sphere = roundedBox('emitter', [0, 0, 0], axes, [3, 3, 3], 3, grey);
const g = compileIncidence([sphere]),
  step = 2 ** -51;
const tangent = projectSurfaces(g, [0, 0, 5], [3 - step, 0, -4], [step, 0, 0], [0, 1, 0], 3, 1);
assert.deepEqual([...tangent.data], [0, 1]);
assert.deepEqual(tangent.surfaceAt(1, 0, 0), { p: [2.4, 0, 1.8], n: [0.8, 0, 0.6] });
assert.throws(() => projectSurfaces(g, [0, 0, 0], [0, 0, 1], axes[0], axes[1], 1, 1), /inside material/);
const sheet = (z) => ({ id: 'sheet', center: [0, 0, z], axisU: axes[0], axisV: axes[1], color: grey });
const camera = { position: [0, 0, 2 ** 60], yaw: 0, pitch: 0, fov: 1 };
const scan = new Scanlines(
  new WebAssembly.Module(readFileSync(new URL('../src/fillet-kernel.wasm', import.meta.url))),
);
function winner(shapes) {
  scan.prepare({ shapes });
  const f = scan.render(camera, 1, 1);
  assert.equal(f.runs.length, 4);
  return f.runs[3];
}
assert.equal(winner([sheet(0), sheet(1)]), 1);
assert.equal(winner([sphere, sheet(3 + 2 ** -51)]), 1);
assert.equal(winner([sphere, sheet(3 - 2 ** -51)]), 0);
assert.equal(winner([sphere, sheet(3)]), 0);
const close = projectSurfaces(
  compileIncidence([sheet(2 ** -50)]),
  [0, 0, 0],
  [0, 0, 1],
  axes[0],
  axes[1],
  1,
  1,
);
assert.deepEqual(close.surfaceAt(0, 0, 0).p, [0, 0, 2 ** -50]);
// A regular eye can see a sheet exactly edge-on. Geometry retains the hit.
// Without a directional boundary law the view cannot assign its two-sided colour.
const edge = projectSurfaces(
  compileIncidence([sheet(0)]),
  [-2, 0, 0],
  [1, 0, 0],
  [0, 0.25, 0],
  [0, 0, 0.25],
  5,
  2,
);
assert.deepEqual([...edge.data], [0, 4, 0, -1]);
assert.throws(() => edge.surfaceAt(0, 0, 0), /no unique/);
const counts = [];
for (const [name, edits] of studioStudies) {
  const pose = sceneGeometry(buildRoom(edits)),
    solids = pose.shapes.filter((s) => s.axes),
    G = compileIncidence(solids);
  let tests = 0,
    hits = 0,
    nonplanar = 0,
    checks = 0,
    worst = 0;
  for (const [k, s] of solids.entries()) {
    const eye = [s.center[0] + 0.4, s.center[1] + 0.15, s.center[2] + 2.2];
    const width = 21,
      height = 17,
      base = [-0.62, -0.35, -1],
      dx = [0.025, 0, 0],
      dy = [0, 0.04, 0];
    const view = projectSurfaces([G[k]], eye, base, dx, dy, width, height);
    for (let y = 0; y < height; y++)
      for (let x = 0; x < width; x++) {
        const d = base.map((v, i) =>
          addQ(exact(v), addQ(mulQ(exact(x), exact(dx[i])), mulQ(exact(y), exact(dy[i])))),
        );
        const end = eye.map((v, i) => addQ(exact(v), mulQ(exact(100), d[i])));
        const yes = firstBlocker([G[k]], eye, end, -1, -1) >= 0;
        assert.equal(x >= view.data[2 * y] && x <= view.data[2 * y + 1], yes);
        tests++;
        if (yes) {
          hits++;
          const { p, n } = view.surfaceAt(x, y, 0);
          assert(Math.abs(Math.hypot(...n) - 1) < 3e-16);
          const local = s.axes.map((a) => a.reduce((v, z, j) => v + z * (p[j] - s.center[j]), 0));
          const dist = local.map((v, i) => Math.max(0, Math.abs(v) - (s.halfSize[i] - s.radius)));
          if (dist.filter((v) => v > 1e-13).length > 1) nonplanar++;
          const err = Math.abs(Math.hypot(...dist) - s.radius);
          worst = Math.max(worst, err);
          assert(err < 3e-14);
          checks++;
        }
      }
  }
  counts.push({
    name,
    solidOwners: solids.length,
    segmentComparisons: tests,
    covered: hits,
    curvedFeaturePoints: nonplanar,
    depthAndNormalChecks: checks,
    maxNativeDistanceError: worst,
  });
}
console.log(
  JSON.stringify(
    {
      exactTangent: tangent.surfaceAt(1, 0, 0),
      nearerThanOneDepthUlp: true,
      subNanometreCameraGap: true,
      edgeOnProjection: [...edge.data],
      counts,
    },
    null,
    2,
  ),
);
