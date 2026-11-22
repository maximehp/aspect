// Timing is downstream of powered-room physical and frozen-view acceptance.
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { motionPose } from '../src/motion-benchmark.js';
import { prepareSettledField } from '../src/settled-field.js';
import { rasterize } from '../src/field-raster.js';
import { Scanlines } from '../src/fillet-transport.js';
import { presentation } from '../src/light-work.js';
const gate = JSON.parse(readFileSync(new URL('../benchmarks/settled-display.json', import.meta.url)));
if (gate.studioAcceptance !== 'passed') {
  console.error('Fresh-pose 4K timing withheld. Powered-room physical and frozen-view acceptance is open.');
  process.exitCode = 1;
} else {
  for (const script of [
    'check-settled-architecture.mjs',
    'check-native-projection.mjs',
    'check-physical-cavity.mjs',
    'check-physical-acceptance.mjs',
    'check-physical-display.mjs',
  ])
    execFileSync(process.execPath, ['scripts/' + script]);
  for (const name of ['studio', 'rotated', 'ceiling', 'blind', 'crowded']) {
    const path = 'benchmarks/' + name + '-response.json',
      r = JSON.parse(readFileSync(path));
    execFileSync(process.execPath, [
      'scripts/check-physical-room.mjs',
      String(r.width),
      String(r.paths),
      JSON.stringify(r.edits),
      '--reference',
      path,
      '--published',
    ]);
  }
  const module = new WebAssembly.Module(readFileSync(new URL('../src/fillet-kernel.wasm', import.meta.url)));
  for (const window of [1, 2, 0])
    for (const tick of [0, 1, 2]) {
      const { scene, camera } = motionPose(tick / 60, 0, window),
        start = performance.now();
      const pose = sceneGeometry(scene),
        field = prepareSettledField(pose);
      if (!field.published) throw Error(field.reason);
      const scan = new Scanlines(module);
      scan.prepare(pose, field.incidence);
      const image = presentation(() =>
        rasterize(field, scan.render(camera, 3840, 2160), 3840, 2160),
      );
      console.log(
        JSON.stringify({
          window,
          tick,
          width: 3840,
          height: 2160,
          covered: image.covered,
          cpuMs: performance.now() - start,
        }),
      );
    }
}
