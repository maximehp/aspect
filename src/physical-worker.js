import { lightWork as work, presentation } from './light-work.js';
import { Scanlines } from './fillet-transport.js';
import { sceneGeometry } from './cpu-geometry.js';
import { createSettledCompiler } from './settled-field.js';
import { rasterize } from './field-raster.js';
const prepare = createSettledCompiler();
let scan, field;
self.onmessage = async ({ data: job }) => {
  try {
    const start = performance.now();
    const before = { ...work };
    if (job.scene) {
      const pose = sceneGeometry(job.scene);
      field = prepare({ ...pose, maxRadianceError: job.scene.maxRadianceError });
      if (field.published) {
        if (!scan) {
          const url = new URL('./fillet-kernel.wasm', import.meta.url);
          scan = new Scanlines(await WebAssembly.compileStreaming(fetch(url)));
        }
        scan.prepare(pose,field.incidence);
      }
    }
    const compiled = performance.now();
    const counts = () => Object.fromEntries(Object.keys(work).map((k) => [k, work[k] - before[k]]));
    if (!field.published) {
      self.postMessage({
        published: false,
        reason: field.reason,
        unresolvedSides: field.unresolvedSides,
        settledComponents: field.settledComponents,
        work: counts(),
        compileMs: compiled - start,
      });
      return;
    }
    const [width, height] = job.size;
    const frame = presentation(() => scan.render(job.camera, width, height));
    const projected = performance.now();
    const image = presentation(() => rasterize(field, frame, width, height));
    self.postMessage(
      {
        ...image,
        published: true,
        certificate: field.certificate,
        compileMs: compiled - start,
        viewMs: projected - compiled,
        outputMs: performance.now() - projected,
        runs: frame.runs.length / 4,
        work: counts(),
      },
      [image.data.buffer],
    );
  } catch (error) {
    self.postMessage({ error: error.stack || error.message });
  }
};
