import { usesDirectionalTransport } from './mixed/support.js';
// The exact-only viewer and the ordinary room share this field compiler and its publication checks.
export function sameValue(a, b) {
  if (Object.is(a, b)) return true;
  if (!a || !b || typeof a !== 'object' || typeof b !== 'object') return false;
  const keys = Object.keys(a);
  return (
    keys.length === Object.keys(b).length && keys.every((k) => Object.hasOwn(b, k) && sameValue(a[k], b[k]))
  );
}
export class PhysicalRenderer {
  constructor(target) {
    this.target = target;
    this.ctx = null;
    this.startWorker();
  }
  get canvas() {
    return this.ctx?.canvas ?? (this.target.localName === 'canvas' ? this.target : null);
  }
  present(data, [width, height]) {
    if (!data.published) {
      if (this.ctx) {
        const canvas = this.ctx.canvas;
        if (canvas === this.target) canvas.width = 0;
        else canvas.remove();
        this.ctx = null;
      }
      return;
    }
    const canvas = this.canvas ?? this.target.ownerDocument.createElement('canvas');
    if (canvas.width !== width) canvas.width = width;
    if (canvas.height !== height) canvas.height = height;
    this.ctx ??= canvas.getContext('2d', { alpha: false });
    if (!this.ctx) throw Error('Canvas 2D is unavailable');
    this.ctx.putImageData(new ImageData(data.data, width, height), 0, 0);
    if (canvas !== this.target && canvas.parentNode !== this.target) this.target.append(canvas);
  }
  startWorker() {
    this.worker = new Worker(new URL('./physical-worker.js', import.meta.url), { type: 'module' });
    const worker = this.worker;
    this.worker.onmessage = ({ data }) => {
      if (this.worker !== worker) return;
      const job = this.job;
      if (!job) return;
      this.job = null;
      if (data.error) {
        this.present({ published: false }, job.size);
        this.target.dataset.published = 'false';
        this.scene = null;
        job.reject(Error(data.error));
        return;
      }
      try {
        const start = performance.now();
        this.present(data, job.size);
        data.canvasMs = performance.now() - start;
      } catch (error) {
        job.reject(error);
        return;
      }
      this.target.dataset.published = String(data.published);
      this.target.dataset.lightWork = JSON.stringify(data.work);
      delete data.data;
      job.resolve(data);
    };
    this.worker.onerror = (event) => {
      if (this.worker !== worker) return;
      this.scene = null;
      this.job?.reject(Error(event.message));
      this.job = null;
    };
  }
  render(scene, camera, size) {
    if (this.job) throw Error('A frame is already being evaluated');
    if (usesDirectionalTransport(scene)) {
      this.present({published:false}, size);
      this.target.dataset.published='false';
      return Promise.resolve({published:false,reason:'Mixed directional and volume transfer requires the approximate field.',
        compileMs:0,work:{sceneCompilations:0,transferIntegrations:0,equilibriumSolves:0}});
    }
    return new Promise((resolve, reject) => {
      this.job = { size, resolve, reject };
      const physical = {
        rectangles: scene.rectangles,
        roundedBoxes: scene.roundedBoxes,
        lightPosition: scene.lightPosition,
        lampRGB: scene.lampRGB,
        maxRadianceError: scene.maxRadianceError,
      };
      const changed = !sameValue(this.scene, physical);
      if (changed) {
        this.present({ published: false }, size);
        this.target.dataset.published = 'false';
        this.scene = structuredClone(physical);
      }
      this.worker.postMessage({ scene: changed ? this.scene : null, camera, size });
    });
  }
  interrupt() {
    if (!this.job) return;
    this.dispose();
    this.startWorker();
  }
  dispose() {
    this.worker.terminate();
    this.worker = null;
    this.scene = null;
    this.job?.reject(new DOMException('Frame interrupted', 'AbortError'));
    this.job = null;
  }
}
