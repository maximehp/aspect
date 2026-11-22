import { assertPublished, settledRadiance } from './settled-field.js';
import { exact } from './authored-scalar.js';
// For each half-code find the first binary64 radiance that rounds upward.
// Reinhard and the inverse sRGB power admit integer comparisons at each cut.
const bits = new DataView(new ArrayBuffer(8));
function next(x, step) {
  bits.setFloat64(0, x);
  bits.setBigUint64(0, bits.getBigUint64(0) + step);
  return bits.getFloat64(0);
}
const transitions = Array.from({ length: 255 }, (_, k) => {
  const a = BigInt(2 * k + 1),
    b = 510n,
    u = Number(a) / 510;
  const linear = a * 100n * 10n ** 7n <= b * 1292n * 31308n;
  const n = (1000n * a + 55n * b) ** 12n,
    d = (1055n * b) ** 12n;
  function above(x) {
    const q = exact(x),
      w = q.d + q.n;
    return linear ? 1292n * q.n * b >= 100n * w * a : q.n ** 5n * d >= w ** 5n * n;
  }
  const s = linear ? u / 12.92 : ((u + 0.055) / 1.055) ** 2.4;
  let x = s / (1 - s);
  while (!above(x)) x = next(x, 1n);
  while (above(next(x, -1n))) x = next(x, -1n);
  return x;
});
export function encode(value) {
  if (!Number.isFinite(value) || value < 0) throw RangeError('Invalid radiance during display');
  let lo = 0,
    hi = transitions.length;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (value >= transitions[mid]) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}
export function rasterize(field, frame, width, height) {
  assertPublished(field);
  const data = new Uint8ClampedArray(width * height * 4);
  for (let a = 3; a < data.length; a += 4) data[a] = 255;
  let covered = 0;
  const { runs, surfaceAt } = frame;
  for (let j = 0; j < runs.length; j += 4) {
    const end = runs[j + 1],
      y = runs[j + 2],
      id = runs[j + 3];
    if (id < 0) continue;
    const traces = field.sides[id],
      constant = traces[0].constant;
    const uniform = constant && traces.every((t) => t.constant?.every((x, k) => x === constant[k]));
    const uniformColor = uniform ? constant.map(encode) : null;
    for (let x = runs[j]; x < end; x++) {
      let color = uniformColor;
      if (!uniform) {
        const { p, n, side, extension } = surfaceAt(x, y, id, true);
        color = settledRadiance(field, id, p, n, side, extension, encode);
      }
      covered++;
      const offset = 4 * ((height - 1 - y) * width + x);
      for (let k = 0; k < 3; k++) data[offset + k] = color[k];
    }
  }
  return { data, covered, settled: covered };
}
