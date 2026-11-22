// Compare the offline spatial research field with the independent whole-room reference.
import { readFileSync, writeFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { gzipSync, gunzipSync } from 'node:zlib';
import { basename, dirname, join } from 'node:path';
import { buildRoom, START_CAMERA } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { prepareSettledField, settledRadiance } from '../src/settled-field.js';
import { presentation } from '../src/light-work.js';
import { compileSurfaceLight } from '../research/lighting/compile-surface-light.js';
import { surfaceLight } from '../research/lighting/surface-light.js';
import { Scanlines } from '../src/fillet-transport.js';
import { referenceGeometry, dot, scale, advance } from './reference-geometry.mjs';

import { benchmarkGeometry, loadCavityResponse, recordedCavityPath } from './studio-response-file.mjs';
const publishedCheck = process.argv.includes('--published');
const cavityFlag = process.argv.indexOf('--cavity');
const width = Number(process.argv[2] ?? 160),
  height = Math.round((width * 9) / 16),
  paths = Number(process.argv[3] ?? 64);
const edits = JSON.parse(process.argv[4] ?? '{"slats":1}'),
  room = buildRoom(edits),
  pose = sceneGeometry(room),
  cavityFile = cavityFlag >= 0 ? process.argv[cavityFlag + 1] : recordedCavityPath(room),
  field = publishedCheck
    ? prepareSettledField(pose)
    : compileSurfaceLight(pose, undefined, cavityFile ? loadCavityResponse(cavityFile, room) : undefined);
if (publishedCheck && !field.published) {
  console.log(
    JSON.stringify(
      {
        edits,
        width,
        height,
        published: false,
        passed: false,
        reason: field.reason,
        unresolvedSides: field.unresolvedSides,
        covered: 0,
        measuredPhysicalImage: false,
      },
      null,
      2,
    ),
  );
  process.exit(1);
}
const priorFlag = process.argv.indexOf('--reference');
const prior = priorFlag < 0 ? null : JSON.parse(readFileSync(process.argv[priorFlag + 1], 'utf8'));
if (
  prior &&
  (prior.width !== width ||
    prior.height !== height ||
    prior.paths !== paths ||
    JSON.stringify(prior.edits) !== JSON.stringify(edits))
)
  throw Error('Reference pose, resolution or path count differs');
const { trace } = referenceGeometry(room),
  shapes = [...room.rectangles, ...room.roundedBoxes],
  camera = START_CAMERA;
const scan = new Scanlines(
  new WebAssembly.Module(readFileSync(new URL('../src/fillet-kernel.wasm', import.meta.url))),
);
scan.prepare(pose);
const view = scan.render(camera, width, height),
  ids = new Int32Array(width * height).fill(-1);
for (let i = 0; i < view.runs.length; i += 4) {
  const [start, end, y, owner] = view.runs.subarray(i, i + 4),
    offset = (height - 1 - y) * width;
  ids.fill(owner, offset + start, offset + end);
}
let cameraMismatches = 0,
  maxPositionDifference = 0,
  maxNormalDifference = 0;
const upperMean = [0, 0, 0];
const signature = createHash('sha256')
  .update(
    JSON.stringify([benchmarkGeometry(room), camera, width, height, paths, 243167231, 'diffuse-rgb-v1']),
  )
  .digest('hex');
if (prior?.signature && prior.signature !== signature)
  throw Error('Physical geometry or reference signature changed');
const exportFlag = process.argv.indexOf('--save-reference'),
  outputRaster = exportFlag < 0 ? null : process.argv[exportFlag + 1];
if (prior && outputRaster) throw Error('Generate a new physical reference to save its raster');
let raster = null;
if (prior?.referenceRaster) {
  const raw = readFileSync(join(dirname(process.argv[priorFlag + 1]), prior.referenceRaster.file));
  if (createHash('sha256').update(raw).digest('hex') !== prior.referenceRaster.sha256)
    throw Error('Reference raster checksum differs');
  raster = gunzipSync(raw);
  if (raster.length !== width * height * 24) throw Error('Unexpected reference raster dimensions');
} else if (outputRaster) raster = Buffer.alloc(width * height * 24);
const squared = [0, 0, 0],
  noise = [0, 0, 0],
  absolute = [0, 0, 0],
  worst = [null, null, null];
// Independent evaluation of the authored law at an actual path vertex.
function emitted(id, p) {
  const s = shapes[id],
    rgb = [0, 0, 0];
  for (const t of s.emission ?? []) {
    const v =
      (p[0] - s.center[0]) ** t.powers[0] *
      (p[1] - s.center[1]) ** t.powers[1] *
      (p[2] - s.center[2]) ** t.powers[2];
    for (let c = 0; c < 3; c++) rgb[c] += v * t.rgb[c];
  }
  return rgb;
}
const zero = [0, 0, 0],
  lampOn = room.lampRGB.some((v) => v !== 0);
const sx = Math.sin(camera.yaw),
  cx = Math.cos(camera.yaw),
  sy = Math.sin(camera.pitch),
  cy = Math.cos(camera.pitch);
const step = (2 * Math.tan(camera.fov / 2)) / height,
  dx = scale([cx, 0, sx], step),
  dy = scale([-sx * sy, cy, cx * sy], step);
let state = 243167231;
function rand() {
  state ^= state << 13;
  state ^= state >>> 17;
  state ^= state << 5;
  return ((state >>> 0) + 0.5) / 4294967296;
}
function direct(id, p, f, sign) {
  const l = room.lightPosition.map((x, k) => x - p[k]),
    r2 = dot(l, l),
    cos = dot(f.normal, l) * sign;
  return cos > 0 && !trace(p, l, id, true) ? cos / (r2 * Math.sqrt(r2)) : 0;
}
const files = Array.from({ length: 4 }, () => Buffer.alloc(width * height * 3)),
  stats = new Map();
const encode = (x) => {
  const v = Math.max(0, x) / (1 + Math.max(0, x));
  return Math.round(255 * (v <= 0.0031308 ? 12.92 * v : 1.055 * v ** (1 / 2.4) - 0.055));
};
let settled = 0,
  covered = 0,
  inverted = 0;
const lowerViolations = [0, 0, 0],
  upperViolations = [0, 0, 0],
  directMismatches = [0, 0, 0];
let negativePixels = 0,
  lowest = 0;
function sampleReference(id, p, f, sign, paths) {
  const mc = [0, 0, 0],
    mc2 = [0, 0, 0];
  for (let sample = 0; sample < paths; sample++) {
    let q = p,
      j = id,
      face = f,
      sg = sign;
    const w = [1, 1, 1],
      energy = [0, 0, 0];
    for (let depth = 0; ; depth++) {
      for (let k = 0; k < 3; k++) w[k] *= face.color[k];
      if (depth >= 2) {
        const survival = Math.min(0.95, Math.max(...face.color));
        if (rand() >= survival) break;
        for (let k = 0; k < 3; k++) w[k] /= survival;
      }
      const a = rand(),
        b = 2 * Math.PI * rand(),
        r = Math.sqrt(a),
        v = advance(
          advance(scale(face.tangent, r * Math.cos(b)), face.bitangent, r * Math.sin(b)),
          face.normal,
          sg * Math.sqrt(1 - a),
        );
      const [hit, length, next] = trace(q, v, j);
      if (hit < 0) break;
      q = advance(q, v, length);
      j = hit;
      face = next;
      sg = dot(v, face.normal) < 0 ? 1 : -1;
      const lamp = lampOn ? direct(j, q, face, sg) : 0,
        emission = shapes[j].emission ? emitted(j, q) : zero;
      for (let k = 0; k < 3; k++) energy[k] += w[k] * (face.color[k] * room.lampRGB[k] * lamp + emission[k]);
    }
    for (let k = 0; k < 3; k++) {
      mc[k] += energy[k] / paths;
      mc2[k] += energy[k] ** 2 / paths;
    }
  }
  return [mc, mc2];
}
const outlierChecks = [],
  recheckPaths = 131072;
for (let y = 0; y < height; y++)
  for (let x = 0; x < width; x++) {
    const ray = advance(advance([sx * cy, sy, -cx * cy], dx, x + 0.5 - width / 2), dy, height / 2 - 0.5 - y);
    const [id, t, f] = trace(camera.position, ray, -1);
    const owner = ids[y * width + x];
    if (owner !== (id < 0 ? -1 : pose.authoredToSurface[id])) cameraMismatches++;
    if (id < 0) continue;
    const p = advance(camera.position, ray, t),
      sign = dot(ray, f.normal) < 0 ? 1 : -1,
      directI = direct(id, p, f, sign);
    const cameraPoint = owner >= 0 ? view.surfaceAt(x, height - 1 - y, owner) : null;
    if (owner === pose.authoredToSurface[id]) {
      maxPositionDifference = Math.max(
        maxPositionDifference,
        Math.hypot(...p.map((v, k) => v - cameraPoint.p[k])),
      );
      maxNormalDifference = Math.max(
        maxNormalDifference,
        Math.hypot(...f.normal.map((v, k) => sign * v - cameraPoint.n[k])),
      );
    }
    const visibleEmission = shapes[id].emission ? emitted(id, p) : zero;
    let physical;
    if (publishedCheck) {
      if (!cameraPoint || owner !== pose.authoredToSurface[id])
        throw Error('Projection disagrees with oracle');
      const value = presentation(() => settledRadiance(field, owner, cameraPoint.p, cameraPoint.n));
      const direct = visibleEmission.map((x, k) => x + f.color[k] * room.lampRGB[k] * directI);
      const reflected = value.map((x, k) => x - direct[k]);
      physical = {
        direct,
        lower: value,
        upper: value,
        settled: true,
        indirectLower: reflected,
        indirectUpper: reflected,
      };
    } else {
      const law = (mode) =>
        cameraPoint
          ? surfaceLight(field, owner, cameraPoint.p, cameraPoint.n, mode)
          : { color: zero, settled: true };
      const direct = law('direct').color,
        lower = law('total'),
        upper = law('upper').color;
      physical = {
        direct,
        lower: lower.color,
        upper,
        settled: lower.settled,
        indirectLower: law('indirect').color,
        indirectUpper: upper.map((x, k) => x - direct[k]),
      };
    }
    for (let k = 0; k < 3; k++) upperMean[k] += physical.indirectUpper[k] / (width * height);
    const indirect = physical.indirectLower;
    if (physical.settled) settled++;
    covered++;
    if (indirect.some((v) => v < -1e-10)) negativePixels++;
    lowest = Math.min(lowest, ...indirect);
    const [mc, mc2] = sampleReference(id, p, f, sign, prior ? 0 : paths);
    let outlier = false;
    const label = shapes[id].id;
    let row = stats.get(label);
    if (!row)
      stats.set(
        label,
        (row = {
          pixels: 0,
          model: [0, 0, 0],
          reference: [0, 0, 0],
          variance: [0, 0, 0],
          direct: [0, 0, 0],
          modelDirect: [0, 0, 0],
        }),
      );
    row.pixels++;
    for (let k = 0; k < 3; k++) {
      const i = (y * width + x) * 3 + k,
        d = visibleEmission[k] + f.color[k] * room.lampRGB[k] * directI;
      let variance = Math.max(0, (mc2[k] - mc[k] ** 2) / (paths - 1));
      if (prior && raster) {
        mc[k] = raster.readFloatLE(8 * i);
        variance = raster.readFloatLE(8 * i + 4);
      }
      if (outputRaster) {
        raster.writeFloatLE(mc[k], 8 * i);
        raster.writeFloatLE(variance, 8 * i + 4);
      }
      if (!prior || raster) {
        const delta = indirect[k] - mc[k];
        if (delta > 5 * Math.sqrt(variance) + 1e-8) {
          lowerViolations[k]++;
          outlier = true;
        }
        if (mc[k] - physical.indirectUpper[k] > 5 * Math.sqrt(variance) + 1e-8) {
          upperViolations[k]++;
          outlier = true;
        }
        if (physical.lower[k] > physical.upper[k] + 1e-10 || !Number.isFinite(physical.lower[k])) inverted++;
        if (Math.abs(d - physical.direct[k]) > 1e-8) directMismatches[k]++;
        squared[k] += delta * delta;
        noise[k] += variance;
        absolute[k] += Math.abs(delta);
        if (!worst[k] || Math.abs(delta) > Math.abs(worst[k].difference))
          worst[k] = {
            surface: label,
            pixel: [x, y],
            position: p,
            represented: indirect[k],
            reference: mc[k],
            standardError: Math.sqrt(variance),
            difference: delta,
          };
      }
      for (const [l, v] of [physical.lower[k], mc[k] + d, indirect[k], mc[k]].entries())
        files[l][i] = encode(v);
      row.model[k] += indirect[k];
      row.reference[k] += mc[k];
      row.direct[k] += d;
      row.modelDirect[k] += physical.direct[k];
      row.variance[k] += variance;
    }
    if (prior && outlier) {
      const [mean, second] = sampleReference(id, p, f, sign, recheckPaths);
      const se = mean.map((v, k) => Math.sqrt(Math.max(0, second[k] - v * v) / (recheckPaths - 1)));
      outlierChecks.push({
        x,
        y,
        surface: label,
        original: mc,
        lower: indirect,
        upper: physical.indirectUpper,
        mean,
        se,
        paths: recheckPaths,
        stillOutside: mean.some(
          (v, k) => v + 5 * se[k] + 1e-8 < indirect[k] || v - 5 * se[k] - 1e-8 > physical.indirectUpper[k],
        ),
      });
    }
  }
for (const row of stats.values()) {
  for (const k of ['model', 'reference', 'direct', 'modelDirect']) row[k] = row[k].map((v) => v / row.pixels);
  row.standardError = row.variance.map((v) => Math.sqrt(Math.max(0, v)) / row.pixels);
  delete row.variance;
}
if (prior) {
  if (stats.size !== Object.keys(prior.surfaces).length) throw Error('Reference surface inventory differs');
  for (const [name, row] of stats) {
    const other = prior.surfaces[name];
    if (
      !other ||
      other.pixels !== row.pixels ||
      row.direct.some((v, k) => Math.abs(v - other.direct[k]) > 1e-12)
    )
      throw Error('Reference visibility or direct illumination differs for ' + name);
    row.reference = other.reference;
    row.standardError = other.standardError;
  }
}
const prefix = process.argv[5];
if (prefix && !prefix.startsWith('--'))
  for (const [i, f] of files.entries())
    if (!prior || raster || i % 2 === 0)
      writeFileSync(
        prefix + '-' + i + '.ppm',
        Buffer.concat([Buffer.from('P6\n' + width + ' ' + height + '\n255\n'), f]),
      );
const mean = (key) =>
  [0, 1, 2].map(
    (k) => [...stats.values()].reduce((sum, r) => sum + r.pixels * r[key][k], 0) / (width * height),
  );
const standardError = [0, 1, 2].map(
  (k) =>
    Math.sqrt([...stats.values()].reduce((sum, r) => sum + (r.pixels * r.standardError[k]) ** 2, 0)) /
    (width * height),
);
let referenceRaster = prior?.referenceRaster;
if (outputRaster) {
  const compressed = gzipSync(raster);
  writeFileSync(outputRaster, compressed);
  referenceRaster = {
    file: basename(outputRaster),
    sha256: createHash('sha256').update(compressed).digest('hex'),
    format: 'gzip little-endian float32 reflected mean and variance of mean, interleaved RGB',
  };
}
const pixels = width * height,
  spatialError =
    !prior || raster
      ? {
          meanAbsolute: absolute.map((v) => v / pixels),
          rms: squared.map((v) => Math.sqrt(v / pixels)),
          noiseCorrectedRms: squared.map((v, i) => Math.sqrt(Math.max(0, v - noise[i]) / pixels)),
          worst,
        }
      : undefined;
const passed =
  publishedCheck &&
  covered > 0 &&
  settled === covered &&
  !negativePixels &&
  !cameraMismatches &&
  (!prior || !!raster) &&
  [...stats.values()].every((row) =>
    row.model.every(
      (v, k) => Number.isFinite(v) && Math.abs(v - row.reference[k]) <= 5 * row.standardError[k] + 1e-8,
    ),
  ) &&
  (prior
    ? outlierChecks.every((check) => !check.stillOutside)
    : [...lowerViolations, ...upperViolations].every((v) => !v));
if (publishedCheck && !passed) process.exitCode = 1;
console.log(
  JSON.stringify(
    {
      edits,
      width,
      height,
      paths,
      signature,
      referenceRaster,
      spatialError,
      meanReflected: mean('model'),
      meanUpperReflected: upperMean,
      cameraMismatches,
      maxPositionDifference,
      maxNormalDifference,
      referenceReflected: mean('reference'),
      referenceStandardError: standardError,
      referenceDirect: mean('direct'),
      modelDirect: mean('modelDirect'),
      negativePixels,
      lowest,
      shapes: shapes.length,
      ...(publishedCheck ? { published: true, passed, measuredPhysicalImage: true } : {}),
      interpretation: publishedCheck
        ? 'Published radiance compared with the independent reflected image.'
        : 'Research candidate with an independent image comparison and a whole-boundary L1 imbalance bound.',
      certificate: field.certificate,
      opticalComponents: field.components,
      settled,
      covered,
      inverted,
      outlierChecks,
      lowerViolations,
      upperViolations,
      directMismatches,
      surfaces: Object.fromEntries(stats),
    },
    null,
    2,
  ),
);
