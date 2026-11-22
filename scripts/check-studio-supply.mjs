// Independent verification of the source split in the full equilibrium.
// A deposit is classified by the physical trace that receives the lamp.
// The complete continuation stays enabled after any visit to the exterior.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { buildRoom, START_CAMERA } from '../src/room.js';
import { referenceGeometry, dot, scale, advance } from './reference-geometry.mjs';
import { studioStudies, sceneHash } from './studio-response-file.mjs';

const zeros = () => [0, 0, 0];
function observation(room, ref, initial, paths, seed) {
  const shapes = [...room.rectangles, ...room.roundedBoxes],
    exterior = shapes.findIndex((s) => s.id === 'exterior-wall');
  const random = () => {
    seed ^= seed << 13;
    seed ^= seed >>> 17;
    seed ^= seed << 5;
    return ((seed >>> 0) + 0.5) / 4294967296;
  };
  const names = ['exterior', 'other', 'total'],
    moments = () => names.map(() => [zeros(), zeros()]);
  const stats = moments(),
    groups = initial.length,
    strata = new Map();
  for (const start of initial) {
    const group = moments();
    for (let j = 0; j < paths; j++) {
      let { id, p, f, side } = start;
      const w = [1, 1, 1],
        e = [zeros(), zeros()];
      while (f) {
        for (let k = 0; k < 3; k++) w[k] *= f.color[k];
        // Survival is independent of subsequent deposits and preserves each channel.
        const survival = Math.min(0.95, Math.max(...f.color));
        if (random() >= survival) break;
        for (let k = 0; k < 3; k++) w[k] /= survival;
        const s = random(),
          t = 2 * Math.PI * random(),
          r = Math.sqrt(s);
        const d = advance(
          advance(scale(f.tangent, r * Math.cos(t)), f.bitangent, r * Math.sin(t)),
          f.normal,
          side * Math.sqrt(1 - s),
        );
        const [hit, dist, next] = ref.trace(p, d, id);
        if (hit < 0) break;
        id = hit;
        f = next;
        side = dot(f.normal, d) < 0 ? 1 : -1;
        p = advance(p, d, dist);
        const toLamp = room.lightPosition.map((x, k) => x - p[k]),
          h = side * dot(f.normal, toLamp);
        const lamp =
          h > 0 && room.lampRGB.some(Boolean) && !ref.trace(p, toLamp, id, true)
            ? h / dot(toLamp, toLamp) ** 1.5
            : 0;
        const local = p.map((x, k) => x - shapes[id].center[k]);
        const source = e[id === exterior ? 0 : 1];
        for (let k = 0; k < 3; k++) {
          const emit = (shapes[id].emission ?? []).reduce(
            (v, term) => v + term.rgb[k] * term.powers.reduce((g, b, i) => g * local[i] ** b, 1),
            0,
          );
          source[k] += w[k] * (emit + f.color[k] * room.lampRGB[k] * lamp);
        }
      }
      e.push(e[0].map((v, k) => v + e[1][k]));
      for (let a = 0; a < 3; a++)
        for (let k = 0; k < 3; k++) {
          group[a][0][k] += e[a][k];
          group[a][1][k] += e[a][k] ** 2;
        }
    }
    const key = shapes[start.id]?.id ?? '(escape)';
    if (!strata.has(key)) strata.set(key, { count: 0, stats: moments() });
    const byOwner = strata.get(key);
    byOwner.count++;
    for (let a = 0; a < 3; a++)
      for (let k = 0; k < 3; k++) {
        const mean = group[a][0][k] / paths,
          variance = Math.max(0, group[a][1][k] / paths - mean ** 2) / (paths - 1);
        for (const target of [stats, byOwner.stats]) {
          target[a][0][k] += mean;
          target[a][1][k] += variance;
        }
      }
  }
  const summarize = (moments, n) =>
    Object.fromEntries(
      names.map((name, i) => [
        name,
        { mean: scale(moments[i][0], 1 / n), se: moments[i][1].map((v) => Math.sqrt(v) / n) },
      ]),
    );
  return {
    positions: groups,
    pathsPerPosition: paths,
    ...summarize(stats, groups),
    byVisibleOwner: Object.fromEntries(
      [...strata].map(([key, g]) => [key, { positions: g.count, ...summarize(g.stats, g.count) }]),
    ),
  };
}
const papers = JSON.parse(readFileSync('benchmarks/studio-paper-points.json'));
const losses = JSON.parse(readFileSync('benchmarks/studio-loss.json')).studies;
const studies = [];
for (const [i, [study, edits]] of studioStudies.entries()) {
  const room = buildRoom(edits),
    ref = referenceGeometry(room),
    signature = sceneHash(room);
  const image = JSON.parse(readFileSync('benchmarks/' + study + '-response.json')),
    paper = papers[i];
  assert.equal(paper.sceneHash, signature);
  const w = image.width,
    h = image.height,
    camera = START_CAMERA;
  const sx = Math.sin(camera.yaw),
    cx = Math.cos(camera.yaw),
    sy = Math.sin(camera.pitch),
    cy = Math.cos(camera.pitch);
  const step = (2 * Math.tan(camera.fov / 2)) / h,
    dx = scale([cx, 0, sx], step),
    dy = scale([-sx * sy, cy, cx * sy], step);
  const pixels = [];
  for (let y = 0; y < h; y++)
    for (let x = 0; x < w; x++) {
      const d = advance(advance([sx * cy, sy, -cx * cy], dx, x + 0.5 - w / 2), dy, h / 2 - 0.5 - y);
      const [id, dist, f] = ref.trace(camera.position, d, -1);
      pixels.push({
        id,
        p: f ? advance(camera.position, d, dist) : null,
        f,
        side: f && dot(f.normal, d) < 0 ? 1 : -1,
      });
    }
  const id = room.rectangles.findIndex((s) => s.id === 'print-paper'),
    f = ref.faces[id];
  const hidden = observation(
    room,
    ref,
    [{ id, p: f.center, f, side: -1 }],
    i === 0 ? 1048576 : 262144,
    0x3a8719 + i,
  );
  const view = observation(room, ref, pixels, i === 0 ? 32 : 16, 0x2a03fe + i);
  for (const [measured, target, se] of [
    [hidden, paper.reference, paper.standardError],
    [view, image.referenceReflected, image.referenceStandardError],
  ]) {
    assert(
      measured.total.mean.every(
        (x, k) => Math.abs(x - target[k]) <= 6 * Math.hypot(se[k], measured.total.se[k]),
      ),
    );
    assert(
      measured.total.mean.every(
        (x, k) => Math.abs(x - measured.other.mean[k] - measured.exterior.mean[k]) < 2e-12,
      ),
    );
  }
  if (study === 'ceiling') assert(hidden.exterior.mean.concat(view.exterior.mean).every((v) => v === 0));
  delete hidden.byVisibleOwner;
  studies.push({
    study,
    sceneHash: signature,
    hidden,
    image: { width: w, height: h, ...view },
    independentPaper: paper.reference,
    independentRoom: image.referenceReflected,
    comparisonPaper: losses[i].paper.value,
    comparisonRoom: image.meanReflected,
  });
}
console.log(
  JSON.stringify(
    {
      scope:
        'Independent all-order reflected radiance with each physical supply deposit attributed to its original illuminated owner. Paired totals use complete paths. Camera measurements only verify.',
      studies,
    },
    null,
    2,
  ),
);
