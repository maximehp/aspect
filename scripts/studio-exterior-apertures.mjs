// Benchmark fixtures select the hub and receiver probes. The same physical
// aperture routine accepts any authored source and arbitrary surface position.
import { readFileSync } from 'node:fs';
import { buildRoom } from '../src/room.js';
import { sceneGeometry, cross, unit, dot, sub } from '../src/cpu-geometry.js';
import { exact as q, addQ, mulQ, roundedNumber } from '../src/authored-scalar.js';
import { supportForm } from '../src/shape-support.js';
import { compileIncidence } from '../src/optical-incidence.js';
import { prepareMovingAperture } from '../research/lighting/moving-aperture.js';
import { point, dot as homogeneousDot } from '../src/projective-geometry.js';
import { sceneHash, studioStudies } from './studio-response-file.mjs';
import { referenceGeometry } from './reference-geometry.mjs';

const [name, hub, sourceSign, referenceFile] = process.argv.slice(2);
const room = buildRoom(studioStudies.find(([s]) => s === name)[1]),
  pose = sceneGeometry(room);
const many = hub.startsWith('[');
const sources = (many ? JSON.parse(hub) : [[hub, Number(sourceSign)]]).map(([owner, side]) => {
  const i = pose.shapes.findIndex((s) => s.id === owner),
    s = pose.shapes[i];
  return { owner, side, i, s, n: unit(cross(s.axisU, s.axisV)).map((x) => x * side) };
});
const chosen = sources[many && referenceFile ? Number(sourceSign) : 0],
  { i: xi, s: source } = chosen;
if (!source || source.axes) throw Error('The probe requires a planar source');
const xn = chosen.n;
const probes = [];
for (const [i, s] of pose.shapes.entries()) {
  for (const side of [-1, 1]) {
    const n = s.axes ? [0, 0, side] : unit(cross(s.axisU, s.axisV)).map((z) => z * side);
    const p = s.axes ? s.center.map((x, k) => x + n[k] * s.halfSize[2]) : s.center;
    probes.push({ owner: s.id, index: i, side: s.axes ? 1 : side, normal: n, p, color: s.color });
  }
}
if (many) {
  const fmt = (v) => v.n + '/' + v.d;
  for (const [i, s] of pose.shapes.entries())
    if (s.axes) {
      const f = supportForm(s);
      // Independent rational points on a cylinder band and a spherical corner.
      // Interior components of the fillet use exact authored covectors.
      for (const dir of [
        [-3, 4, 0],
        [-2, 1, 2],
        [3, -4, 0],
        [2, -1, -2],
      ]) {
        const length = Math.hypot(...dir);
        const norms = dir.map((x) => q(x + '/' + length));
        const local = norms.map((r, k) => addQ(mulQ(q(Math.sign(dir[k])), f.core[k]), mulQ(f.radius, r)));
        const p = f.center.map((x, k) => local.reduce((z, v, j) => addQ(z, mulQ(v, f.dual[j][k])), x));
        const n = f.center.map((_, k) => norms.reduce((z, v, j) => addQ(z, mulQ(v, q(s.axes[j][k]))), q(0)));
        probes.push({
          owner: s.id,
          index: i,
          side: 1,
          normal: n.map(fmt),
          p: p.map(fmt),
          native: true,
          color: s.color,
        });
      }
    }
}
if (name === 'studio') {
  const jump = JSON.parse(
    readFileSync(new URL('../benchmarks/studio-jumps.json', import.meta.url)),
  )[0].witnesses.find((r) => r.surface === 'floor');
  const i = pose.shapes.findIndex((s) => s.id === jump.surface),
    s = pose.shapes[i];
  for (const shift of [-0.01, -0.0001, 0, 0.0001, 0.01])
    probes.push({
      owner: s.id,
      index: i,
      normal: [0, 1, 0],
      p: jump.point.map((x, k) => x + (k === 0 ? shift : 0)),
      side: 1,
      color: s.color,
      floorOffset: shift,
    });
}
if (referenceFile) {
  // Independent native segment intersections and an independent field solve.
  // The binary file contains world positions plus verification-only red radiance.
  const file = readFileSync(referenceFile),
    points = new Float64Array(file.buffer, file.byteOffset, file.length / 8);
  const ref = referenceGeometry(room);
  for (const p of probes) {
    const idx = pose.authoredToSurface.indexOf(p.index),
      pos = p.p.map((x) => roundedNumber(q(x))),
      normal = unit(p.normal.map((x) => roundedNumber(q(x))));
    p.blocks = Array(8).fill(0);
    for (let j = 0; j < points.length; j += 4) {
      const d = sub(points.subarray(j, j + 3), pos),
        h = dot(d, normal),
        s = -dot(d, xn),
        d2 = dot(d, d);
      if (h <= 0 || s <= 0 || p.index === xi || ref.trace(pos, d, idx, true)) continue;
      const block = Math.floor((j * 8) / points.length);
      p.blocks[block] += (h * s * points[j + 3]) / (Math.PI * d2 * d2);
    }
    const area = 4 * Math.hypot(...cross(source.axisU, source.axisV));
    p.blocks = p.blocks.map((x) => (x * p.color[0] * area) / (points.length / 32));
  }
  console.log(JSON.stringify(probes));
} else {
  const g = compileIncidence(pose.shapes),
    prepared = new Map();
  for (const rec of probes) {
    if (!prepared.has(rec.index))
      prepared.set(
        rec.index,
        sources.map(({ i }) => prepareMovingAperture(pose.shapes, g, rec.index, i)),
      );
    const eye = point(rec.p);
    const ports = sources.map(({ i, side }, j) =>
      homogeneousDot(g[i].sheet.support, eye) * BigInt(side) > 0n
        ? prepared.get(rec.index)[j].visibleCells(rec.p, rec.normal)
        : [],
    );
    if (many) rec.ports = ports;
    else rec.cells = ports[0];
  }
  console.log(
    JSON.stringify(
      {
        name,
        sceneHash: sceneHash(room),
        solids: g.map((x) =>
          x.solid ? { rows: x.solid.rows, core: x.solid.core, radius: x.solid.radius } : null,
        ),
        receivers: probes,
      },
      (_, v) => (typeof v === 'bigint' ? String(v) : v),
    ),
  );
}
