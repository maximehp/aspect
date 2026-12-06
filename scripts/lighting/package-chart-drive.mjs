// Commission a bounded input side, selected by the largest measured
// nominal contribution to the captured material supply. The side identity in the asset
// always belongs to the authenticated donor and terminal registrations.
import { serialize } from 'node:v8';
import { brotliCompressSync, constants, gunzipSync } from 'node:zlib';
import { readFileSync, writeFileSync, renameSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { limestoneStudio } from '../../src/mixed/interiors.js';
import { geometry } from '../../src/mixed/geometry.js';
import { loadExteriorBasis } from './exterior-basis-file.mjs';
import { sceneHash } from '../studio-response-file.mjs';
import { readNominalDonors } from './nominal-donors.mjs';
import { facingChartRegistration } from './straight-chart-drive.mjs';
import { collectChartWeights } from './floor-transfer-weights.mjs';
import { chartVersion } from './read-chart-drive.mjs';
const start = performance.now(),
  room = process.argv[2] ? JSON.parse(readFileSync(process.argv[2])) : limestoneStudio();
const assets = new URL('../../assets/lighting/', import.meta.url);
const packet = JSON.parse(gunzipSync(readFileSync(new URL(sceneHash(room) + '.json.gz', assets))));
const { base, commission } = loadExteriorBasis(room, geometry(room), 1024, 1949);
const mass = new Map();
for (const [, r] of commission)
  for (let j = 0; j < r.sides.length; j += 6) {
    const id = r.sides[j],
      s = base.g.shapes[id >> 1];
    if (!s.vertices || s.profile || s.nd !== 1) continue;
    mass.set(id, (mass.get(id) ?? 0) + Math.max(...r.sides.subarray(j + 3, j + 6)));
  }
const [side] = [...mass].sort((a, b) => b[1] - a[1])[0];
const donor = await readNominalDonors(packet.field, packet.stats.coordinates, packet.stats.terms);
const body = base.g.shapes[side >> 1],
  straight = facingChartRegistration(base, body, side % 2, 1024, 1949);
const data = collectChartWeights(donor, base, body, side % 2, new Map(commission), straight);
data.counts.straight = straight?.stats;
const payload = serialize({ ...data, format: chartVersion(), field: packet.field, donor: donor.digest });
const packed = brotliCompressSync(payload, { params: { [constants.BROTLI_PARAM_QUALITY]: 2 } });
const file = new URL(packet.field + '.chart-drive.br', assets),
  tmp = new URL(file.href + '.' + process.pid + '.tmp');
writeFileSync(tmp, Buffer.concat([createHash('sha256').update(packed).digest(), packed]));
renameSync(tmp, file);
console.log(
  JSON.stringify({
    side,
    body: base.g.shapes[side >> 1].name,
    counts: data.counts,
    ranking: [...mass].sort((a, b) => b[1] - a[1]).slice(0, 5),
    audit: data.audit,
    bytes: packed.length + 32,
    plain: payload.length,
    ms: performance.now() - start,
    rss: process.resourceUsage().maxRSS * 1024,
  }),
);
