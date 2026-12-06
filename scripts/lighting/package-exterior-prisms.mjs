// Offline conversion of the read-only nominal observations. No registration.
import { serialize } from 'node:v8';
import { brotliCompressSync, constants } from 'node:zlib';
import { createHash } from 'node:crypto';
import { writeFileSync, renameSync } from 'node:fs';
import { limestoneStudio } from '../../src/mixed/interiors.js';
import { terminalHulls } from './terminal-hulls.mjs';
import { geometry } from '../../src/mixed/geometry.js';
import { loadExteriorBasis } from './exterior-basis-file.mjs';
import { readNominalDonors } from './nominal-donors.mjs';
import { prismURL, prismFormat, commissionPrisms } from './exterior-prisms.mjs';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { sceneHash } from '../studio-response-file.mjs';
const start = performance.now(),
  room = process.argv[2] ? JSON.parse(readFileSync(process.argv[2])) : limestoneStudio();
const p = JSON.parse(
  gunzipSync(readFileSync(new URL('../../assets/lighting/' + sceneHash(room) + '.json.gz', import.meta.url))),
);
const { base } = loadExteriorBasis(room, geometry(room), 1024, 1949),
  data = await readNominalDonors(p.field, p.stats.coordinates, p.stats.terms);
const hull = terminalHulls(p.field, base),
  rows = commissionPrisms(base, hull.rows);
const plain = serialize({
  rows,
  format: prismFormat(),
  field: p.field,
  sourceDigest: hull.sourceDigest,
  donorDigest: data.digest,
});
const bytes = brotliCompressSync(plain, { params: { [constants.BROTLI_PARAM_QUALITY]: 3 } });
const file = prismURL(p.field),
  tmp = new URL(file.href + '.' + process.pid + '.tmp');
writeFileSync(tmp, Buffer.concat([createHash('sha256').update(bytes).digest(), bytes]));
renameSync(tmp, file);
console.log(
  JSON.stringify({
    candidates: rows.length,
    scan: hull.stats,
    bytes: bytes.length + 32,
    decoded: plain.length,
    ms: performance.now() - start,
    rss: process.resourceUsage().maxRSS * 1024,
    registration: globalThis.aspectRegistrationCounts,
  }),
);
