// Store one complete compiled response for immediate static-site startup. All
// other optical inputs still go through the same scene-keyed preparation API.
import { existsSync, mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { gzipSync } from 'node:zlib';
import { buildRoom } from '../../src/room.js';
import { createHash } from 'node:crypto';
import { limestoneStudio, roseCourtyard } from '../../src/mixed/interiors.js';
import { materialRoom } from '../../src/mixed/room.js';
import { sceneHash } from '../studio-response-file.mjs';
const options = process.argv[3] && JSON.parse(process.argv[3]);
const preset = { limestone: limestoneStudio, courtyard: roseCourtyard };
const room = options
  ? (preset[options.interior] ?? materialRoom)(options)
  : buildRoom({ slats: 1, radius: '28e-3', angle: 24 * (Math.PI / 180) });
const scene = sceneHash(room);
// A fresh room with participating air can take longer than fetch's default
// five-minute response-header timeout. Keep this request attached to its solve.
const url = new URL('/api/lighting', process.argv[2] ?? 'http://127.0.0.1:8736');
const { request } = await import(url.protocol === 'https:' ? 'node:https' : 'node:http');
const document = await new Promise((resolve, reject) => {
  const req = request(
    url,
    { method: 'POST', headers: { 'content-type': 'application/json' } },
    (response) => {
      let body = '';
      response.setEncoding('utf8');
      response.on('data', (chunk) => {
        body += chunk;
      });
      response.on('error', reject);
      response.on('end', () => {
        try {
          if (response.statusCode !== 200) throw Error('Preparation failed ' + response.statusCode);
          resolve(JSON.parse(body));
        } catch (error) {
          reject(error);
        }
      });
    },
  );
  req.on('error', reject);
  req.end(JSON.stringify({ scene, room }));
});
if (document.scene !== scene || !document.shader || !document.bank || !document.geo)
  throw Error(document.error ?? 'Incomplete scene');
const geo = Buffer.from(document.geo, 'base64'),
  bank = Buffer.from(document.bank, 'base64');
const identity = createHash('sha256')
  .update(document.program)
  .update(String(document.posedSource ?? 0))
  .update(geo)
  .update(bank)
  .digest('hex');
if (
  createHash('sha256').update(document.shader).digest('hex') !== document.program ||
  identity !== document.field
)
  throw Error('Prepared field identity mismatch');
const folder = new URL('../../assets/lighting/', import.meta.url);
mkdirSync(folder, { recursive: true });
writeFileSync(new URL(scene + '.json.gz', folder), gzipSync(JSON.stringify(document), { level: 9 }));
const index = new URL('index.json', folder),
  entries = existsSync(index) ? JSON.parse(readFileSync(index)) : [];
if (!entries.includes(scene)) writeFileSync(index, JSON.stringify([...entries, scene]) + '\n');
console.log(scene, document.stats);
