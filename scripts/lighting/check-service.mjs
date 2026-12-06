// Run with a Python environment containing NumPy and SciPy on PATH.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { sceneHash } from './compiler.mjs';

const shared = new URL('./response/shared/', import.meta.url);
const read = name => readFileSync(new URL(name, shared));
const requests = Object.entries(JSON.parse(read('fields.json'))).map(([scene, digest]) => {
  const { room } = JSON.parse(gunzipSync(read(digest + '.json.gz')));
  assert.equal(sceneHash(room), scene);
  return { scene, room };
});
assert.ok(requests.length);
const original = requests[0].room;
const room = { ...original, rectangles: original.rectangles.slice(0, 2), roundedBoxes: [] };
const scene = sceneHash(room);
assert.ok(requests.every(request => request.scene !== scene));
requests.push({ room, scene });
const lines = execFileSync(process.execPath, ['service.mjs'], {
  cwd: new URL('.', import.meta.url),
  input: requests.map(request => JSON.stringify(request)).join('\n') + '\n',
  encoding: 'utf8',
  maxBuffer: 64 << 20,
}).trim().split('\n');
assert.equal(lines.length, requests.length);
for (const [i, line] of lines.entries()) {
  const response = JSON.parse(line);
  assert.equal(response.scene, requests[i].scene, response.error);
  assert.ok(response.shader && response.bank && response.geo);
  if (i === lines.length - 1) assert.ok(response.algebra.solves > 0);
}
console.log(`Compiled ${lines.length - 1} shared fields and one fresh matte field.`);
