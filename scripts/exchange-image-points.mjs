// Reuse the independent reference camera for an offline full-image residual comparison.
import { readFileSync } from 'node:fs';
import { buildRoom, START_CAMERA } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { referenceGeometry, dot, advance, scale } from './reference-geometry.mjs';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
const [name, portInput] = process.argv.slice(2),
  ports = JSON.parse(portInput);
const room = buildRoom(studioStudies.find(([s]) => s === name)[1]),
  pose = sceneGeometry(room),
  g = referenceGeometry(room);
const record = JSON.parse(readFileSync(new URL('../benchmarks/' + name + '-response.json', import.meta.url)));
const { width, height } = record,
  c = START_CAMERA,
  sx = Math.sin(c.yaw),
  cx = Math.cos(c.yaw),
  sy = Math.sin(c.pitch),
  cy = Math.cos(c.pitch);
const step = (2 * Math.tan(c.fov / 2)) / height,
  dx = scale([cx, 0, sx], step),
  dy = scale([-sx * sy, cy, cx * sy], step);
const hits = [];
for (let y = 0; y < height; y++)
  for (let x = 0; x < width; x++) {
    const v = advance(advance([sx * cy, sy, -cx * cy], dx, x + 0.5 - width / 2), dy, height / 2 - 0.5 - y);
    const [id, t, f] = g.trace(c.position, v, -1);
    if (id < 0) continue;
    const owner = pose.shapes[pose.authoredToSurface[id]].id,
      side = dot(f.normal, v) < 0 ? 1 : -1;
    const port = ports.findIndex(([s, n]) => s === owner && n === side);
    if (port >= 0) hits.push([y * width + x, port, advance(c.position, v, t)]);
  }
console.log(JSON.stringify({ width, height, sceneHash: sceneHash(room), hits }));
