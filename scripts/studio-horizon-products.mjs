import { readFileSync } from 'node:fs';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { compileIncidence } from '../src/optical-incidence.js';
import { studioStudies, sceneHash } from './studio-response-file.mjs';
import { horizonProducts } from '../research/lighting/horizon-products.js';
const input = JSON.parse(readFileSync(process.argv[2]));
const output = studioStudies.map(([name, edits], i) => {
  const room = buildRoom(edits),
    pose = sceneGeometry(room),
    g = compileIncidence(pose.shapes);
  if (input[i].sceneHash !== sceneHash(room)) throw Error('Stale physical layout');
  const targetsSelected = process.argv.slice(3);
  const inventory = new Set(input[i].receivers.map((d) => d.id));
  const traces = g.flatMap((s, j) =>
    s.sheet &&
    (targetsSelected.includes('--all') ||
      (targetsSelected.length
        ? targetsSelected.includes(pose.shapes[j].id)
        : inventory.has(pose.shapes[j].id)))
      ? horizonProducts(pose, g, j)
      : [],
  );
  return { name, sceneHash: sceneHash(room), lamp: pose.lightPosition, intensity: pose.lampRGB, traces };
});
console.log(JSON.stringify(output, (_, v) => (typeof v === 'bigint' ? String(v) : v)));
