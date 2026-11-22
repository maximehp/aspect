// Only benchmark processes load stored controlled cavity comparisons.
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { createHash } from 'node:crypto';
import { buildRoom } from '../src/room.js';
export const studioStudies = [
  ['studio', { slats: 1 }],
  ['rotated', { slats: 1, angle: -46 * (Math.PI / 180) }],
  ['ceiling', { slats: 1, illumination: 'ceiling' }],
  ['blind', { slats: 9 }],
  ['crowded', { slats: 9, secondBlind: true, secondAngle: -0.87, floor: 'blue', layout: 'alternate' }],
];
// Include authoritative endpoints in every independent reference signature.
export const benchmarkGeometry = (room) => ['absolute-sheet-edges-v3', room];
export const sceneHash = (room) =>
  createHash('sha256')
    .update(JSON.stringify(benchmarkGeometry(room)))
    .digest('hex');
export const studioResponsePath = (name) => 'benchmarks/' + name + '-cavity-response.json.gz';
export function recordedCavityPath(room) {
  const signature = sceneHash(room);
  const match = studioStudies.find(([, edits]) => sceneHash(buildRoom(edits)) === signature);
  return match ? studioResponsePath(match[0]) : null;
}
export function loadCavityResponse(file, room) {
  const record = JSON.parse(gunzipSync(readFileSync(file)));
  if (record.sceneHash !== sceneHash(room))
    throw Error('The prepared cavity response describes a different physical scene');
  return record;
}
