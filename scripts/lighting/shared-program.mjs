// Reload a previously prepared conforming field only for identical optical inputs.
import { existsSync, readFileSync } from 'node:fs';
import { resolve, sep } from 'node:path';
import { pathToFileURL } from 'node:url';
import { gunzipSync } from 'node:zlib';
import { matteDevice, sceneHash, sha } from './compiler.mjs';
const directory = process.env.ASPECT_SHARED_FIELDS
  ? pathToFileURL(resolve(process.env.ASPECT_SHARED_FIELDS) + sep)
  : new URL('./response/shared/', import.meta.url);
const index = new URL('fields.json', directory);
const entries = existsSync(index) ? JSON.parse(readFileSync(index)) : {};
export function registeredSharedMatte(key) {
  const digest = entries[key];
  if (!digest) return null;
  const archive = readFileSync(new URL(digest + '.json.gz', directory));
  if (sha(archive) !== digest) throw Error('Changed shared material archive');
  const p = JSON.parse(gunzipSync(archive));
  if (
    sceneHash(p.room) !== key ||
    p.kind !== 'positive-bernstein-matte' ||
    p.contactSupport?.unresolved.length
  )
    throw Error('Changed shared material inputs');
  return {
    ...sharedDevice(p),
    stats: {
      ...p.stats,
      archivedPreparationMs: p.stats.preparationMs,
      frozen: true,
      oneLegIntegrations: 0,
      collectiveSolves: 0,
    },
  };
}

export function sharedDevice(packet) {
  if (packet.contactSupport?.unresolved.length) throw Error('Incomplete shared material support');
  return {
    ...matteDevice(packet, { preciseSheets: true }),
    method: 'continuous matte surface equilibrium',
    stats: packet.stats,
  };
}
