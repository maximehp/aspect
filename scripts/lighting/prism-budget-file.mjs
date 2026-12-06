import { createHash } from 'node:crypto';
import { deserialize, serialize } from 'node:v8';
import { existsSync, readFileSync } from 'node:fs';
// The stored nonnegative vector is a numerical starting point. Its
// surplus is always recomputed against every current geometry row.
export function prismSeedURL(field) {
  return new URL('../../assets/lighting/' + field + '.prism-envelope.f32', import.meta.url);
}
export function prismSeed(field, coordinates) {
  const url = prismSeedURL(field);
  if (!existsSync(url)) return;
  const data = readFileSync(url);
  if (data.byteLength !== 12 * coordinates) return;
  const seed = new Float32Array(3 * coordinates);
  for (let i = 0; i < seed.length; i++) seed[i] = data.readFloatLE(4 * i);
  return seed;
}

export function columnURL(field) {
  return new URL('../../assets/lighting/' + field + '.region-columns.bin', import.meta.url);
}
export function packColumns(archive, columns) {
  const bytes = serialize({
    field: archive.receipt.field,
    donors: archive.receipt.digest,
    columns: columns.map(({ ids, response, dimension, recurrence }) => ({
      ids,
      response,
      dimension,
      recurrence,
    })),
  });
  return Buffer.concat([createHash('sha256').update(bytes).digest(), bytes]);
}
export function readColumns(archive) {
  const url = columnURL(archive.receipt.field);
  if (!existsSync(url)) return;
  const data = readFileSync(url);
  if (
    data.length < 32 ||
    data.length > 2 ** 21 ||
    !createHash('sha256').update(data.subarray(32)).digest().equals(data.subarray(0, 32))
  )
    return;
  const value = deserialize(data.subarray(32));
  if (
    value?.field !== archive.receipt.field ||
    value.donors !== archive.receipt.digest ||
    !Array.isArray(value.columns)
  )
    return;
  return value.columns;
}
