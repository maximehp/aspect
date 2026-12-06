// Interior straight chords ending at an opaque glossy sheet carry a recorded
// reverse direction. If they meet the originating opaque face before any
// specular interface, all air on those paths belongs to the enclosed prism.
import { dot, sub } from '../../src/mixed/geometry.js';
import { terminalDarkness } from './terminal-source-bounds.mjs';
import { createHash } from 'node:crypto';
import { existsSync, readFileSync } from 'node:fs';
import { brotliDecompressSync } from 'node:zlib';
import { deserialize } from 'node:v8';
export function prismURL(field) {
  return new URL('../../assets/lighting/' + field + '.prisms.br', import.meta.url);
}
export function prismFormat() {
  const h = createHash('sha256');
  for (const name of ['./exterior-prisms.mjs', './terminal-hulls.mjs', './package-exterior-prisms.mjs'])
    h.update(readFileSync(new URL(name, import.meta.url)));
  return h.digest('hex');
}
export function commissionPrisms(base, roster) {
  const result = [];
  for (const [i, boxes] of roster.entries()) {
    if (!boxes) continue;
    const entries = [...boxes],
      row = base.rows[i],
      p = row.p;
    if (
      !row.s?.vertices ||
      row.s.m.kind !== 'diffuse' ||
      !row.s.bas ||
      !entries.every(([, b]) => b.deviation < 1e-8 && b.maxRGB.every((v) => v === 0)) ||
      row.s.sides.some((axis, j) => dot(axis, sub(p, row.s.vertices[j])) < 1e-7)
    )
      continue;
    const lo = p.map((v, k) => Math.min(v, ...entries.map(([, b]) => b.lo[k])) - 1e-7);
    const hi = p.map((v, k) => Math.max(v, ...entries.map(([, b]) => b.hi[k])) + 1e-7);
    const excluded = base.g.shapes
      .filter((s) => ['dielectric', 'thinGlass', 'mirror'].includes(s.m.kind))
      .every((s) => {
        const span = s.vertices
          ? s.center.map((_, k) => s.vertices.map((q) => q[k]))
          : s.center.map((v) => [v - s.radius, v + s.radius]);
        return lo.some((v, k) => Math.max(...span[k]) < v || Math.min(...span[k]) > hi[k]);
      });
    if (!excluded) continue;
    const regions = [];
    for (const r of base.g.regions)
      if (r.knownDirect) {
        const cells = [];
        for (const [j, t] of r.tetra.entries()) {
          if (lo.some((v, k) => t.high[k] < v || t.low[k] > hi[k])) continue;
          if (
            t.slopes.some(
              (n, a) =>
                n.reduce((u, v, k) => u + v * ((v > 0 ? hi[k] : lo[k]) - t.center[k]), Number(!a)) <
                -1e-9 * Math.max(1, t.slopeScale[a]),
            )
          )
            continue;
          cells.push(j);
        }
        if (cells.length) regions.push([r.index, Uint32Array.from(cells)]);
      }
    result.push({ i, entries, regions });
  }
  return result;
}
export function readPrisms(archive) {
  const url = prismURL(archive.receipt.field);
  if (!existsSync(url)) return;
  const file = readFileSync(url);
  if (
    file.length > 4 * 1024 ** 2 ||
    !createHash('sha256').update(file.subarray(32)).digest().equals(file.subarray(0, 32))
  )
    return;
  const data = deserialize(brotliDecompressSync(file.subarray(32), { maxOutputLength: 8 * 1024 ** 2 }));
  if (
    data.format !== prismFormat() ||
    data.field !== archive.receipt.field ||
    data.sourceDigest !== archive.receipt.sourceReceipt.digest ||
    data.donorDigest !== archive.receipt.digest
  )
    return;
  return { ...data, bytes: file.length };
}
export function unchangedPrismDrives(saved, archive, field) {
  const start = performance.now(),
    unchanged = [],
    dark = terminalDarkness(field),
    darkNom = terminalDarkness(archive.nominal);
  // A separate absolute nominal read can fill these exact constant source
  // slots. The RGB packet itself has already undergone binary32 rounding.
  if (!dark || !darkNom) return { unchanged, stats: { unchanged: 0 } };
  const same = new Map();
  let cells = 0,
    readVolumes = 0,
    lit = 0;
  for (const row of saved.rows) {
    if (!row.entries.every(([key, b]) => dark(key, b) && darkNom(key, b))) {
      lit++;
      continue;
    }
    if (
      !row.regions.every(([r, ids]) => {
        if (!same.has(r)) same.set(r, new Map());
        const cache = same.get(r);
        return ids.every((j) => {
          cells++;
          if (!cache.has(j)) {
            readVolumes++;
            const a = archive.nominal.g.regions[r].tetra[j],
              b = field.g.regions[r].tetra[j];
            cache.set(
              j,
              ['curve', 'direct'].every((k) => a[k].every((v, i) => v.every((x, c) => x === b[k][i][c]))),
            );
          }
          return cache.get(j);
        });
      })
    )
      continue;
    unchanged.push(row.i);
  }
  return {
    unchanged,
    stats: {
      unchanged: unchanged.length,
      candidates: saved.rows.length,
      bytes: saved.bytes,
      cells,
      readVolumes,
      lit,
      ms: performance.now() - start,
    },
  };
}
