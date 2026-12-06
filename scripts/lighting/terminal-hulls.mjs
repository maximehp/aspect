// Read the historical nominal terminal positions in bounded chunks; one hull
// per observed receiver side in a row. Only full directional rosters can
// certify that the escaped-light functional is absent.
import { openSync, readSync, closeSync } from 'node:fs';
import { brotliDecompressSync } from 'node:zlib';
import { createHash } from 'node:crypto';
import { deserialize } from 'node:v8';
export function terminalHulls(field, base) {
  const start = performance.now(),
    fd = openSync(new URL('../../assets/lighting/' + field + '.sources.br', import.meta.url), 'r');
  const digest = Buffer.alloc(32);
  if (readSync(fd, digest, 0, 32, 0) !== 32) throw Error('Missing terminal digest');
  const hash = createHash('sha256');
  let pos = 32,
    unpacked = 0;
  function read(n) {
    const b = Buffer.allocUnsafe(n);
    let i = 0;
    while (i < n) {
      const k = readSync(fd, b, i, n - i, pos + i);
      if (!k) throw Error('Truncated nominal sources');
      i += k;
    }
    pos += n;
    hash.update(b);
    return b;
  }
  function block(limit, skip = false) {
    const n = read(4).readUInt32LE();
    if (skip) {
      read(n);
      return;
    }
    const data = brotliDecompressSync(read(n), { maxOutputLength: limit });
    unpacked += data.length;
    return data;
  }
  try {
    const m = deserialize(block(16 * 1024 ** 2));
    if (m.field !== field || m.layout.charts.length >= 32767) throw Error('Invalid nominal roster');
    const keys = new Int16Array(m.length),
      covered = new Uint32Array(m.roster.length),
      rows = [],
      ends = new Float64Array(6);
    let at = 0;
    while (at < keys.length) {
      const b = block(4 * 1024 ** 2);
      for (let j = 0; j < b.length; j += 4, at++) {
        const id = b.readInt32LE(j);
        keys[at] = id;
        if (id) covered[Math.floor(at / m.samples)]++;
      }
    }
    for (let i = 0; i < covered.length; i++) if (covered[i] === m.samples) rows[i] = new Map();
    for (let n = 0; n < m.length * 8; n += 4 * 1024 ** 2) block(0, true);
    let word = 0,
      fields = 0;
    while (word < m.length * 6) {
      const b = block(4 * 1024 ** 2),
        end = word + b.length / 8;
      // A 4 MiB block can end halfway through a six-double record.
      for (let i = Math.floor(word / 6); i < Math.ceil(end / 6); i++) {
        const row = rows[Math.floor(i / m.samples)];
        if (!row) continue;
        const key = keys[i];
        let box = row.get(key);
        if (!box) {
          box = {
            lo: [Infinity, Infinity, Infinity],
            hi: [-Infinity, -Infinity, -Infinity],
            maxRGB: [0, 0, 0],
          };
          row.set(key, box);
          fields++;
        }
        for (let k = Math.max(0, word - 6 * i); k < Math.min(6, end - 6 * i); k++) {
          const v = b.readDoubleLE(8 * (6 * i + k - word));
          ends[k] = v;
          if (k < 3) {
            box.lo[k] = Math.min(box.lo[k], v);
            box.hi[k] = Math.max(box.hi[k], v);
          }
          if (k === 5 && base) {
            const r = base.rows[Math.floor(i / m.samples)],
              glossy = base.g.shapes[Math.abs(key) - 1].profile;
            if (!r.s?.vertices || !r.s.bas || !glossy) {
              box.deviation = Infinity;
              continue;
            }
            // The opaque source plane terminates any preceding path behind
            // it. Check where the recorded reverse direction meets it.
            const d = ends.subarray(3),
              n = r.s.n,
              den = n.reduce((a, v, j) => a + v * d[j], 0);
            const t = n.reduce((a, v, j) => a + v * (r.p[j] - ends[j]), 0) / den;
            if (!(t > 0) || Math.abs(den) < 1e-6) {
              box.deviation = Infinity;
              continue;
            }
            const error = Math.max(...r.p.map((v, j) => Math.abs(ends[j] + t * d[j] - v)));
            box.deviation = Math.max(box.deviation ?? 0, error);
          }
        }
      }
      word = end;
    }
    word = 0;
    while (word < m.length * 3) {
      const b = block(4 * 1024 ** 2),
        end = word + b.length / 8;
      for (let i = Math.floor(word / 3); i < Math.ceil(end / 3); i++) {
        const row = rows[Math.floor(i / m.samples)];
        if (!row) continue;
        const box = row.get(keys[i]);
        for (let k = Math.max(0, word - 3 * i); k < Math.min(3, end - 3 * i); k++)
          box.maxRGB[k] = Math.max(box.maxRGB[k], Math.abs(b.readDoubleLE(8 * (3 * i + k - word))));
      }
      word = end;
    }
    if (!digest.equals(hash.digest())) throw Error('Terminal hull checksum differs');
    return {
      rows,
      sourceDigest: digest.toString('hex'),
      stats: {
        fields,
        covered: rows.filter(Boolean).length,
        unpacked,
        scannedBytes: pos,
        boxPayload: fields * 48,
        ms: performance.now() - start,
      },
    };
  } finally {
    closeSync(fd);
  }
}
