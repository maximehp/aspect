// Stream one row at a time. The full historical site table exceeds the
// worker budget. This conversion never registers an incident direction.
import { openSync, closeSync, readSync, fstatSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { brotliDecompressSync } from 'node:zlib';
import { deserialize } from 'node:v8';

export function scanTerminalSites(field, visit) {
  const fd = openSync(new URL('../../assets/lighting/' + field + '.sources.br', import.meta.url), 'r');
  const hash = createHash('sha256'),
    limit = 4 * 1024 ** 2;
  let offset = 0,
    decoded = 0;
  function read(n) {
    const b = Buffer.allocUnsafe(n);
    for (let used = 0; used < n; ) {
      const got = readSync(fd, b, used, n - used, offset);
      if (!got) throw Error('Short source archive');
      used += got;
      offset += got;
    }
    if (offset > 32) hash.update(b);
    return b;
  }
  function block(n, skip = false) {
    const size = read(4).readUInt32LE();
    if (size > n + 1024) throw Error('Oversized source block');
    const bytes = read(size);
    if (!skip) {
      const b = brotliDecompressSync(bytes, { maxOutputLength: n });
      decoded += b.length;
      return b;
    }
  }
  try {
    const digest = read(32),
      m = deserialize(block(16 * 1024 ** 2));
    if (
      m.field !== field ||
      !Number.isSafeInteger(m.samples) ||
      m.samples <= 0 ||
      m.length !== m.samples * m.roster.length ||
      m.length > 10e6 ||
      m.layout.charts.length > 32767
    )
      throw Error('Unexpected source directory');
    const keys = new Int16Array(m.length);
    for (let i = 0; i < m.length; ) {
      const b = block(Math.min(limit, 4 * (m.length - i)));
      for (let j = 0; j < b.length; j += 4) {
        const key = b.readInt32LE(j);
        if (Math.abs(key) > m.layout.charts.length) throw Error('Unknown source owner');
        keys[i++] = key;
      }
    }
    for (let p = 0; p < m.length * 8; p += limit) block(Math.min(limit, m.length * 8 - p), true);
    const sites = new Float64Array(6 * m.samples),
      buffer = Buffer.from(sites.buffer);
    let filled = 0,
      row = 0;
    for (let p = 0; p < m.length * 48; p += limit) {
      const b = block(Math.min(limit, m.length * 48 - p));
      for (let j = 0; j < b.length; ) {
        const n = Math.min(b.length - j, buffer.length - filled);
        b.copy(buffer, filled, j, j + n);
        filled += n;
        j += n;
        if (filled === buffer.length) {
          visit(row, keys.subarray(row * m.samples, (row + 1) * m.samples), sites);
          row++;
          filled = 0;
        }
      }
    }
    for (let p = 0; p < m.length * 24; p += limit) block(Math.min(limit, m.length * 24 - p), true);
    if (filled || row !== m.roster.length || offset !== fstatSync(fd).size || !digest.equals(hash.digest()))
      throw Error('Terminal site integrity check failed');
    return { digest: digest.toString('hex'), rows: row, bytes: offset, decoded, samples: m.samples };
  } finally {
    closeSync(fd);
  }
}
