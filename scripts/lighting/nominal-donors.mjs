// Read only the sparse operator. The separate, much larger terminal-source
// table is not required for a multiplication by the nominal coupling.
import { open } from 'node:fs/promises';
import { createHash } from 'node:crypto';
import { createBrotliDecompress } from 'node:zlib';
import { deserialize } from 'node:v8';
import { Transform } from 'node:stream';
import { pipeline } from 'node:stream/promises';

export async function readNominalDonors(field, coordinates, terms) {
  if (
    !/^[a-f0-9]{64}$/.test(field) ||
    !Number.isSafeInteger(terms) ||
    !Number.isSafeInteger(coordinates) ||
    coordinates < 1 ||
    terms < 0
  )
    return;
  const capacity = terms * 28 + coordinates * 2048 + 4096;
  if (capacity > 192 * 1024 ** 2) return;
  const url = new URL('../../assets/lighting/' + field + '.donors.br', import.meta.url);
  const fh = await open(url, 'r').catch((e) => {
    if (e.code !== 'ENOENT') throw e;
  });
  if (!fh) return;
  const start = performance.now(),
    digest = Buffer.alloc(32);
  let compressed;
  try {
    compressed = (await fh.stat()).size;
    if ((await fh.read(digest, 0, 32, 0)).bytesRead !== 32 || compressed > capacity + 32) return;
    // This writer stored a dense array of independent records with two V8
    // typed-array payloads each. Decode its fixed envelope incrementally.
    // Unknown wire shapes decline instead of invoking a large generic decode.
    const hash = createHash('sha256'),
      input = fh.createReadStream({ start: 32, autoClose: false });
    const tap = new Transform({
      transform(chunk, _, cb) {
        hash.update(chunk);
        cb(null, chunk);
      },
    });
    const unpack = createBrotliDecompress({ chunkSize: 65536 });
    const pumping = pipeline(input, tap, unpack);
    pumping.catch(() => {});
    const iterator = unpack[Symbol.asyncIterator]();
    let chunk = Buffer.alloc(0),
      offset = 0,
      used = 0;
    async function take(n, target) {
      const out = target ?? Buffer.allocUnsafe(n);
      if (n > capacity - used) throw Error('Nominal operator exceeds its storage limit');
      let copied = 0;
      while (copied < n) {
        if (offset === chunk.length) {
          const next = await iterator.next();
          if (next.done) throw Error('Incomplete nominal operator');
          chunk = next.value;
          offset = 0;
        }
        const size = Math.min(n - copied, chunk.length - offset);
        chunk.copy(out, copied, offset, offset + size);
        offset += size;
        copied += size;
      }
      used += n;
      return out;
    }
    async function match(expected) {
      const b = Buffer.from(expected, 'latin1');
      if (!b.equals(await take(b.length))) throw Error('Unrecognized nominal donor record');
    }
    async function integer() {
      let value = 0;
      for (let shift = 0; shift < 32; shift += 7) {
        const byte = (await take(1))[0];
        value += (byte & 127) * 2 ** shift;
        if (!(byte & 128)) return value;
      }
      throw Error('Invalid donor array length');
    }
    try {
      await match('\xff\x0fo"\x05field"@');
      if ((await take(64)).toString() !== field) return;
      await match('"\x06format"@');
      const format = (await take(64)).toString();
      if (format !== '90b40fdc4d857dc2b758ea967f39fe579d5de8feee93952155cea549ffdf0615') return;
      await match('"\x09equationsA');
      if ((await integer()) !== coordinates) return;
      const ids = new Uint32Array(terms),
        values = new Float64Array(3 * terms),
        equations = [];
      let at = 0;
      for (let i = 0; i < coordinates; i++) {
        await match('o"\x07indices\\\x06');
        const n = (await integer()) / 4;
        if (!Number.isInteger(n) || n > coordinates || n > terms - at) return;
        const indices = ids.subarray(at, at + n),
          weights = values.subarray(3 * at, 3 * (at + n));
        await take(4 * n, Buffer.from(indices.buffer, indices.byteOffset, indices.byteLength));
        await match('"\x07weights\\\x08');
        if ((await integer()) !== 24 * n) return;
        await take(24 * n, Buffer.from(weights.buffer, weights.byteOffset, weights.byteLength));
        await match('"\x0bcertificate"@');
        const certificate = (await take(64)).toString();
        await match('{\x03');
        if (
          !/^[a-f0-9]{64}$/.test(certificate) ||
          indices.some((id) => id >= coordinates) ||
          weights.some((w) => !(w >= 0 && Number.isFinite(w)))
        )
          return;
        equations.push({ indices, weights, certificate });
        at += n;
      }
      await match('$\x00');
      if ((await integer()) !== coordinates) return;
      await match('{\x03');
      if (at !== terms || offset !== chunk.length || !(await iterator.next()).done) return;
      await pumping;
      if (!hash.digest().equals(digest)) throw Error('Nominal donor checksum differs');
      return {
        field,
        format,
        equations,
        digest: digest.toString('hex'),
        compressed,
        decoded: used,
        numericBytes: values.byteLength + ids.byteLength,
        readMs: performance.now() - start,
      };
    } finally {
      unpack.destroy();
      input.destroy();
      await pumping.catch(() => {});
    }
  } finally {
    await fh.close();
  }
}

// Verify the source-write roster without allocating the six-double terminal
// positions or the RGB archive. A nonzero key denotes the single scattering
// endpoint of a registered direction. A zero key carries no escape evidence.
export async function readTerminalRoster(field, rows, samples, expectedLayout) {
  const url = new URL('../../assets/lighting/' + field + '.sources.br', import.meta.url);
  const fh = await open(url, 'r').catch((e) => {
    if (e.code !== 'ENOENT') throw e;
  });
  if (!fh) return;
  const { brotliDecompressSync } = await import('node:zlib');
  let position = 0;
  async function read(n) {
    const b = Buffer.allocUnsafe(n);
    for (let i = 0; i < n; ) {
      const { bytesRead } = await fh.read(b, i, n - i, position + i);
      if (!bytesRead) throw Error('Incomplete terminal roster');
      i += bytesRead;
    }
    position += n;
    return b;
  }
  const start = performance.now(),
    hash = createHash('sha256');
  async function block(limit) {
    const header = await read(4),
      size = header.readUInt32LE();
    if (!size || size > limit + 1024) throw Error('Oversize terminal block');
    const data = await read(size);
    hash.update(header).update(data);
    return brotliDecompressSync(data, { maxOutputLength: limit });
  }
  try {
    const digest = await read(32),
      meta = deserialize(await block(16 * 1024 ** 2));
    if (
      meta.field !== field ||
      meta.samples !== samples ||
      meta.length !== rows.length * samples ||
      JSON.stringify(expectedLayout) !== JSON.stringify(meta.layout) ||
      meta.roster?.length !== rows.length ||
      !rows.every((r, i) => r.certificate === meta.roster[i].certificate)
    )
      return;
    const covered = new Uint32Array(rows.length);
    let at = 0;
    while (at < meta.length) {
      const expected = Math.min(4 * 1024 ** 2, 4 * (meta.length - at)),
        data = await block(expected);
      if (data.length !== expected) return;
      for (let j = 0; j < data.length; j += 4, at++) {
        if (data.readInt32LE(j)) covered[Math.floor(at / samples)]++;
      }
    }
    const bodyBytes = position;
    // The SHA covers the rest of the file too, including blocks not decoded.
    for await (const part of fh.createReadStream({ start: position, autoClose: false })) hash.update(part);
    if (!digest.equals(hash.digest())) throw Error('Nominal terminal checksum differs');
    return {
      covered,
      format: meta.format,
      digest: digest.toString('hex'),
      rosterReadBytes: bodyBytes,
      compressed: (await fh.stat()).size,
      samples,
      readMs: performance.now() - start,
    };
  } finally {
    await fh.close();
  }
}
