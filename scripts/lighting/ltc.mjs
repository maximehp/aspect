import { readFileSync } from 'node:fs';
function decode(n) {
  const buf = readFileSync(new URL('../../assets/ltc/ltc_' + n + '.dds', import.meta.url));
  if (buf.readUInt32LE() !== 0x20534444 || buf.length !== 128 + 64 * 64 * 8)
    throw Error('Unexpected LTC table format');
  return Float32Array.from({ length: 64 * 64 * 4 }, (_, i) => {
    const h = buf.readUInt16LE(128 + 2 * i),
      e = (h >> 10) & 31,
      f = h & 1023;
    return (h & 32768 ? -1 : 1) * (e ? (1 + f / 1024) * 2 ** (e - 15) : f * 2 ** -24);
  });
}
export const tables = [decode(1), decode(2)];
