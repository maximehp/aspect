// Little-endian field words follow a padded UTF-8 metadata header. A range
// carries its original name, starting word and length, in its original order.
export const fieldMediaType = 'application/vnd.aspect.field-v1';
const magic = 0x31505341;

export function encodeFieldPacket(packet) {
  const payload = [];
  function append(words) {
    payload.push(new Uint8Array(words.buffer, words.byteOffset, words.byteLength));
    return words.length;
  }
  const header = { ...packet };
  if (packet.records) header.records = packet.records.map((r) => ({ ...r, bytes: append(r.bytes) }));
  else if (packet.geo) {
    header.geo = append(packet.geo);
    header.bank = append(packet.bank);
  }
  const bytes = new TextEncoder().encode(JSON.stringify(header));
  const start = 8 + Math.ceil(bytes.length / 4) * 4;
  const buffer = new Uint8Array(start + payload.reduce((n, a) => n + a.length, 0));
  const view = new DataView(buffer.buffer);
  view.setUint32(0, magic, true);
  view.setUint32(4, bytes.length, true);
  buffer.set(bytes, 8);
  let offset = start;
  for (const part of payload) {
    buffer.set(part, offset);
    offset += part.length;
  }
  return buffer;
}

export function decodeFieldPacket(buffer) {
  const data = new DataView(buffer);
  if (data.byteLength < 8 || data.getUint32(0, true) !== magic) throw Error('Unknown optical packet format');
  const size = data.getUint32(4, true);
  let offset = 8 + Math.ceil(size / 4) * 4;
  if (offset > data.byteLength) throw Error('Incomplete optical packet header');
  const packet = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 8, size)));
  function take(count) {
    if (!Number.isSafeInteger(count) || count < 0 || count > (buffer.byteLength - offset) / 4)
      throw Error('Invalid optical word range');
    const words = new Float32Array(buffer, offset, count);
    offset += words.byteLength;
    return words;
  }
  if (packet.records) {
    for (const record of packet.records) record.bytes = take(record.bytes);
  } else if (Object.hasOwn(packet, 'geo')) {
    packet.geo = take(packet.geo);
    packet.bank = take(packet.bank);
  }
  if (offset !== data.byteLength) throw Error('Unexpected trailing optical data');
  return packet;
}
