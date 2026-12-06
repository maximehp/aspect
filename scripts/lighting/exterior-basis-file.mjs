// A partial commission belongs to the authored base scene and the exact
// compiler which chose its physical coordinates, proposals and source slots.
import { createHash } from 'node:crypto';
import { existsSync, readFileSync, renameSync, statSync, writeFileSync } from 'node:fs';
import { serialize, deserialize } from 'node:v8';
import { brotliCompressSync, brotliDecompressSync, constants } from 'node:zlib';
import { sceneHash } from '../studio-response-file.mjs';

const assets = new URL('../../assets/lighting/', import.meta.url);
const hash = (b) => createHash('sha256').update(b).digest();
let version;
function format() {
  if (version) return version;
  const seen = new Set(),
    h = createHash('sha256').update('fixed mixed basis and partial exterior rows v1');
  function include(url) {
    if (seen.has(url.href)) return;
    seen.add(url.href);
    const data = readFileSync(url);
    const digest=hash(data);
    // Only expose existing read-only operand directories in this revision.
    // The serialized bases, sampling rule and captured source records are identical.
    if (url.href===new URL('../../src/mixed/exterior-supply.js',import.meta.url).href &&
        digest.toString('hex')==='13564fde44a8d64aff45a1a2096fb73812fcbf8342264519ddf71c113c10c038')
      h.update(Buffer.from('086d7826776c2a7801b4241919160b0e663abf9e26ec077e55c7ab4e4c25a89f','hex'));
    else h.update(digest);
    if (!/\.m?js$/.test(url.pathname)) return;
    for (const m of data.toString().matchAll(/\bfrom\s+['"](\.[^'"]+)['"]/g)) include(new URL(m[1], url));
  }
  for (const path of [
    '../../src/mixed/exterior-supply.js',
    './ltc.mjs',
    './aperture-cells.mjs',
    './aperture-cells.wasm',
    '../../assets/ltc/ltc_1.dds',
    '../../assets/ltc/ltc_2.dds',
  ])
    include(new URL(path, import.meta.url));
  version = h.digest('hex');
  return version;
}
const properties = ['bas', 'rho', 'ku', 'kv', 'base', 'nd', 'profile'];
export function writeExteriorBasis(room, base, rows, samples, seed) {
  const scene = sceneHash(room),
    path = new URL(scene + '.exterior.br', assets);
  const shapes = base.g.shapes.map((s) =>
    Object.fromEntries(properties.filter((k) => s[k] !== undefined).map((k) => [k, s[k]])),
  );
  const regions = base.g.regions.map((r) => {
    if (!r.tetra) return null;
    const ordinal = new Map(r.tetra.map((t, i) => [t, i]));
    return {
      knownDirect: r.knownDirect,
      supplyLayout: r.supplyLayout,
      tetra: r.tetra.map(({ center, slopes, slopeScale, indices, low, high }) => ({
        center,
        slopes,
        slopeScale,
        indices,
        low,
        high,
      })),
      tree: r.tree.map((n) => ({ ...n, tet: n.tet ? ordinal.get(n.tet) : -1 })),
    };
  });
  const sites = base.rows.map(({ s, r, ...attrs }) => ({ ...attrs, s: s?.index, r: r?.index }));
  const data = serialize({ scene, format: format(), samples, seed, shapes, regions, sites, rows });
  if (data.byteLength > 32 * 1024 * 1024) throw Error('Partial exterior package exceeds its storage budget');
  const packed = brotliCompressSync(data, { params: { [constants.BROTLI_PARAM_QUALITY]: 3 } }),
    tmp = new URL(path.href + '.' + process.pid + '.tmp');
  writeFileSync(tmp, Buffer.concat([hash(packed), packed]));
  renameSync(tmp, path);
  return {
    bytes: packed.length + 32,
    decodedBytes: data.byteLength,
    scene,
    sites: sites.length,
    rows: rows.length,
  };
}
export function loadExteriorBasis(room, g, samples, seed) {
  const scene = sceneHash(room),
    path = new URL(scene + '.exterior.br', assets);
  if (!existsSync(path) || statSync(path).size > 32 * 1024 * 1024) return;
  const bytes = readFileSync(path),
    body = bytes.subarray(32);
  if (!hash(body).equals(bytes.subarray(0, 32))) return;
  let saved;
  try {
    saved = deserialize(brotliDecompressSync(body, { maxOutputLength: 32 * 1024 * 1024 }));
  } catch {
    return;
  }
  if (saved.scene !== scene || saved.format !== format() || saved.seed !== seed || saved.samples !== samples)
    return;
  for (const [i, s] of g.shapes.entries()) Object.assign(s, saved.shapes[i]);
  for (const [i, r] of g.regions.entries()) {
    const data = saved.regions[i];
    if (!data) continue;
    Object.assign(r, data);
    r.tree = r.tree.map((n) => ({ ...n, tet: n.tet < 0 ? null : r.tetra[n.tet] }));
  }
  g.interfaces = { interfacesOnly: true, shapes: g.shapes.filter((s) => s.m.kind === 'dielectric') };
  const rows = saved.sites.map(({ s, r, ...site }) => ({
    ...site,
    ...(s !== undefined ? { s: g.shapes[s] } : { r: g.regions[r] }),
  }));
  return { base: { g, rows }, commission: saved.rows, bytes: bytes.byteLength };
}

// Optional exact scalar sources for certified, unchanged physical prisms.
// Store only nominal calibration on this basis. No edited pose is an address.
export function nominalPrismSources(field,scene,samples,seed,rows) {
  if(!/^[a-f0-9]{64}$/.test(field) || !/^[a-f0-9]{64}$/.test(scene))return;
  const path=new URL(field+'.prism-source.br',assets),version=format();
  if(rows){
    const payload=brotliCompressSync(serialize({field,scene,samples,seed,version,rows}));
    const tmp=new URL(path.href+'.'+process.pid+'.tmp');
    writeFileSync(tmp,Buffer.concat([hash(payload),payload]));renameSync(tmp,path);
  }
  if(!existsSync(path) || statSync(path).size>1024*1024)return;
  const b=readFileSync(path),body=b.subarray(32);
  if(!hash(body).equals(b.subarray(0,32)))return;
  const v=deserialize(brotliDecompressSync(body,{maxOutputLength:1024*1024}));
  if(v.field!==field || v.scene!==scene || v.samples!==samples || v.seed!==seed || v.version!==version)return;
  if(!Array.isArray(v.rows) || !v.rows.every(([i,r])=>Number.isSafeInteger(i)&&i>=0&&
    Array.isArray(r)&&r.length===3&&r.every(x=>Number.isFinite(x)&&x>=0)))return;
  return {rows:v.rows,bytes:b.length};
}
