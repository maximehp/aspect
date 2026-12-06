// A packaged field contains the solved coefficients. The compiler can also
// retain its ordered, certified donor rows for the first local geometry edit.
import {createHash} from 'node:crypto';
import {existsSync,readFileSync,renameSync,writeFileSync} from 'node:fs';
import {deserialize,serialize} from 'node:v8';
import {brotliCompressSync,brotliDecompressSync,constants} from 'node:zlib';
import {loadRegistrationSources,writeRegistrationSources} from './registration-sources-file.mjs';
const folder=new URL('../../assets/lighting/',import.meta.url);
const sha=data=>createHash('sha256').update(data).digest();
const version=createHash('sha256'),inputs=createHash('sha256');
for(const source of ['./donor-witness.mjs','../../src/mixed/basis.js','../../src/mixed/rounded-field.js','../../src/mixed/geometry.js','../../src/cpu-geometry.js']){
  const code=readFileSync(new URL(source,import.meta.url));version.update(code);
  if(source!=='./donor-witness.mjs')inputs.update(code);
}
const format=version.digest('hex');
// This pair differs only in the optional collection of source sites and
// chord weights. Donor order, weights and witness digest are unchanged.
// Source values still require their separate, current implementation hash.
const sourceCapturePredecessor=format==='c2fe546933a732bfe8b26d14388a1a981d502472796dad54a6765235eefefa6e'
  ? '9f8068b07d92d5c4e95f4bf9f60f03fe9a227b680d392b492a69b9c42f632074' : null;
// The preceding writer used the same full event/roster digest and had no
// intermediate checkpoints. Keep its packaged equations readable while
// the certified geometry and basis implementations match that revision.
const legacy=inputs.digest('hex')==='833b7ac76fd14e73c179200fa7e527a63a0d2fbe6e69bc35183dd3c09958557b'?
  '90b40fdc4d857dc2b758ea967f39fe579d5de8feee93952155cea549ffdf0615':null;
function address(field){
  if(typeof field!=='string' || !/^[0-9a-f]{64}$/.test(field))throw Error('Invalid donor field identity');
  return new URL(field+'.donors.br',folder);
}
export function writeRegistration(field,registration) {
  const equations=registration.equations.map(({indices,weights,certificate,checkpoints,ownerKeys})=>({indices,weights,certificate,checkpoints,ownerKeys}));
  const packed=brotliCompressSync(serialize({field,format,equations}),{params:{[constants.BROTLI_PARAM_QUALITY]:3}});
  const target=address(field),temporary=new URL(target.href+'.'+process.pid+'.tmp');
  writeFileSync(temporary,Buffer.concat([sha(packed),packed]));renameSync(temporary,target);
  return packed.length+32+writeRegistrationSources(field,registration);
}
export function loadRegistration(field) {
  if(!field)return;
  const target=address(field);if(!existsSync(target))return;
  const bytes=readFileSync(target),data=bytes.subarray(32);
  if(!sha(data).equals(bytes.subarray(0,32)))return;
  const saved=deserialize(brotliDecompressSync(data));
  if(saved.field!==field || (saved.format!==format && (!sourceCapturePredecessor || saved.format!==sourceCapturePredecessor) && (!legacy || saved.format!==legacy)))return;
  return {equations:saved.equations,sources:loadRegistrationSources(field,saved.equations)};
}
