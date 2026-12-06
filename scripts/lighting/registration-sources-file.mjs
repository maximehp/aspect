// Retain the exact registered surface drives through a service restart. Each
// bounded block is compressed independently so packaging needs one source
// table plus a few megabytes of scratch, including on the full studio.
import {createHash,randomUUID} from 'node:crypto';
import {closeSync,existsSync,fstatSync,openSync,readFileSync,readSync,renameSync,rmSync,writeSync} from 'node:fs';
import {serialize,deserialize} from 'node:v8';
import {brotliCompressSync,brotliDecompressSync,constants} from 'node:zlib';

const schema={keys:[Int32Array,1],dependencies:[Uint32Array,2],sites:[Float64Array,6],values:[Float64Array,3]};
const blockBytes=4*1024*1024;
let sourceVersion;
function version(){
  if(sourceVersion)return sourceVersion;
  const hash=createHash('sha256').update('mixed surface drive records v1'),seen=new Set();
  function include(url){
    if(seen.has(url.href))return;
    seen.add(url.href);
    const data=readFileSync(url);
    hash.update(createHash('sha256').update(data).digest());
    if(/\.(?:dds|wasm)$/.test(url.pathname))return;
    for(const m of data.toString().matchAll(/\bfrom\s+['"](\.[^'"]+)['"]/g))include(new URL(m[1],url));
  }
  for(const name of ['../../src/mixed/registration-source-reuse.js','../../src/mixed/transport.js','./ltc.mjs','./aperture-cells.mjs','./aperture-cells.wasm',
    '../../assets/ltc/ltc_1.dds','../../assets/ltc/ltc_2.dds'])include(new URL(name,import.meta.url));
  return sourceVersion=hash.digest('hex');
}

function location(field){
  if(!/^[a-f0-9]{64}$/.test(field))throw Error('Invalid registration field');
  return new URL('../../assets/lighting/'+field+'.sources.br',import.meta.url);
}
export function writeRegistrationSources(field,registration,target=location(field)){
  const {sources,equations}=registration;
  if(!sources)return 0;
  const tmp=new URL(target.href+'.'+randomUUID()+'.tmp'),hash=createHash('sha256');
  const fd=openSync(tmp,'wx');let position=32;
  function append(bytes){
    for(let offset=0;offset<bytes.length;){
      const n=writeSync(fd,bytes,offset,bytes.length-offset,position);
      if(!n)throw Error('Incomplete source table write');
      position+=n;offset+=n;
    }
    hash.update(bytes);
  }
  function block(bytes){
    const packed=brotliCompressSync(bytes,{params:{[constants.BROTLI_PARAM_QUALITY]:2}});
    const header=Buffer.alloc(4);header.writeUInt32LE(packed.length);append(header);append(packed);
  }
  try{
    const {layout,samples,length}=sources;
    const roster=equations.map(({certificate,checkpoints,ownerKeys})=>({certificate,checkpoints,ownerKeys}));
    block(serialize({format:version(),field,layout,samples,length,roster}));
    for(const key of Object.keys(schema)){
      const array=sources[key],data=Buffer.from(array.buffer,array.byteOffset,array.byteLength);
      for(let i=0;i<data.length;i+=blockBytes)block(data.subarray(i,i+blockBytes));
    }
    if(writeSync(fd,hash.digest(),0,32,0)!==32)throw Error('Incomplete source table digest');
    closeSync(fd);
  }catch(error){closeSync(fd);rmSync(tmp,{force:true});throw error;}
  renameSync(tmp,target);return position;
}

export function loadRegistrationSources(field,equations,target=location(field)){
  if(!existsSync(target))return;
  const fd=openSync(target,'r'),hash=createHash('sha256');let position=0;
  try{
    const size=fstatSync(fd).size;
    function read(n){
      if(n>size-position)throw Error('Truncated surface drives');
      const data=Buffer.allocUnsafe(n);
      for(let i=0;i<n;){
        const used=readSync(fd,data,i,n-i,position);
        if(!used)throw Error('Missing surface drives');
        position+=used;i+=used;
      }
      return data;
    }
    const digest=read(32);
    function block(limit){
      const header=read(4),packed=read(header.readUInt32LE());
      hash.update(header);hash.update(packed);
      return brotliDecompressSync(packed,{maxOutputLength:limit});
    }
    const metadata=deserialize(block(64*1024*1024));
    const {format,layout,samples,length,roster}=metadata;
    if(format!==version() || metadata.field!==field || roster.length!==equations.length ||
       !Number.isSafeInteger(samples) || samples<=0 || length!==roster.length*samples ||
       !roster.every((r,i)=>r.certificate===equations[i].certificate))return;
    const sources={layout,samples,length};
    for(const [key,[Type,lanes]] of Object.entries(schema)){
      const array=new Type(new SharedArrayBuffer(length*lanes*Type.BYTES_PER_ELEMENT));
      const output=Buffer.from(array.buffer);sources[key]=array;
      for(let i=0;i<output.length;i+=blockBytes){
        const expected=Math.min(blockBytes,output.length-i),data=block(expected);
        if(data.length!==expected)return;
        data.copy(output,i);
      }
    }
    if(position!==size || !hash.digest().equals(digest))return;
    for(const [i,r] of roster.entries()){
      equations[i].checkpoints=r.checkpoints;equations[i].ownerKeys=r.ownerKeys;
    }
    return sources;
  }catch{
    // A partial or obsolete optional package must fall back to fresh drives.
    return;
  }finally{closeSync(fd);}
}
