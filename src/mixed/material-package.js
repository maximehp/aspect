import {expressionStore} from './region-geometry.js';

const assets=new URL('../../assets/lighting/',import.meta.url);
const root=new URL('../../',import.meta.url);
const sourceChecks=new Map();
const digest=async bytes=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)),
  v=>v.toString(16).padStart(2,'0')).join('');

// The optional package contains material-space laws only. Field edits,
// a different zone table or changed compiler sources invalidate the prefix.
export async function loadMaterialPackage(field,program,zone,limit){
  if(!/^[0-9a-f]{64}$/.test(field))return;
  const response=await fetch(new URL(field+'.material.json',assets));
  if(response.status===404)return;
  if(!response.ok)throw Error('Material directory HTTP '+response.status);
  const m=await response.json();
  if(![1,2,3].includes(m.version) || field!==m.field || program!==m.program || m.zoneDigest!==zone)return;
  if(!Number.isSafeInteger(m.bytes) || m.bytes<16 || m.bytes%16 || m.bytes>limit ||
     !/^[0-9a-f]{64}$/.test(m.digest) || (m.version!==3 && m.name!==field+'.'+m.digest.slice(0,20)+'.material.gz'))return;
  if(m.version>=2){
    const directory=JSON.stringify([m.field,m.program,m.zoneDigest,m.files,m.records,m.digest]);
    if(await digest(new TextEncoder().encode(directory))!==m.directoryDigest)throw Error('Material directory digest differs');
  }
  const valid=await Promise.all(Object.entries(m.files).map(async ([path,expected])=>{
    if(!/^src\/(?:[a-z0-9-]+\/)*[a-z0-9-]+\.js$/.test(path))return false;
    if(!sourceChecks.has(path)){
      const pending=fetch(new URL(path,root)).then(async r=>{
        if(!r.ok)throw Error('Material source HTTP '+r.status);
        return digest(await r.arrayBuffer());
      });
      sourceChecks.set(path,pending);
      pending.catch(()=>sourceChecks.delete(path));
    }
    return (await sourceChecks.get(path))===expected;
  }));
  if(!valid.length || !valid.every(Boolean))return;
  const keyValid=k=>Number.isSafeInteger(k) && k>=0 || m.version>=2 && typeof k==='string' && /^[cf]\/\d+\/\d+\/\d+$/.test(k);
  const pages=m.version===3?m.pages:[{bytes:m.bytes,offset:0,digest:m.digest,name:m.name}];
  if(!Array.isArray(pages) || !pages.length)return;
  if(m.version===3 && await digest(new TextEncoder().encode(JSON.stringify(pages)))!==m.digest)
    throw Error('Material page directory digest differs');
  let end=0;
  for(const block of pages){
    if(!Number.isSafeInteger(block.bytes) || block.bytes<0 || block.bytes%16 || block.bytes>16*16777215 ||
      block.offset!==Math.ceil(end/4096)*4096 || !/^[0-9a-f]{64}$/.test(block.digest) ||
      block.name!==field+'.'+block.digest.slice(0,20)+'.material.gz')return;
    end=block.offset+block.bytes;
  }
  if(end!==m.bytes || !m.records.every(([key,addr,j=0])=>keyValid(key) && Number.isSafeInteger(j) && pages[j] &&
    Number.isInteger(addr) && (addr===-1 || (addr>=0 && (addr+2)*16<=pages[j].bytes))))return;
  const installed=[];
  for(const block of pages){
    const packed=await fetch(new URL(block.name,assets));
    if(!packed.ok)throw Error('Material expressions HTTP '+packed.status);
    const raw=await new Response(packed.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
    if(raw.byteLength!==block.bytes || await digest(raw)!==block.digest)throw Error('Material expression digest differs');
    installed.push({offset:block.offset,store:expressionStore(new Float32Array(raw))});
  }
  return {store:installed[0].store,roots:new Map(m.records),charts:new Map(),digest:m.digest,pages:installed,
    bytes:end,pageOrigins:new Map(m.records.map(([key,_addr,j=0])=>[key,pages[j].offset]))};
}
