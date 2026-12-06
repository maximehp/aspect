// Prepare intrinsic material charts without a camera. Only copy reachable
// source expressions, separating planes and extinction laws into the asset.
import {Worker} from 'node:worker_threads';
import {once} from 'node:events';
import {availableParallelism} from 'node:os';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync,renameSync,mkdirSync,existsSync} from 'node:fs';
import {gzipSync,gunzipSync} from 'node:zlib';
import {resolve,dirname,relative,basename} from 'node:path';
import {fileURLToPath} from 'node:url';
import {zoneLayout,compileLightingZones} from '../../src/mixed/lighting-zones.js';
import {sceneGeometry} from '../../src/mixed/region-geometry.js';

const [input,output]=process.argv.slice(2);
if(!input)throw Error('Supply a packaged field JSON or JSON.gz and optionally an output directory');
const packet=JSON.parse(input.endsWith('.gz')?gunzipSync(readFileSync(input)):readFileSync(input,'utf8'));
const dest=resolve(output??dirname(input));
const hash=bytes=>createHash('sha256').update(bytes).digest('hex');
const vec=s=>new Float32Array(Uint8Array.from(Buffer.from(s,'base64')).buffer);
const geo=vec(packet.geo),bank=vec(packet.bank),layout=zoneLayout(packet.shader);
if(!layout || !packet.field)throw Error('A mixed optical packet with a field identity is required');
const root=fileURLToPath(new URL('../../',import.meta.url));
const dependencies=new Map();
function dependency(path){
  if(dependencies.has(path))return;
  const file=resolve(root,path),code=readFileSync(file,'utf8');dependencies.set(path,hash(code));
  for(const [,ref] of code.matchAll(/(?:from\s*|import\s*)['"](\.[^'"]+)['"]/g)){
    dependency(relative(root,resolve(dirname(file),ref)));
  }
}
for(const name of ['material-aperture-field','lighting-zones','region-apertures','region-geometry','packet-domains','whole-view-shader'])
  dependency('src/mixed/'+name+'.js');
const program=hash(packet.shader);
const field=createHash('sha256').update(program).update('0').update(new Uint8Array(geo.buffer)).update(new Uint8Array(bank.buffer)).digest('hex');
if(program!==packet.program || field!==packet.field)throw Error('The shader or field differs from the stated packet identity');
const start=performance.now(),zones=compileLightingZones(geo,bank,layout,768,true,false,false).words;
const records=[],receivers=[],work={},pages=[];let totalBytes=0,compressedBytes=0;
const shapes=sceneGeometry(geo,bank);
const eligible=shapes.filter(s=>s.r<=0 && s.nd===1 && !s.emissionOnly && ![1,3,4].includes(s.kind));
if(!eligible.length)throw Error('The field contains no eligible material receivers');
const requested=Number(process.env.ASPECT_MATERIAL_WORKERS??Math.min(4,availableParallelism()));
if(!Number.isInteger(requested) || requested<1)throw Error('ASPECT_MATERIAL_WORKERS must be a positive integer');
const pool=[];
for(let i=0;i<Math.min(eligible.length,requested);i++){
  const worker=new Worker(new URL('./material-chart-worker.mjs',import.meta.url));
  worker.postMessage({packet:{geo,bank,shader:packet.shader}});pool.push(worker);
}
// Keep at most one prepared receiver per worker while committing in the
// original shape order. This bounds peak memory and makes IDs deterministic.
const tasks=new Map(),checkpoint=process.env.ASPECT_MATERIAL_CHECKPOINTS;
const compilerIdentity=hash(JSON.stringify([...dependencies,field,
  hash(readFileSync(new URL('./material-chart-worker.mjs',import.meta.url)))]));
if(checkpoint)mkdirSync(checkpoint,{recursive:true});
function saveReceiver({pages:blocks,roots,stats},receipt){
  const entries=blocks.map(words=>{
    const bytes=Buffer.from(words.buffer,words.byteOffset,words.byteLength);
    const digest=hash(bytes),name=field+'.'+digest.slice(0,20)+'.material.gz';
    const compressed=gzipSync(bytes,{level:5});
    if(!gunzipSync(compressed).equals(bytes))throw Error('Material page failed its byte round trip');
    publish(name,compressed);
    return {bytes:bytes.length,name,digest,compressedBytes:compressed.length};
  });
  const saved={entries,roots,stats};
  if(receipt){
    const tmp=receipt+'.'+process.pid+'.tmp';
    writeFileSync(tmp,JSON.stringify({saved,checksum:hash(JSON.stringify(saved))}));renameSync(tmp,receipt);
  }
  return saved;
}
function launch(index){
  if(index>=eligible.length)return;
  const id=eligible[index].i,receipt=checkpoint && resolve(checkpoint,compilerIdentity+'-'+id+'.json');
  if(receipt && existsSync(receipt)){
    const {saved,checksum}=JSON.parse(readFileSync(receipt,'utf8'));
    if(hash(JSON.stringify(saved))!==checksum || saved.stats.id!==id)throw Error('Changed receiver checkpoint '+id);
    for(const page of saved.entries){
      const bytes=gunzipSync(readFileSync(resolve(dest,basename(page.name))));
      if(bytes.byteLength!==page.bytes || hash(bytes)!==page.digest)throw Error('Changed receiver page '+page.name);
    }
    tasks.set(index,Promise.resolve(saved));return;
  }
  const worker=pool[index%pool.length];
  const result=once(worker,'message').then(([message])=>saveReceiver(message,receipt));
  result.catch(()=>{});tasks.set(index,result);
  worker.postMessage({id});
}
mkdirSync(dest,{recursive:true});
function publish(name,bytes){
  const target=resolve(dest,basename(name)),tmp=target+'.'+process.pid+'.tmp';
  writeFileSync(tmp,bytes);renameSync(tmp,target);
}
try{
  for(let i=0;i<pool.length;i++)launch(i);
  for(let i=0;i<eligible.length;i++){
    const {entries,roots,stats}=await tasks.get(i);tasks.delete(i);launch(i+pool.length);
    const first=pages.length;
    for(const {bytes,name,digest,compressedBytes:size} of entries){
      const offset=Math.ceil(totalBytes/4096)*4096;
      pages.push({offset,bytes,name,digest});totalBytes=offset+bytes;compressedBytes+=size;
    }
    for(const [key,addr,page] of roots)records.push([key,addr,first+page]);
    receivers.push(stats);
    for(const [key,value] of Object.entries(stats.work))work[key]=/^(max|peak)/.test(key)?
      Math.max(work[key]??0,value):(work[key]??0)+value;
  }
}finally{await Promise.all(pool.map(worker=>worker.terminate()));}
if(!records.length)throw Error('The field contains no eligible material charts');
const digest=hash(JSON.stringify(pages));
const metadata={version:3,field,program,zoneDigest:hash(new Uint8Array(zones.buffer,zones.byteOffset,zones.byteLength)),
  files:Object.fromEntries(dependencies),pages,bytes:totalBytes,digest,records};
metadata.directoryDigest=hash(JSON.stringify([metadata.field,metadata.program,metadata.zoneDigest,metadata.files,metadata.records,metadata.digest]));
publish(field+'.material.json',JSON.stringify(metadata));
console.log(JSON.stringify({field,program,charts:records.length,nonempty:records.filter(r=>r[1]>=0).length,
  workerCount:pool.length,receivers,peakScratchBytes:Math.max(...receivers.map(r=>r.work.peakMaterialChartBytes??r.sourceBytes)),reachableBytes:totalBytes,compressedBytes,
  digest,ms:performance.now()-start,peakResidentBytes:process.resourceUsage().maxRSS*1024,work},null,2));
