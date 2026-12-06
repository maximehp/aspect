// Add the editable donor equations to an already packaged mixed field. Only
// install after a full compile reproduces both archived buffers and shader.
import {readFileSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {createHash} from 'node:crypto';
import {prepareMixedScene,mixedDevice} from './mixed-program.mjs';
import {writeRegistration,loadRegistration} from './registration-file.mjs';
import {writeRegistrationSources} from './registration-sources-file.mjs';
import {sceneHash} from '../studio-response-file.mjs';
import {limestoneStudio} from '../../src/mixed/interiors.js';
const args=process.argv.slice(2),sourceOnly=args.includes('--sources'),roomFile=args.find(a=>a!=='--sources');
const room=roomFile?JSON.parse(readFileSync(roomFile)):limestoneStudio();
const scene=sceneHash(room);
const frozen=JSON.parse(gunzipSync(readFileSync(new URL('../../assets/lighting/'+scene+'.json.gz',import.meta.url))));
const bytes=v=>Buffer.from(v.buffer,v.byteOffset,v.byteLength);
const start=performance.now(),registration={};
const solved=await prepareMixedScene(room,{registration}),packet=mixedDevice(solved);
const program=createHash('sha256').update(packet.shader).digest('hex');
const field=createHash('sha256').update(program).update('0').update(bytes(packet.geo)).update(bytes(packet.bank)).digest('hex');
if(field!==frozen.field || program!==frozen.program || frozen.scene!==scene)throw Error('The new donor field differs from the archive');
const size=sourceOnly?writeRegistrationSources(field,registration):writeRegistration(field,registration);
const saved=loadRegistration(field);
if(registration.sources){
  for(const key of ['keys','dependencies','sites','values']){
    if(!saved?.sources || !bytes(saved.sources[key]).equals(bytes(registration.sources[key])))throw Error('Surface drive roundtrip failed for '+key);
  }
}
for(const [i,r] of registration.equations.entries()){
  const copy=saved.equations[i];
  if(copy.certificate!==r.certificate || !bytes(copy.indices).equals(bytes(r.indices)) ||
     !bytes(copy.weights).equals(bytes(r.weights)))throw Error('Donor roundtrip failed at row '+i);
}
console.log(JSON.stringify({scene,field,size,elapsedMs:performance.now()-start,stats:solved.stats}));
