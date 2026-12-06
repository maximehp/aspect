import publishedFields from '../../assets/lighting/published.json' with { type: 'json' };
import { usesDirectionalTransport } from '../../src/mixed/support.js';
import { encodeFieldPacket } from '../../src/field-packet.js';
import { registeredSharedMatte, sharedDevice } from './shared-program.mjs';
import { sharedElementsSupported, prepareSharedMatte } from '../../research/lighting/planar-studio/prepare-shared-matte.mjs';
// The CPU compiler owns geometry and feedback. Clients name the response they
// still have so two viewers can request independent updates from one compiler.
import { existsSync, readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { createHash } from 'node:crypto';
import { createInterface } from 'node:readline';
import { matteDevice, sceneHash, sha } from './compiler.mjs';
import { prepareAuthoredMatte } from '../../research/lighting/planar-studio/authored-matte.mjs';
import { changedRecords } from '../../research/lighting/secret-validation/gpu/resident-pose.mjs';
const cache = new Map();
const encode = (a) => Buffer.from(a.buffer, a.byteOffset, a.byteLength).toString('base64');
let compilerDonors,donorField,exteriorSession;

async function compile(room, key, previous, previousRoom, basisPacket, publishedBasis) {
  if(usesDirectionalTransport(room)){
    if(room.maxRadianceError!==undefined)return null;
    const {mixedProgram,mixedDevice}=await import('./mixed-program.mjs');
    if(previousRoom){
      const {exteriorChange}=await import('../../src/mixed/exterior-supply.js');
      const change=exteriorChange(previousRoom,room);
      if(change && (change.moved!==undefined || exteriorSession)){
        let field=exteriorSession?.bind(room), setupMs=0;
        if(!field){
          const {prepareExteriorSession}=await import('./exterior-edit.mjs');
          const session=prepareExteriorSession(previousRoom,room,1024,1949);
          if(session){
            const start=performance.now();
            if(session.commissioned && basisPacket){
              const {restoreExteriorDonors}=await import('./exterior-nominal.mjs');
              session.installNominal(await restoreExteriorDonors(previousRoom,basisPacket,session,mixedDevice,1024,publishedBasis));
            }
            field=session.bind(room);exteriorSession=session;setupMs=session.setupMs+performance.now()-start-field.bindMs;
          }
        }
        if(field){
          const packet=mixedDevice(exteriorSession.update(field));
          packet.stats.motionSetupMs=setupMs;
          return packet;
        }
      }
    }
    const donorKey=previous?.field && publishedFields[previous.scene]===previous.field
      ? previous.stats?.closedNominal?.registrationField ?? previous.field : previous?.field;
    if(donorKey && donorKey!==donorField){
      const {loadRegistration}=await import('./registration-file.mjs');
      compilerDonors=loadRegistration(donorKey)??compilerDonors;
    }
    const result=await mixedProgram(room,{samples:1024,registration:compilerDonors??={},
      onExteriorSession:session=>{exteriorSession=session;}});
    donorField=fieldIdentity({...result,program:sha(result.shader)});
    return result;
  }
  const shared=registeredSharedMatte(key);
  if(shared)return shared;
  const saved = packaged(key);
  if (saved) return saved;
  if(room.maxRadianceError!==undefined)return null;
  const prepared=prepareAuthoredMatte(room);
  if(prepared.contactSupport?.unresolved.length)return null;
  if (sharedElementsSupported(prepared)) {
    const result = sharedDevice(prepareSharedMatte(prepared));
    result.stats = { ...result.stats };
    for (const k of ['oneLegIntegrations', 'collectiveSolves', 'newGeometryFactors', 'newMaterialFactors', 'preparationMs'])
      result.stats[k] = (result.stats[k] ?? 0) + (prepared.stats[k] ?? 0);
    return result;
  }
  return {...matteDevice(prepared),stats:prepared.stats};
}
function packaged(key, original = false) {
  if (typeof key !== 'string' || !/^[0-9a-f]{64}$/.test(key)) return;
  const published = !original && publishedFields[key];
  const path = new URL('../../assets/lighting/' + (published || key) + '.json.gz', import.meta.url);
  if (!existsSync(path)) return;
  const p = JSON.parse(gunzipSync(readFileSync(path)));
  if (p.scene !== key || sha(p.shader) !== p.program) throw Error('Changed archived GPU program');
  for (const name of ['geo', 'bank']) {
    const bytes = Buffer.from(p[name], 'base64');
    p[name] = new Float32Array(bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength));
  }
  p.field = fieldIdentity(p);
  if (published && p.field !== published) throw Error('Changed published nominal field');
  return p;
}
function fieldIdentity(p) {
  const hash = createHash('sha256')
    .update(p.program)
    .update(String(p.posedSource ?? 0));
  for (const a of [p.geo, p.bank]) hash.update(Buffer.from(a.buffer, a.byteOffset, a.byteLength));
  return hash.digest('hex');
}
async function reply({ room, previous, previousField, basisScene, basisRoom, scene }, binary) {
  if (
    !room ||
    !Array.isArray(room.rectangles) ||
    !Array.isArray(room.roundedBoxes) ||
    ![room.lampRGB, room.lightPosition].every(
      (v) => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite),
    )
  )
    throw Error('Invalid optical scene');
  const key = sceneHash(room);
  if (key !== scene) throw Error('Lighting request has a different scene signature');
  const start = performance.now(),
    old = cache.get(previous) ?? packaged(previous);
  let item = cache.get(key) ?? (publishedFields[key] && packaged(key));
  const cached = Boolean(item);
  if (!item) {
    const authenticatedBasis=basisRoom && sceneHash(basisRoom)===basisScene &&
      (basisScene===previous && old || cache.get(basisScene) || packaged(basisScene));
    // Edits authenticate their donor rows against the original registration.
    // Delta encoding below must compare against the packet the client actually displays.
    const calibration = authenticatedBasis && publishedFields[basisScene] === authenticatedBasis.field
      ? packaged(basisScene, true) : authenticatedBasis;
    item=await compile(room,key,old,authenticatedBasis?basisRoom:undefined,calibration,authenticatedBasis);
    if (!item) return { unsupported: true, scene: key };
    item.program = sha(item.shader);
    item.field = fieldIdentity(item);
  }
  cache.delete(key);
  cache.set(key, item);
  if (cache.size > 4) cache.delete(cache.keys().next().value);
  const result = {
    scene: key,
    field: item.field,
    posedSource: item.posedSource ?? 0,
    program: item.program,
    method: item.method,
    stats: item.stats,
    cached,
    compileMs: performance.now() - start,
    algebra: { factors: 0, solves: 0, applications: 0 },
  };
  if(!cached && item.stats.collectiveSolves){
    result.algebra.solves+=item.stats.collectiveSolves;
    result.algebra.factors+=(item.stats.newGeometryFactors??item.stats.collectiveSolves)+(item.stats.newMaterialFactors??0);
  }
  if (
    old &&
    old.field === previousField &&
    old.program === item.program &&
    item.geo.length === old.geo.length
  ) {
    const records = changedRecords(old, item, true);
    return {
      ...result,
      previous,
      previousField: old.field,
      bankWords: item.bank.length,
      records: records.map(({ name, start, words }) => ({ name, start, bytes: binary ? words : encode(words) })),
    };
  }
  return { ...result, geo: binary ? item.geo : encode(item.geo), bank: binary ? item.bank : encode(item.bank), shader: item.shader };
}
for await (const line of createInterface({ input: process.stdin })) {
  const binary = line.startsWith('@binary ');
  let result;
  try {
    result = await reply(JSON.parse(binary ? line.slice(8) : line), binary);
  } catch (err) {
    process.stderr.write(String(err.stack) + '\n');
    result = { error: err.message };
  }
  if (binary) {
    const bytes = encodeFieldPacket(result);
    process.stdout.write(String(bytes.length) + '\n');
    process.stdout.write(bytes);
  } else {
    process.stdout.write(JSON.stringify(result) + '\n');
  }
}
