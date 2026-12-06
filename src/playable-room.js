import publishedFields from '../assets/lighting/published.json' with { type: 'json' };
import { PhysicalRenderer, sameValue } from './room-display.js';
import { residentRoom } from './resident-room.js';
import { lightWork } from './light-work.js';
import { DEFAULT_LAMP_RGB } from './lamp.js';

import { continuousTransfer, onlySourcePowersChanged } from './mixed/continuous-transfer.js';
import { exteriorChange } from './mixed/exterior-source-change.js';
import { bindSceneSphereApertures, sceneSphereApertures } from './mixed/scene-sphere-apertures.js';
import { usesDirectionalTransport, supportsRectangleField } from './mixed/support.js';
import { decodeFieldPacket, fieldMediaType } from './field-packet.js';

const noWork = () => ({ sceneCompilations: 0, transferIntegrations: 0, equilibriumSolves: 0 });
async function signature(scene) {
  const data = new TextEncoder().encode(JSON.stringify(['absolute-sheet-edges-v3', scene]));
  const digest = await crypto.subtle.digest('SHA-256', data);
  return Array.from(new Uint8Array(digest), (n) => n.toString(16).padStart(2, '0')).join('');
}
function source(scene, authoredScale) {
  const scale = authoredScale ?? scene.lampRGB[0] / DEFAULT_LAMP_RGB[0];
  if (
    scale > 0 &&
    scene.lampRGB.every((v, k) => v === scale * DEFAULT_LAMP_RGB[k]) &&
    scene.rectangles.every((s) => !s.emission) &&
    scene.roundedBoxes.every((s) => !s.emission)
  )
    return { room: { ...scene, lampRGB: DEFAULT_LAMP_RGB }, scale };
  return { room: scene, scale: 1 };
}
const assets = new URL('../assets/lighting/', import.meta.url);
let catalog;
async function packet(room, key, previous, previousField, basisScene, basisRoom) {
  const entries = await (catalog ??= fetch(new URL('index.json', assets))
    .then((r) => (r.ok ? r.json() : []))
    .catch(() => []));
  if ((!previous || usesDirectionalTransport(room)) && entries.includes(key)) {
    const published = publishedFields[key];
    const r = await fetch(new URL((published ?? key) + '.json.gz', assets));
    if (r.ok) {
      const p = await new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).json();
      if (published && p.field !== published) throw Error('Published field differs from the scene catalog');
      return { ...p, cached: true, compileMs: 0 };
    }
  }
  const res = await fetch(new URL('../api/lighting', import.meta.url), {
    method: 'POST',
    headers: { 'content-type': 'application/json', accept: fieldMediaType },
    body: JSON.stringify({ scene: key, room, previous, previousField, basisScene, basisRoom }),
  });
  if (res.status === 404 || res.status === 501)
    return { unsupported: true, scene: key, reason: 'Start the local app with npm start to prepare edits.' };
  if (!res.ok) throw Error('Room preparation failed (HTTP ' + res.status + ').');
  const result = res.headers.get('content-type') === fieldMediaType
    ? decodeFieldPacket(await res.arrayBuffer()) : await res.json();
  if (result.error) throw Error(result.error);
  return result;
}

export class PlayableRoom {
  constructor(target, {
    acceleratedProjection = true, lightingZones = true, opticalAudit = false, portalDomains = true,
    viewRegions = true, hullTerms = 'candidates', pairDomains = ['ordered', 'candidates', 'sections', 'source-spans'].includes(hullTerms), observePreparation,
  } = {}) {
    this.target = target;
    this.acceleratedProjection = acceleratedProjection;
    this.optics = {lightingZones,opticalAudit,portalDomains,pairDomains,hullTerms,viewRegions,observePreparation};
    this.recentApproximateScenes = new Map();
    this.exact = new PhysicalRenderer(target);
    this.gpuCanvas = document.createElement('canvas');
    this.version = 0;
    this.reportedMeshPackets = new WeakSet();
  }
  interrupt() {
    this.version++;
    this.exact.interrupt();
    this.gpuCanvas.remove();
    this.poolCanvas?.remove();
    this.meshCanvas?.remove();
    this.motion?.canvas.remove();
    this.target.dataset.published = 'false';
  }
  // Explicit Stage 4 translation trial. An ordinary unprepared scene continues
  // to use its own complete field. Restrict the model to its authenticated inputs.
  async prepareTranslation(rooms, packets, camera, options) {
    const base=structuredClone(rooms[0]), changed=[];
    for(let i=0;i<base.roundedBoxes.length;i++){
      const moved=rooms[1].roundedBoxes[i];
      if(moved && !sameValue(base.roundedBoxes[i].center,moved.center)){
        changed.push(i);base.roundedBoxes[i].center=moved.center;
      }
    }
    if(changed.length!==1 || !sameValue(base,rooms[1]))throw Error('Expected one translated body.');
    const keys=await Promise.all(rooms.map(signature));
    if(keys.some((key,i)=>key!==packets[i].scene))throw Error('Field does not describe the translation endpoint.');
    const {prepareMaterialMotion}=await import('./mixed/material-motion.js');
    const version=this.version;
    const next=await prepareMaterialMotion(document.createElement('canvas'),packets,camera,options);
    if(version!==this.version){next.close();throw new DOMException('Preparation interrupted','AbortError');}
    this.motion?.canvas.remove();this.motion?.close();this.motion=next;
    return {count:next.count,triangles:next.triangles,program:next.program,
      at:(t,capture=false)=>({transport:'prepared-translation',motion:next,t,capture})};
  }
  async projectRectangleField(scene,camera,size,current){
    const previous=this.preparedField, previousScene=this.rectangleScene;
    let changedPoints,viewBounds,work=noWork(),compileMs=0;
    if(!sameValue(this.rectangleScene,scene)){
      const start=performance.now(),before={...lightWork};
      const {prepareRectangleField,rectangleFieldShader,rectangleEditBounds,projectEditBounds}=await import('./rectangle-field-packet.js');
      current();
      const prepared=prepareRectangleField(scene);
      this.preparedField=null;
      this.rectangleScene=null;
      if(!prepared){this.rectangleScene=structuredClone(scene);return;}
      this.scene=null;this.approximate=false;this.unavailable=null;
      if(this.program!=='rectangular-aperture'||!this.gpu){
        this.gpu?.close();this.gpu=null;this.key=this.program=this.field=null;
        let next;
        try{
          next=await residentRoom(this.gpuCanvas,rectangleFieldShader,true,this.acceleratedProjection,
            {...this.optics,completePixel:true});
        }catch(error){
          if(error.message!=='A WebGPU adapter is required to display this room.')throw error;
          this.rectangleAdapterMissing=true;
          return;
        }
        try{current();}catch(error){next.close();throw error;}
        this.gpu=next;this.program='rectangular-aperture';
      }
      if(previous?.wholeSheets && prepared.wholeSheets)changedPoints=rectangleEditBounds(previousScene,scene);
      viewBounds=projectEditBounds;
      this.gpu.install(prepared);
      this.rectangleScene=structuredClone(scene);
      this.preparedField=prepared;
      this.rectangleRevision=(this.rectangleRevision??0)+1;
      this.field=this.key='rectangular-aperture/'+this.rectangleRevision;
      compileMs=performance.now()-start;
      this.preparation={ms:compileMs,cells:prepared.cellCount,cornerLists:prepared.cornerLists,
        fieldBytes:prepared.bank.byteLength,geometryBytes:prepared.geo.byteLength};
      work=Object.fromEntries(Object.keys(before).map(k=>[k,lightWork[k]-before[k]]));
    }
    if(!this.preparedField)return;
    const start=performance.now();
    const changes=viewBounds?.(changedPoints,camera,...size);
    let counters;
    try{
      counters=await this.gpu.project(scene,camera,size,1,0,false,{previous,current:this.preparedField,changes});
    }catch(error){
      this.gpu.close();this.gpu=null;this.rectangleScene=this.preparedField=null;
      this.program=this.key=this.field=null;this.gpuCanvas.remove();
      this.target.dataset.published='false';
      throw error;
    }
    current();
    this.exact.present({published:false},size);
    if(this.gpuCanvas.parentNode!==this.target)this.target.append(this.gpuCanvas);
    const method='Prepared rectangular aperture';
    Object.assign(this.target.dataset,{published:'true',method,scene:this.key,program:this.program,field:this.field,
      lightWork:JSON.stringify(work),gpu:JSON.stringify(counters),preparation:JSON.stringify(this.preparation),
      adapter:JSON.stringify(this.gpu.adapter)});
    return {published:true,method,compileMs,viewMs:performance.now()-start,work,counters};
  }
  physicalTransfer(scene=this.scene) {
    if(!scene || !usesDirectionalTransport(scene))return;
    if(!this.physicalScene || !sameValue(this.physicalScene,scene)){
      const powersOnly=onlySourcePowersChanged(this.physicalScene,scene,sameValue);
      const change = !powersOnly && exteriorChange(this.physicalScene, scene, sameValue);
      const motion = change?.moved !== undefined && !change.colors.length
        ? { id: change.moved, from: this.physicalScene.rectangles[change.moved].center }
        : undefined;
      if(!powersOnly)this.airGeometry=change?.moved !== undefined
        ? {exteriorMotion:this.airGeometry?.exteriorMotion} : {};
      const prior=this.physicalOperations?.sphereApertures;
      // The resident window indexes its solids by identity. The comparison
      // above proves that only emitter RGB changed in this geometry epoch.
      this.physicalScene=powersOnly ? {
        ...this.physicalScene,
        rectangles:scene.rectangles.map((r,i)=>sameValue(r,this.physicalScene.rectangles[i])
          ? this.physicalScene.rectangles[i] : structuredClone(r)),
      } : structuredClone(scene);
      this.physicalOperations=continuousTransfer(this.physicalScene,this.physicalKernel??={},this.airGeometry);
      if (motion) {
        const current = this.physicalOperations, to = this.physicalScene.rectangles[motion.id].center;
        let difference;
        current.previousExteriorMotion = () => {
          if (difference === undefined) difference = current.exteriorMotion?.between(motion.id, motion.from, to) ?? null;
          return difference;
        };
      }
      this.physicalOperations.sphereApertures=powersOnly && prior ? prior : sceneSphereApertures(this.physicalScene,prior);
    }
    return this.physicalOperations;
  }
  async render(scene, camera, size, authoredScale, adaptive = false) {
    const version = this.version;
    const current = () => {
      if (version !== this.version) throw new DOMException('Frame interrupted', 'AbortError');
    };
    if(scene.transport==='prepared-translation' || scene.transport==='external-mesh' || scene.transport==='paddle-pool'){
      this.rectangleScene=null;
      this.preparedField=null;
    }
    if(scene.transport==='prepared-translation'){
      if(!this.motion || scene.motion!==this.motion)throw Error('Motion field is no longer resident.');
      const serial=this.motionSerial=(this.motionSerial??0)+1;
      const result=await this.motion.project(scene.t,camera,size,scene.capture);
      current();
      if(serial!==this.motionSerial)throw new DOMException('Superseded translation','AbortError');
      this.gpuCanvas.remove();this.meshCanvas?.remove();this.poolCanvas?.remove();
      this.exact.present({published:false},size);
      if(this.motion.canvas.parentNode!==this.target)this.target.append(this.motion.canvas);
      Object.assign(this.target.dataset,{published:'true',method:'Stage 4 material translation',scene:String(scene.t),
        program:this.motion.program,field:this.motion.program+'/'+scene.t,lightWork:JSON.stringify(noWork())});
      return {...result,work:noWork()};
    }
    this.motionSerial=(this.motionSerial??0)+1;
    this.motion?.canvas.remove();
    if(this.mesh && scene.transport!=='external-mesh'){
      this.mesh.close();this.mesh=null;this.meshCanvas.remove();this.meshCanvas=null;
    }
    if(scene.transport==='external-mesh'){
      if(this.pool){this.pool.close();this.pool=null;this.poolCanvas.remove();this.poolCanvas=null;}
      this.gpuCanvas.remove();this.exact.present({published:false},size);
      if(!this.mesh){
        const {createMeshProjector}=await import('./mesh/projector.js');current();
        this.meshCanvas=document.createElement('canvas');this.mesh=await createMeshProjector(this.meshCanvas);
      }
      current();
      const packet=scene.packet,result=await this.mesh.project(packet,camera,size,authoredScale??1);
      current();
      const fresh=!this.reportedMeshPackets.has(packet);this.reportedMeshPackets.add(packet);
      result.work=fresh?{sceneCompilations:1,transferIntegrations:packet.stats.transferIntegrations,equilibriumSolves:packet.stats.equilibriumSolves}:noWork();
      result.compileMs=fresh?packet.stats.compileMs:0;
      if(this.meshCanvas.parentNode!==this.target)this.target.append(this.meshCanvas);
      Object.assign(this.target.dataset,{published:'true',method:result.method,scene:'external-mesh',field:packet.key,
        program:'imported-matte',lightWork:JSON.stringify(result.work),gpu:JSON.stringify(result.counters),
        preparation:JSON.stringify(packet.stats),adapter:JSON.stringify(this.mesh.adapter)});
      return result;
    }
    if (scene.transport === 'paddle-pool') {
      this.gpuCanvas.remove();
      this.exact.present({published:false},size);
      if(!this.pool){
        const {createPoolProjector}=await import('./pool/projector.js');
        current();
        this.poolCanvas=document.createElement('canvas');
        this.pool=await createPoolProjector(this.poolCanvas);
      }
      current();
      const result=await this.pool.project(scene,camera,size,authoredScale??1,current);
      current();
      if(this.poolCanvas.parentNode!==this.target)this.target.append(this.poolCanvas);
      const setting=scene.setting??'pool',field=[scene.stroke,scene.time,scene.offset,scene.angle];
      if(setting!=='pool')field.unshift(setting);
      Object.assign(this.target.dataset,{published:'true',method:result.method,scene:setting==='pool'?'paddle-pool':setting,
        field:field.join('/'),program:'pool-gallery',
        lightWork:JSON.stringify(result.work),gpu:JSON.stringify(result.counters),
        preparation:JSON.stringify(result.preparation),adapter:JSON.stringify(this.pool.adapter)});
      return result;
    }
    if(this.pool){
      this.pool.close();this.pool=null;this.poolCanvas.remove();this.poolCanvas=null;
    }
    let admission;
    if(navigator.gpu && !this.rectangleAdapterMissing && supportsRectangleField(scene)){
      const before={...lightWork},start=performance.now();
      const result=await this.projectRectangleField(scene,camera,size,current);
      if(result)return result;
      if(lightWork.sceneCompilations!==before.sceneCompilations){
        admission={ms:performance.now()-start,work:Object.fromEntries(Object.keys(before).map(k=>[k,lightWork[k]-before[k]]))};
      }
    }else{
      this.rectangleScene=null;
      this.preparedField=null;
    }
    if(this.program==='rectangular-aperture'){
      this.gpu?.close();this.gpu=null;this.program=this.key=this.field=null;
    }
    let work = noWork(),
      compileMs = 0;
    const changed = !sameValue(this.scene, scene);
    if (!changed && this.unavailable) return { ...this.unavailable, work: noWork(), compileMs: 0 };
    let lampEdit;
    if(changed && this.approximate && this.scene && this.gpu){
      const start=performance.now();
      lampEdit=this.gpu.updateLights?.(this.scene,scene,sameValue);
      if(lampEdit){
        this.scene=structuredClone(scene);this.normalized={room:this.scene,scale:1};
        this.localLampRevision=this.lampSerial=(this.lampSerial??0)+1;
        compileMs=performance.now()-start;
        work.sceneCompilations=Number(lampEdit.moved);
      }
    }
    if ((changed && !lampEdit) || !this.approximate) {
      scene = changed ? structuredClone(scene) : this.scene;
      this.unavailable = null;
      if (changed) this.gpuCanvas.remove();
      const normalized = source(scene, authoredScale),
        key = await signature(normalized.room);
      current();
      this.approximate = false;
      const mixed = usesDirectionalTransport(scene);
      let enclosure, exteriorLayers, roomFlights, roomResponse;
      const sphere = mixed && scene.roundedBoxes.some(b=>b.material?.kind==='dielectric' && b.halfSize.every(h=>h===b.radius));
      // A finite window can illuminate the room without any ball.
      // Only the sphere packet binding requires a sphere.
      if(sphere || (mixed && scene.media?.length === 1 && scene.rectangles?.some(r=>r.material?.kind==='thinGlass'))){
        // The normalized snapshot differs only in lamp power. Bind the same
        // geometric object for later mirror/hidden queries and packet setup.
        const field=this.physicalTransfer(scene);
        if(sphere)bindSceneSphereApertures(normalized.room,field.sphereApertures);
        enclosure=field.enclosedMaterialBounds;
        exteriorLayers=field.exteriorLayers;
        roomFlights=field.roomFlights;
        roomResponse=field.roomResponse;
      }
      // An exact preparation's refusal depends on the authored optical inputs.
      // Keep a small set of previously published approximations for revisits.
      // The full comparison also distinguishes source intensity and error limits.
      const admissionKey = key + '/' + normalized.scale;
      const prior = this.recentApproximateScenes.get(admissionKey);
      const revisiting = prior !== undefined && sameValue(prior, scene);
      if (changed && (mixed || revisiting)) this.exact.present({ published: false }, size);
      // A resident bank can be reused at another source intensity, while
      // acceptance against an absolute error budget depends on that intensity.
      const exact = mixed || revisiting
        ? { published: false, compileMs: 0, work: noWork() }
        : await this.exact.render(scene, camera, size);
      current();
      if(admission){
        for(const [k,n] of Object.entries(admission.work))exact.work[k]+=n;
        exact.compileMs+=admission.ms;
        this.target.dataset.lightWork=JSON.stringify(exact.work);
      }
      if (!exact.published && scene.maxRadianceError !== undefined) {
        this.scene = scene;
        this.unavailable = { ...exact, reason:exact.reason??'The requested mixed field has no certified uniform error bound.',
          ...(enclosure && {enclosedMaterialBounds:enclosure,exteriorLayers,roomFlights,roomResponse}) };
        this.target.dataset.method = 'unresolved';
        return this.unavailable;
      }
      if (exact.published) {
        this.scene = scene;
        this.target.dataset.method = 'exact compiler';
        return exact;
      }
      work = exact.work;
      compileMs = exact.compileMs;
      if (!this.gpu || this.key !== key || this.localLampRevision) {
        this.optics.observePreparation?.('packetStart');
        const result = await packet(normalized.room, key, this.localLampRevision?undefined:this.key, this.localLampRevision?undefined:this.field,
          mixed ? this.key : undefined, mixed ? this.packetRoom : undefined);
        this.optics.observePreparation?.('packetReady', {cached: result.cached, field: result.field, program: result.program});
        current();
        if (result.scene !== key) throw Error('Lighting does not describe the current room.');
        if (result.unsupported) {
          this.scene = scene;
          this.target.dataset.method = 'unresolved';
          this.unavailable = { ...exact, reason: result.reason ?? exact.reason,
            ...(enclosure && {enclosedMaterialBounds:enclosure,exteriorLayers,roomFlights,roomResponse}) };
          return this.unavailable;
        }
        try {
          if (result.records) {
            if (!this.gpu || result.previous !== this.key || result.program !== this.program ||
                (result.previousField !== undefined && result.previousField !== this.field))
              throw Error('Resident field update has a different base.');
            this.gpu.patch(result.records, result.bankWords, normalized.room,result.stats);
          } else {
            if (!this.gpu || this.program !== result.program) {
              this.gpu?.close();
              this.gpu = null;
              this.key = null;
              const device = await residentRoom(this.gpuCanvas, result.shader, result.stats.mixedProjection, this.acceleratedProjection,this.optics);
              if (version !== this.version) {
                device.close();
                current();
              }
              this.gpu = device;
            }
            this.gpu.install(result,normalized.room);
          }
        } catch (error) {
          this.gpu?.close();
          this.gpu = null;
          this.key = this.field = this.program = null;
          throw error;
        }
        this.localLampRevision=0;
        this.posedSource = result.posedSource ?? 0;
        this.program = result.program;
        this.field = result.field;
        this.key = key;
        this.packetRoom = normalized.room;
        if (!result.cached && !result.stats.frozen) {
          work = {
            ...work,
            sceneCompilations:work.sceneCompilations+1,
            equilibriumSolves: work.equilibriumSolves + result.algebra.solves + result.algebra.applications,
            factors: result.algebra.factors,
            transferIntegrations: result.stats.oneLegIntegrations === undefined ? null : work.transferIntegrations + result.stats.oneLegIntegrations,
            sourceIntegrations: result.stats.sourceIntegrations,
            exactTransferIntegrations: work.transferIntegrations,
            retracedChords: result.stats.retracedChords,
          };
        }
        this.preparation = { cached: result.cached, ms: result.compileMs, ...result.stats };
        this.method = result.method;
        compileMs += result.compileMs;
      }
      this.scene = scene;
      this.normalized = normalized;
      this.approximate = true;
      if (!mixed && scene.maxRadianceError === undefined) {
        this.recentApproximateScenes.delete(admissionKey);
        this.recentApproximateScenes.set(admissionKey, scene);
        if (this.recentApproximateScenes.size > 8)
          this.recentApproximateScenes.delete(this.recentApproximateScenes.keys().next().value);
      }
    }
    const start = performance.now();
    let counters;
    try {
      counters = await this.gpu.project(
        this.normalized.room,
        camera,
        size,
        this.normalized.scale,
        this.posedSource,
        adaptive,
      );
    } catch (error) {
      this.gpu?.close();
      this.gpu = null;
      this.key = null;
      this.scene = null;
      this.gpuCanvas.remove();
      this.target.dataset.published = 'false';
      throw error;
    }
    current();
    if (this.gpuCanvas.parentNode !== this.target) this.target.append(this.gpuCanvas);
    Object.assign(this.target.dataset, {
      published: 'true',
      method: this.method,
      scene: this.localLampRevision?this.key+'/lamp/'+this.localLampRevision:this.key,
      program: this.program,
      field: this.localLampRevision?this.field+'/lamp/'+this.localLampRevision:this.field,
      adapter: JSON.stringify(this.gpu.adapter),
      lightWork: JSON.stringify(work),
      gpu: JSON.stringify(counters),
      preparation: JSON.stringify(this.preparation),
      lampEdit: JSON.stringify(lampEdit??null),
    });
    return {
      published: true,
      approximate: true,
      ...(lampEdit?{lampEdit}:{}),
      method: this.method,
      compileMs,
      viewMs: performance.now() - start,
      ...(counters.samplingPending ? {samplingReady:this.gpu.samplingReady} : {}),
      work,
    };
  }
  dispose() {
    this.interrupt();
    this.gpu?.close();
    this.mesh?.close();
    this.motion?.close();
    this.pool?.close();
    this.exact.dispose();
  }
}
