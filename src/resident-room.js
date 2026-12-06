// Camera changes reuse the resident optical field. Certified primary owners
// are projection data and are reused at the same pose and aspect ratio.
import { projectedDisplayPipeline } from './projected-display.js';
import { projectedRoomShader } from './room-projection.js';
import { matteSamplingShader } from './matte-sampling.js';
import { checkedCameraProjection } from './mixed/projection.js';
import { mixedCameraOwners, mixedPrimaryShader } from './mixed/primary-regions.js';
import { viewRegionShader, residentViewRegions } from './mixed/view-regions.js';
import { opticalAuditShader, projectionAudit } from './mixed/optical-audit.js';
import { zoneLayout, zoneShader, residentLightingZones } from './mixed/lighting-zones.js';
import {packetDomains,displacedMedia} from './mixed/packet-domains.js';
import {wholeViewShader} from './mixed/whole-view-shader.js';
import {segmentPencilShader} from './mixed/segment-pencils.js';
import {wholeProjector} from './mixed/whole-projector.js';
import {rectVertices} from './sheet-geometry.js';
import {sheetLampEdit} from './mixed/independent-sheet-supply.js';
import {prepareSheetField,sheetPacketLayout} from './mixed/sheet-field.js';
import {createForwardSurfaceReader} from './mixed/forward-surface-reader.js';
import {commonSourceGain,registeredSpectrum} from './mixed/registered-spectrum.js';
import {selectSourcePort,drawSourcePort} from './mixed/source-sphere-port.js';
import {forwardSphereDevice,forwardSphereOperands} from './mixed/forward-sphere-device.js';
import {prepareRegionTransport} from './mixed/sphere-region-field.js';
import {sheetDevice} from './mixed/sheet-field-device.js';
import {sceneGeometry} from './mixed/region-geometry.js';
import { streamedApertureShader } from './mixed/streamed-apertures.js';
import { viewBytes } from './field-camera.js';
import { primaryBounds, primaryRegions, primaryRegionShader, regionSide } from './primary-regions.js';

function words(base64) {
  if (base64 instanceof Float32Array) return base64;
  const bytes = Uint8Array.fromBase64
    ? Uint8Array.fromBase64(base64)
    : Uint8Array.from(atob(base64), (c) => c.charCodeAt(0));
  if (bytes.byteLength % 4) throw Error('Incomplete compiled response word');
  return new Float32Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 4);
}
export async function residentRoom(canvas, shader, projected = false, accelerate = true, {
  lightingZones = true, opticalAudit = false, portalDomains = true, viewRegions = true, completePixel = false,
  hullTerms = 'candidates', pairDomains = ['ordered', 'candidates', 'sections', 'source-spans'].includes(hullTerms), observePreparation,
} = {}) {
  const adapter = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' });
  if (!adapter) throw Error('A WebGPU adapter is required to display this room.');
  const fieldLimit=Math.min(adapter.limits.maxStorageBufferBindingSize,adapter.limits.maxBufferSize);
  const device = await adapter.requestDevice(accelerate && viewRegions===true?
    {requiredLimits:{maxStorageBufferBindingSize:fieldLimit,maxBufferSize:fieldLimit}}:{});
  const context = canvas.getContext('webgpu');
  const format = navigator.gpu.getPreferredCanvasFormat();
  let closed = false,
    lost;
  device.lost.then((reason) => {
    if (!closed) lost = reason.message || 'GPU device lost';
  });
  try {
    const source = projected
      ? accelerate
        ? checkedCameraProjection(shader)
        : shader
      : projectedRoomShader(shader);
    const program = projected || !accelerate ? source : primaryRegionShader(source);
    const apertures = projected && accelerate ? streamedApertureShader(source) : source;
    const opticalLayout = projected && accelerate ? zoneLayout(shader) : null;
    const viewSource = viewRegions && opticalLayout && apertures.includes('else if(kind==4){')
      ? viewRegionShader(apertures) : apertures;
    const posed = viewSource !== apertures;
    const whole = posed && viewRegions===true && lightingZones;
    const sheetLayout=projected && accelerate && viewRegions===true && lightingZones && sheetPacketLayout(shader);
    const sheetPrograms={};
    let sheet,retainedSheets,lampFields,sourceBasis,independentSupply=false;
    const pencils = posed && viewRegions==='pencils';
    const owners = pencils ? segmentPencilShader(viewSource,opticalLayout.shapes) : posed ? viewSource : projected && accelerate ? mixedPrimaryShader(apertures) : apertures;
    const layout = owners !== apertures && lightingZones ? opticalLayout : null;
    const activeHull=whole?false:hullTerms,activePairs=whole?false:pairDomains;
    const mixedSource = zoneShader(owners, layout, activePairs, activeHull);
    let zones = mixedSource !== owners ? residentLightingZones(device, layout, mixedSource, opticalAudit, portalDomains, activePairs, activeHull) : null;
    let mixedProof = owners !== apertures ? (posed ? residentViewRegions(device,opticalLayout,whole?displacedMedia(shader):null,whole?packetDomains(shader):null,pencils) : mixedCameraOwners(device)) : null;
    const auditedLayout = opticalAudit ? zoneLayout(shader) : null;
    const auditedPaths=auditedLayout?.paths??0, auditedShapes=auditedLayout?.shapes??0;
    const [auditMode,selectedPath] = typeof opticalAudit==='string' ? opticalAudit.split(':') : ['scalar'];
    let audit = opticalAudit && mixedProof && !whole ? projectionAudit(device, auditedPaths, auditMode, auditedShapes) : null;
    let module, pipeline, countedProgram, fragmentCheck, matteCheck, linearTexture;
    const canCertify = program !== source;
    let proof, geometryWords, shapeCount, boxes, proofKey;
    const compilationError = async (error) => {
      const info = await module.getCompilationInfo();
      const messages = info.messages
        .filter((m) => m.type === 'error')
        .map((m) => m.lineNum + ' ' + m.message);
      if (messages.length) throw Error(messages.join('\n'));
      throw error;
    };
    let compute, projectionFallback;
    async function prepareGeneralProjection() {
      const projectionSource = whole?wholeViewShader(shader,Boolean(opticalAudit),true):audit ? opticalAuditShader(mixedSource, auditedPaths, auditMode, auditedShapes, Number(selectedPath)) : mixedSource;
      countedProgram = audit || whole ? crypto.subtle.digest('SHA-256', new TextEncoder().encode(projectionSource))
        .then(hash => Array.from(new Uint8Array(hash), byte => byte.toString(16).padStart(2,'0')).join('')) : null;
      observePreparation?.('projectionSelected', {mode: whole ? 'whole' : pencils ? 'pencils' : posed ? 'staged' : 'other'}, projectionSource);
      module = device.createShaderModule({ code: projectionSource });
      if (projected && shader.includes('fn cameraSamples(')) {
        const { cameraProjector } = await import('./mixed/camera-projector.js');
        const checked = source !== shader;
        const projectedModule=module;
        const prepareProjection = () => cameraProjector(
          device,
          module,
          shader.includes('fn filletMask('),
          checked,
          checked ? 64 : 32,
          Boolean(mixedProof), Boolean(zones), audit, module===projectedModule && mixedSource.includes('fn cameraTerminalSamples(') ? 4 : 8, module===projectedModule && mixedSource.includes('fn cameraTerminalSamples('),
          module===projectedModule && mixedSource.includes('override COMPILED_CONTOUR_CORNERS'),
        );
        try {
          compute = whole ? await wholeProjector(device,module,Boolean(opticalAudit),Boolean(zones)) : await prepareProjection();
        } catch (error) {
          if (mixedSource === source || audit || whole) await compilationError(error);
          projectionFallback = error.message;
          mixedProof?.buffer.destroy();
          mixedProof = null;
          zones = null;
          module = device.createShaderModule({ code: source });
          compute = await prepareProjection().catch(compilationError);
        }
      }
      if (!compute) pipeline = await renderPipeline(module).catch(compilationError);
      if (accelerate && !compute) {
        const { projectionCompletion } = await import('./mixed/projection-completion.js');
        if (projected) {
          fragmentCheck = await projectionCompletion(device);
          if (linearTexture) fragmentCheck.resize(linearTexture);
        } else matteCheck = await projectionCompletion(device);
      }
    }
    // Installation recognizes a complete field from the packet geometry.
    // Compile the general pipelines on their first use, including after an edit.
    let generalReady;
    if (!sheetLayout) await prepareGeneralProjection();
    function renderPipeline(module) {
      const target = projected
        ? {
            format: 'rgba16float',
            blend: completePixel ? undefined : {
              color: { srcFactor: 'one', dstFactor: 'one' },
              alpha: { srcFactor: 'one', dstFactor: 'one' },
            },
          }
        : { format };
      return device.createRenderPipelineAsync({
        layout: 'auto',
        vertex: { module, entryPoint: 'vs' },
        fragment: { module, entryPoint: 'fs', targets: [target] },
        primitive: { topology: 'triangle-list' },
      });
    }
    let optimized, optimizedGroup, hasOwners = false, projectionReady;
    // The first frame uses the original pipeline. Start specialization when
    // this resident program is observed again, so immediately switching rooms
    // does not put unused shader compilations ahead of the new view.
    async function specialize() {
      await new Promise((resolve) => setTimeout(resolve, 0));
      if (closed || lost) return;
      const start = performance.now();
      try {
        const next = await renderPipeline(device.createShaderModule({ code: program }));
        if (closed || lost) return;
        optimizedGroup = bindGroup(next.getBindGroupLayout(0), true);
        optimized = next;
      } catch (error) {
        if (!closed) counters.proofError = error.message;
      } finally {
        counters.proofCompileMs = performance.now() - start;
      }
    }
    let adaptivePipeline, adaptiveGroup, adaptiveReady, samplingFinished = false;
    async function prepareMatteSampling() {
      await new Promise((resolve) => setTimeout(resolve, 0));
      if (closed || lost) return;
      const start = performance.now();
      try {
        const code = matteSamplingShader(program);
        if (!code) return;
        const pipeline = await renderPipeline(device.createShaderModule({ code }));
        if (!closed && !lost) {
          adaptiveGroup = bindGroup(pipeline.getBindGroupLayout(0), true);
          adaptivePipeline = pipeline;
        }
      } catch (error) {
        counters.adaptiveError = error.message;
      } finally {
        counters.adaptiveCompileMs = performance.now() - start;
      }
    }
    let resolveGroup, resolvePipeline, clearPixels, completedField, completedView;
    if(completePixel){
      const clearModule=device.createShaderModule({code:`
        @vertex fn vs(@builtin(vertex_index) i:u32)->@builtin(position) vec4f{
          let p=vec2f(f32((i<<1u)&2u),f32(i&2u));return vec4f(p*2-1,0,1);
        }
        @fragment fn fs()->@location(0) vec4f{return vec4f(0);}`});
      clearPixels=await device.createRenderPipelineAsync({layout:'auto',vertex:{module:clearModule,entryPoint:'vs'},
        fragment:{module:clearModule,entryPoint:'fs',targets:[{format:'rgba16float'}]},primitive:{topology:'triangle-list'}});
    }
    let matteFilm, zeroBlock;
    if (projected) {
      resolvePipeline = await projectedDisplayPipeline(device,format);
    }
    context.configure({ device, format, alphaMode: 'opaque',
      usage: GPUTextureUsage.RENDER_ATTACHMENT | (matteCheck ? GPUTextureUsage.COPY_DST : 0) });
    const uniform = device.createBuffer({
      size: sheetLayout ? 240 : 176,
      usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST,
    });
    const targets = {};
    const widths = { geo: 44, bank: 4 };
    const counters = {
      geometryBytes: 0,
      coefficientBytes: 0,
      cameraBytes: 0,
      deviceCopyBytes: 0,
      frames: 0,
      frameReadbacks: 0,
      proofUploads: 0,
      proofBytes: 0,
      proofMs: 0,
      proofDraws: 0,
    };
    const fragmentStats = { completionPasses: 0, completionCheckBytes: 0, retriedTiles: 0 };
    let group;
    function write(name, start, data) {
      device.queue.writeBuffer(targets[name], start * 4, data);
      counters[name === 'geo' ? 'geometryBytes' : 'coefficientBytes'] += data.byteLength;
      if (mixedProof && name === 'geo') mixedProof.writeGeometry(start, data, targets.geo.size / 4);
      if (mixedProof && name === 'bank') mixedProof.writeBank(start, data, targets.bank.size / 4);
      if (canCertify && name === 'geo') {
        if (!start && data.byteLength === targets.geo.size) geometryWords = data.byteLength === data.buffer.byteLength ? data : data.slice();
        else geometryWords.set(data, start);
        boxes = null;
      }
      if (canCertify && name === 'bank' && !start && shapeCount !== data[1]) {
        shapeCount = data[1];
        boxes = null;
      }
    }
    function bindGroup(layout, includeProof) {
      const entries = [targets.geo, uniform, targets.bank].map((buffer, binding) => ({
        binding,
        resource: { buffer },
      }));
      if (includeProof) entries.push({ binding: 5, resource: { buffer: proof } });
      if (mixedProof) entries.push({ binding: 5, resource: { buffer: mixedProof.buffer } });
      if(whole) entries.push({binding:7,resource:{buffer:mixedProof.materialBuffer}},{binding:8,resource:{buffer:compute.contourBasis}});
      if(audit) entries.push({binding:7,resource:{buffer:audit.buffer}});
      if(zones) entries.push({binding:6,resource:{buffer:zones.buffer}});
      return device.createBindGroup({ layout, entries });
    }
    function bind() {
      if (!compute && !pipeline) return;
      group = bindGroup(compute?.inputs ?? pipeline.getBindGroupLayout(0), false);
      if (adaptivePipeline) adaptiveGroup = bindGroup(adaptivePipeline.getBindGroupLayout(0), true);
      if (optimized) optimizedGroup = bindGroup(optimized.getBindGroupLayout(0), true);
    }
    function allocate(name, size) {
      if (!size || size > Math.min(device.limits.maxBufferSize, device.limits.maxStorageBufferBindingSize))
        throw Error('Compiled field exceeds this device’s storage limit.');
      targets[name] = device.createBuffer({
        size,
        usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC,
      });
    }
    const lightReaders=new Set(),readerBytes=new Map(),sourcePorts=[],installedFamilies=new Map();
    function resetLightReaders(){
      for(const invalidate of lightReaders)invalidate();
      lightReaders.clear();readerBytes.clear();sourcePorts.length=0;installedFamilies.clear();
    }
    function installSheet(fields,authored,spectrum){
      resetLightReaders();
      sheet?.close();sheet=undefined;
      if(!sheetLayout)return;
      let spheres=0,rounded=false;
      for(let at=3;at<fields.geo.length;at+=44){
        if(fields.geo[at]<0)rounded=true;
        if(fields.geo[at]>0)spheres++;
      }
      if(spheres){
        const begin=performance.now(),work={};
        let transport;
        if(whole)transport=mixedProof.prepareRegionField(authored,spectrum?.memberships);
        else if(!rounded && spheres===1 && sheetLayout.mediumCount===1){
          const shapes=sceneGeometry(fields.geo,fields.bank);
          if(shapes.every(s=>s.r || s.kind===0 && s.emissionOnly))
            transport=prepareRegionTransport(shapes,fields.bank,sheetLayout,displacedMedia(shader),work);
        }
        for(const f of transport?.forwardSpheres.values()??[]){
          const material=f.gateFields.size && transport.prepareForwardMaterials?.();
          if(material){
            const {drawings,partialDrawings,store}=material;
            f.preparedMaterials=material;
            f.receiverSides=()=>f.materialDirectory(drawings,partialDrawings);
            const start=performance.now(),medium=f.prepareAmbient(work),solid=f.prepareSolidChords();
            observePreparation?.('forwardMediaReady',{setupMs:performance.now()-start,airBytes:medium?.data.byteLength,
              solidBytes:solid.data.byteLength,cells:solid.cells,boundaryTriangles:solid.boundaryTriangles,
              bins:solid.bins,storedCandidates:solid.storedCandidates,binTests:solid.boundaryBinTests});
            const family=f.prepareSourcePorts(spectrum?.families.get(f.ball.i),spectrum?.gain),sides=f.receiverSides(),bindings=new Map();
            f.readerOperands=medium && family.ports.length?forwardSphereOperands(f,true):undefined;
            installedFamilies.set(f.ball.i,family);
            for(const port of f.readerOperands?family.ports:[]){
              if(port.field.roomLegs.some(({target,side})=>!target.emissionOnly && sides[4*(2*target.i+side)+1]!==-9))continue;
              sourcePorts.push({...port,binding:async()=>{await f.prepareLightReader();return bindings.get(port);}});
              bindings.set(port,null);
            }
            observePreparation?.('sourceSpherePorts',{attempts:family.attempts,setupMs:family.setupMs,bound:bindings.size,reused:family.reused??0});
            let current=true,pending,reader;
            lightReaders.add(()=>{current=false;reader?.close();});
            f.prepareLightReader=()=>{
              if(!current)throw Error('Superseded sphere field');
              if(!pending)pending=createForwardSurfaceReader(device,shader,f,targets.geo,targets.bank).then(value=>{
                if(!current){value?.close();throw Error('Superseded sphere field');}
                if(value){
                  readerBytes.set(f,value.bytes);
                  for(const port of bindings.keys())bindings.set(port,value.prepareInteriorRegion(port.domain,1e-6,port.field));
                }
                return reader=value;
              }).catch(error=>{pending=undefined;throw error;});
              return pending;
            };
            observePreparation?.('forwardMaterialReady',{setupMs:material.ms,sides:drawings.size,bytes:store.store.data.byteLength,...material.counts});
          }
          observePreparation?.('forwardSphereAdmission',{id:f.ball.i,complete:f.complete,...f.dependencies(material?.drawings??transport.receiverDrawings)});
          if(!f.complete)continue;
          sheet=forwardSphereDevice(device,shader,f,targets.geo,targets.bank,uniform,opticalAudit,observePreparation);
          if(sheet){sheet.stats.installMs=performance.now()-begin;sheet.stats.preparation=work;return;}
        }
        return;
      }
      if(rounded)return;
      const start=performance.now(),shapes=sceneGeometry(fields.geo,fields.bank);
      const field=prepareSheetField(shapes,fields.bank,fields.geo,sheetLayout,authored);
      if(!field)return;
      sheet=sheetDevice(device,shader,field,targets.geo,targets.bank,uniform,Boolean(opticalAudit),observePreparation,sheetPrograms);
      if(!sheet)return;
      lampFields=fields;
      sheet.stats.installMs=performance.now()-start;
      observePreparation?.('sheetFieldReady',sheet.stats);
    }
    let spectralBasis;
    function updateLights(previous,next,equal){
      if(whole && !sheet && mixedProof.regionField && opticalLayout){
        const base=spectralBasis?.room??previous,gain=commonSourceGain(base,next,equal);
        if(gain){
          const basis=spectralBasis??registeredSpectrum(mixedProof.packetWords,opticalLayout,base);
          if(basis){
            basis.families??=new Map(installedFamilies);
            const memberships={partitions:mixedProof.regionField.donorPartitions,ready:mixedProof.fieldReady};
            const bank=basis.apply(gain);
            patch([{name:'bank',start:0,bytes:bank}],bank.length,next,undefined,{families:basis.families,gain,memberships});
            spectralBasis=basis;
            return {moved:false,commonSourceGain:gain,settledRGBRows:basis.rows,spectrumBytes:basis.bytes,bankUploadBytes:bank.byteLength};
          }
        }
      }
      if((!independentSupply && !sourceBasis) || !sheet || !lampFields || sheet.field.glass)return;
      const edit=sheetLampEdit(previous,next,equal,sheet.field.axis);
      if(!edit || sourceBasis && (edit.moved!==undefined || edit.colors.some(i=>!sourceBasis.ids.includes(i))))return;
      const {colors,moved}=edit,bank=lampFields.bank;
      if(moved!==undefined){
        const geo=lampFields.geo.slice(),r=next.rectangles[moved],at=44*moved;
        geo.set(r.center,at);
        rectVertices(r).forEach((v,j)=>geo.set(v,at+8+4*j));
        const shapes=sceneGeometry(geo,bank);
        const field=prepareSheetField(shapes,bank,geo,sheetLayout,next,sheet.field,moved);
        if(!field)return;
        const replacement=sheetDevice(device,shader,field,targets.geo,targets.bank,uniform,Boolean(opticalAudit),observePreparation,sheetPrograms,true);
        if(!replacement)return;
        sheet.close();sheet=replacement;lampFields={geo,bank};
        device.queue.writeBuffer(targets.geo,at*4,geo.subarray(at,at+44));
        counters.geometryBytes+=44*4;
        // The geometry packet retains the original emission bank; carry live
        // radiometry into the replacement CPU field, including unchanged lamps.
        for(const f of field.faces)if(next.rectangles[f.i].emission)
          f.emission=next.rectangles[f.i].emission[0].rgb.map(Math.fround);
      }
      if(sourceBasis){
        // The extra unit rows are immutable. Each side, including an unseen
        // one, gets its new settled coefficients from that same response.
        const {at,count,ids}=sourceBasis,colors=ids.map(id=>next.rectangles[id].emission[0].rgb);
        for(let i=0;i<count;i++)for(let k=0;k<3;k++){
          let value=0;
          for(let j=0;j<ids.length;j++)value+=bank[at+4*(j*count+i)+k]*colors[j][k];
          bank[4*i+k]=value;
        }
        if(count){
          const coefficients=bank.subarray(0,count*4);
          device.queue.writeBuffer(targets.bank,0,coefficients);
          counters.coefficientBytes+=coefficients.byteLength;
        }
      }
      for(const i of colors){
        const rgb=new Float32Array(next.rectangles[i].emission[0].rgb);
        device.queue.writeBuffer(targets.bank,16*lampFields.geo[i*44+27],rgb);
        counters.coefficientBytes+=rgb.byteLength;
        sheet.field.faces[i].emission=Array.from(rgb);
      }
      return {moved:moved!==undefined,emissionWrites:colors.length,settledRGBRows:sourceBasis?.count??0,sourceColumns:sourceBasis?.ids.length??0,
        sourcePlans:moved===undefined?{built:0,reused:0}:sheet.field.sourcePlans,
        fieldUploads:moved===undefined?0:1,preparationJobs:moved===undefined?0:sheet.stats.jobs};
    }
    function install(packet,authoredScene) {
      spectralBasis=undefined;
      independentSupply=packet.stats?.independentSheetSupply===true;sourceBasis=packet.stats?.sourceBasis;
      const fields={geo:words(packet.geo),bank:words(packet.bank)};
      for (const name of Object.keys(widths)) {
        const data = fields[name];
        if (data.length % widths[name]) throw Error('Incomplete ' + name + ' record');
        targets[name]?.destroy();
        allocate(name, data.byteLength);
        write(name, 0, data);
      }
      if(sheetLayout && !whole)retainedSheets={geo:fields.geo.slice(),bank:fields.bank.slice()};
      installSheet(whole?mixedProof.packetWords:retainedSheets??fields,authoredScene);
      if(!sheet)zones?.install(fields.geo,fields.bank);
      if(whole && !sheet)mixedProof.prepareRegionField(authoredScene);
      if(whole && !sheet && portalDomains && packet.cached)mixedProof.installMaterial(packet.field,packet.program,zones.identity);
      if(!sheet)bind();
    }
    function patch(records, bankWords, authoredScene, stats,spectrum) {
      spectralBasis=undefined;
      independentSupply=stats?.independentSheetSupply===true;sourceBasis=stats?.sourceBasis;
      const incoming = records.map(({ name, start, bytes }) => ({ name, start, data: words(bytes) }));
      if (
        bankWords !== undefined &&
        (!Number.isSafeInteger(bankWords) || bankWords <= 0 || bankWords % widths.bank)
      )
        throw Error('Invalid updated material bank length');
      let size = bankWords === undefined ? targets.bank.size : bankWords * 4;
      for (const { name, start, data } of incoming) {
        if (
          !Object.hasOwn(widths, name) ||
          !Number.isSafeInteger(start) ||
          start < 0 ||
          start % widths[name] ||
          data.length % widths[name]
        )
          throw Error('Invalid compiled response update');
        const end = (start + data.length) * 4;
        if (name === 'geo' && end > targets.geo.size)
          throw Error('Geometry update exceeds the resident layout');
        if (name === 'bank') {
          if (bankWords !== undefined && end > size) throw Error('Material update exceeds the new bank');
          size = Math.max(size, end);
        }
      }
      const resized=size !== targets.bank.size;
      if(retainedSheets && (incoming.length || resized)){
        for(const name of Object.keys(widths)){
          if((name==='bank' && resized) || incoming.some(row=>row.name===name)){
            const copy=new Float32Array(name==='bank'?size/4:retainedSheets.geo.length);
            copy.set(retainedSheets[name].subarray(0,copy.length));retainedSheets[name]=copy;
          }
        }
        for(const row of incoming)retainedSheets[row.name].set(row.data,row.start);
      }
      if (resized) {
        const old = targets.bank;
        if (posed) mixedProof?.writeBank(0, new Float32Array(0), size/4);
        allocate('bank', size);
        const encoder = device.createCommandEncoder();
        const retainedBytes = Math.min(old.size, size);
        encoder.copyBufferToBuffer(old, 0, targets.bank, 0, retainedBytes);
        device.queue.submit([encoder.finish()]);
        counters.deviceCopyBytes += retainedBytes;
        old.destroy();
      }
      for (const { name, start, data } of incoming) write(name, start, data);
      const wasSheet=Boolean(sheet);
      // Authored endpoints can change inside the same packed float32 coordinates.
      if(sheetLayout && (authoredScene || incoming.length || resized))installSheet(whole?mixedProof.packetWords:retainedSheets,authoredScene,spectrum);
      if(!sheet && zones){
        if(wasSheet){const fields=whole?mixedProof.packetWords:retainedSheets;zones.install(fields.geo,fields.bank);}
        else if(spectrum)zones.writeRadiometry(mixedProof.packetWords.bank);
        else zones.patch(incoming,size/4);
      }
      if(whole && !sheet && (authoredScene || resized || incoming.length))mixedProof.prepareRegionField(authoredScene);
      if(!sheet && (wasSheet || resized || (zones && incoming.length)))bind();
    }
    function drawRect(encoder, target, clear, rect, useProof = false, adaptiveMatte = false, changes) {
      const pass = encoder.beginRenderPass({
        colorAttachments: [{
          view: target, loadOp: clear ? 'clear' : 'load', storeOp: 'store',
          clearValue: [0, 0, 0, projected || matteCheck ? 0 : 1],
        }],
      });
      if (rect) pass.setScissorRect(...rect);

      pass.setPipeline(adaptiveMatte ? adaptivePipeline : useProof ? optimized : pipeline);
      pass.setBindGroup(0, adaptiveMatte ? adaptiveGroup : useProof ? optimizedGroup : group);
      if(changes){
        // Erase completion tags before replacement, so a skipped write is detectable.
        for(const pipe of [clearPixels,pipeline]){
          pass.setPipeline(pipe);
          for(const area of changes){pass.setScissorRect(...area);pass.draw(3);}
        }
      }else pass.draw(3, projected && !completePixel ? 4 : 1);
      pass.end();
    }
    async function checkFragments(target, width, height) {
      for (let side = fragmentCheck.blockSide; ; side = side === 32 ? 8 : side / 2) {
        const missing = await fragmentCheck.inspect();
        fragmentStats.completionPasses++;
        fragmentStats.completionCheckBytes += fragmentCheck.reportBytes;
        if (!missing.length) return;
        if (side < 4) throw Error('Incomplete fragment projection after retrying the smallest region');
        // Every additive sample must start from zero, including intact pixels
        // in a partially written block. The original four instances then blend
        // in the same order as the ordinary pass.
        zeroBlock ??= device.createBuffer({ size: 32 * 256, usage: GPUBufferUsage.COPY_SRC });
        for (const [left, top] of missing) {
          const right = Math.min(left + fragmentCheck.blockSide, width);
          const bottom = Math.min(top + fragmentCheck.blockSide, height);
          const encoder = device.createCommandEncoder();
          encoder.copyBufferToTexture({ buffer: zeroBlock, bytesPerRow: 256 },
            { texture: linearTexture, origin: [left, top] }, [right - left, bottom - top]);
          for (let y = top; y < bottom; y += side)
            for (let x = left; x < right; x += side) {
              drawRect(encoder, target, false, [x, y, Math.min(side, right - x), Math.min(side, bottom - y)]);
              fragmentStats.retriedTiles++;
            }
          device.queue.submit([encoder.finish()]);
        }
      }
    }
    async function publishMatte(target, width, height, useProof, adaptiveMatte) {
      const side = matteCheck.blockSide;
      for (let attempt = 0; ; attempt++) {
        const missing = await matteCheck.inspect();
        fragmentStats.completionPasses++;
        fragmentStats.completionCheckBytes += matteCheck.reportBytes;
        if (!missing.length) break;
        if (attempt) throw Error('Incomplete matte projection after retry');
        const encoder = device.createCommandEncoder();
        if (missing.length === matteCheck.reportBytes / 4) {
          drawRect(encoder, target, true, null, useProof, adaptiveMatte);
        } else {
          for (const [x, y] of missing) {
            drawRect(encoder, target, false, [x, y, Math.min(side, width-x), Math.min(side, height-y)],
              useProof, adaptiveMatte);
          }
        }
        fragmentStats.retriedTiles += missing.length;
        device.queue.submit([encoder.finish()]);
      }
      if (canvas.width !== width) canvas.width = width;
      if (canvas.height !== height) canvas.height = height;
      const encoder = device.createCommandEncoder();
      encoder.copyTextureToTexture({ texture: matteFilm }, { texture: context.getCurrentTexture() }, [width, height]);
      device.queue.submit([encoder.finish()]);
    }
    function preparePrimary(camera, aspect) {
      const key = [...camera.position, camera.yaw, camera.pitch, camera.fov, aspect];
      if (!boxes || !proofKey || key.some((v, i) => v !== proofKey[i])) {
        const start = performance.now();
        boxes ??= primaryBounds(geometryWords, shapeCount);
        const owners = boxes.some(box => box.axis >= 0) ? primaryRegions(boxes, camera, aspect) : null;
        hasOwners = Boolean(owners?.some(owner => owner >= 0));
        if (hasOwners) {
          proof ??= device.createBuffer({
            size: regionSide * regionSide * 4, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
          });
          device.queue.writeBuffer(proof, 0, owners);
          counters.proofBytes += owners.byteLength;
          counters.proofUploads++;
        }
        proofKey = key;
        counters.proofMs += performance.now() - start;
      }
    }
    async function project(room, camera, [width, height], intensity, posedSource, adaptive = false, fieldEdit) {
      if (lost) throw Error(lost);
      const primary=!sheet && sourcePorts.length && selectSourcePort(sourcePorts,camera,width/height);
      if (!sheet && !primary && sheetLayout && !group) {
        generalReady ??= prepareGeneralProjection();
        await generalReady;
        if (closed || lost) throw Error(lost || 'Renderer closed');
        if (!sheet) bind();
      }
      if (!matteCheck) {
        if (canvas.width !== width) canvas.width = width;
        if (canvas.height !== height) canvas.height = height;
      }
      // The measured tiny views are quicker on the exhaustive pipeline. Submit
      // their draw first, then prepare the same normalized proof while it runs.
      const smallMatte = canCertify && width * height <= 160 * 90;
      if (!sheet && canCertify && !smallMatte) preparePrimary(camera, width / height);
      if(!sheet && mixedProof?.fieldReady)await mixedProof.fieldReady;
      if(mixedProof?.materialReady)await mixedProof.materialReady;
      observePreparation?.('cameraStart', {materialPackageDigest: mixedProof?.stats.materialPackageDigest ?? null});
      if (!sheet && !primary && mixedProof?.prepare(camera, width / height, zones?.words)) bind();
      observePreparation?.('cameraReady');
      const view = viewBytes(room, camera, width, height);
      const scalars = new Float32Array(view.buffer);
      scalars[19] = intensity;
      // The fourth component of the low up-vector holds a scene program address.
      scalars[43] = posedSource;
      if (!sheet) {
        device.queue.writeBuffer(uniform, 0, view);
        counters.cameraBytes += view.byteLength;
      }
      if (matteCheck && (matteFilm?.width !== width || matteFilm.height !== height)) {
        matteFilm?.destroy();
        matteFilm = device.createTexture({ size: [width, height], format,
          usage: GPUTextureUsage.RENDER_ATTACHMENT | GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_SRC });
        matteCheck.resize(matteFilm);
      }
      if (projected && (linearTexture?.width !== width || linearTexture.height !== height)) {
        linearTexture?.destroy();
        linearTexture = device.createTexture({
          size: [width, height],
          format: 'rgba16float',
          usage:
            GPUTextureUsage.RENDER_ATTACHMENT |
            GPUTextureUsage.TEXTURE_BINDING |
            (compute || sheetLayout ? GPUTextureUsage.STORAGE_BINDING : 0) |
            (fragmentCheck || sheetLayout ? GPUTextureUsage.COPY_DST : 0),
        });
        fragmentCheck?.resize(linearTexture);
        resolveGroup = device.createBindGroup({
          layout: resolvePipeline.getBindGroupLayout(0),
          entries: [{ binding: 0, resource: linearTexture.createView() }],
        });
      }
      const tiled = projected && !completePixel && width * height > 512 * 512;
      const step = tiled ? 128 : Math.max(width, height);
      const useProof = !smallMatte && hasOwners && Boolean(optimized);
      const tryMatte = adaptive && !smallMatte && hasOwners;
      const adaptiveMatte = tryMatte && Boolean(adaptivePipeline);
      if (adaptiveMatte || useProof) counters.proofDraws++;
      // Acquire the drawable immediately before submitting its first draw.
      const target = (projected ? linearTexture : matteFilm ?? context.getCurrentTexture()).createView();
      const filmView=fieldEdit && [width,height,...camera.position,camera.yaw,camera.pitch,camera.fov];
      const changes=fieldEdit?.previous && completedField===fieldEdit.previous &&
        filmView.every((v,i)=>v===completedView[i]) ? fieldEdit.changes : null;
      completedField=null;
      if(fieldEdit)counters.projectedPixels=changes && !sheet?changes.reduce((n,r)=>n+r[2]*r[3],0):width*height;
      let sheetEncoder,primaryWork,primaryBatch;
      if(primary){
        primaryBatch=await drawSourcePort(primary,device,linearTexture,width,height);
        primaryWork=primaryBatch.work;sheetEncoder=primaryBatch.encoder;
      }else if(sheet){
        sheetEncoder=device.createCommandEncoder();
        counters.cameraBytes+=sheet.encode(sheetEncoder,linearTexture,camera,view);
      }else if(changes){
        if(changes.length){
          const encoder=device.createCommandEncoder();
          drawRect(encoder,target,false,null,false,false,changes);
          device.queue.submit([encoder.finish()]);
        }
      }else if (compute) await compute.draw(group, linearTexture, mixedProof?.raster);
      else
        for (let y = 0; y < height; y += step)
          for (let x = 0; x < width; x += step) {
            const encoder = device.createCommandEncoder();
            drawRect(encoder, target, x === 0 && y === 0,
              tiled ? [x, y, Math.min(step, width - x), Math.min(step, height - y)] : null, useProof, adaptiveMatte);
            device.queue.submit([encoder.finish()]);
            if (tiled && (!accelerate || ((y / step) * Math.ceil(width / step) + x / step + 1) % 8 === 0))
              await device.queue.onSubmittedWorkDone();
          }
      if (fragmentCheck && !sheet && !primary) await checkFragments(target, width, height);
      if (matteCheck) await publishMatte(target, width, height, useProof, adaptiveMatte);
      try{
        if (projected) {
          const encoder = sheetEncoder??device.createCommandEncoder();
          const pass = encoder.beginRenderPass({
            colorAttachments: [
              {
                view: context.getCurrentTexture().createView(),
                loadOp: 'clear',
                clearValue: [0, 0, 0, 1],
                storeOp: 'store',
              },
            ],
          });
          pass.setPipeline(resolvePipeline);
          pass.setBindGroup(0, resolveGroup);
          pass.draw(3);
          pass.end();
          device.queue.submit([encoder.finish()]);
        }
        if (!sheet && smallMatte) preparePrimary(camera, width / height);
        await device.queue.onSubmittedWorkDone();
      }finally{primaryBatch?.release();}
      if (lost) throw Error(lost);
      completedField=fieldEdit?.current;completedView=filmView;
      counters.frames++;
      if (!sheet && hasOwners && counters.frames > 1) projectionReady ??= specialize();
      if (!sheet && adaptive && hasOwners) {
        adaptiveReady ??= prepareMatteSampling().finally(() => { samplingFinished = true; });
      }
      return {
        ...counters,
        pixelSampling: adaptiveMatte ? 'adaptive' : 'full',
        ...(tryMatte && !adaptiveMatte && (adaptivePipeline || !samplingFinished) ? { samplingPending: true } : {}),
        ...(sheet?.digest || !sheet && countedProgram ? {countedProgramSHA256: await (sheet?.digest??countedProgram)} : {}),
        ...compute?.stats,
        ...mixedProof?.stats,
        ...(mixedProof?.identity ? await mixedProof.identity : {}),
        ...(!sheet && zones?.stats),
        ...(!sheet && zones ? await zones.identity : {}),
        ...(primary?{sourceSphereDrawing:primaryWork}:{}),
        ...(projectionFallback ? {projectionFallback} : {}),
        ...(fragmentCheck || matteCheck ? fragmentStats : {}),
        ...(sheet?{surfaceField:{...sheet.stats},surfaceDrawing:await sheet.operations(),poseOpticalOperations:{},
          surfaceFieldBytes:sheet.stats.bytes}:{}),
        residentBytes: [...readerBytes.values()].reduce((a,b)=>a+b,0) + (sheet?.stats.bytes ?? 0) + (mixedProof?.materialBuffer?.size ?? 0) + targets.geo.size + targets.bank.size + uniform.size + (zones?.buffer?.size ?? 0),
        projectionScratchBytes: (sheet?.stats.auditBytes ?? 0) + (sheet?.stats.coverageScratchBytes ?? 0) + (proof?.size ?? 0) + (mixedProof?.buffer.size ?? 0) + (compute?.scratchBytes ?? 0) +
          (fragmentCheck ? 2 * fragmentCheck.reportBytes + (zeroBlock?.size ?? 0) : 0) +
          (matteCheck ? width * height * 4 + 2 * matteCheck.reportBytes : 0),
        ...(projected ? { linearFilmBytes: width * height * 8 } : {}),
      };
    }
    return {
      install,updateLights,
      get regionField(){return sheet?.field??mixedProof?.regionField;},
      get samplingReady() { return adaptiveReady; },
      warmProjection() {
        if (!sheet && hasOwners) projectionReady ??= specialize();
        return projectionReady;
      },
      patch,
      project,
      adapter: {
        vendor: adapter.info.vendor,
        architecture: adapter.info.architecture,
        fallback: adapter.info.isFallbackAdapter,
      },
      close() {
        closed = true;
        resetLightReaders();
        compute?.close();
        sheet?.close();
        fragmentCheck?.close();
        matteCheck?.close();
        matteFilm?.destroy();
        zeroBlock?.destroy();
        linearTexture?.destroy();
        context.unconfigure();
        device.destroy();
      },
    };
  } catch (error) {
    device.destroy();
    throw error;
  }
}
