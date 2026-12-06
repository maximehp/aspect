import {exhibitCamera,exhibitBounds} from './mesh/stage.js';
import {lampSequenceCamera,lampSequenceRoom,lampSequenceEnd} from './lamp-sequence-room.js';
import {areaLightCamera,areaLightRoom} from './area-light-room.js';
import {waterSettings} from './pool/settings.js';
import { DIVE_CAMERA, POOL_BOUNDS, length as poolLength, width as poolWidth } from './pool/scene.js';
import { interiorCameras, windowCamera, limestoneStudio, roseCourtyard } from './mixed/interiors.js';
import {materialRoom,materialCamera} from './mixed/room.js';
import { crossedShelves, CROSSBAY_CAMERA } from './crossbay-room.js';
import { PlayableRoom } from './playable-room.js';
import { PhysicalRenderer } from './room-display.js';
import { buildRoom, START_CAMERA, WALK_BOUNDS } from './room.js';

const element = (id) => document.getElementById(id);
const viewport = element('room');
const radians = Math.PI / 180;
const clamp = (value, min, max) => Math.max(min, Math.min(max, value));
const freshCamera = () => ({ ...START_CAMERA, position: [...START_CAMERA.position] });
let camera = freshCamera();
const exactOnly = new URLSearchParams(location.search).get('lighting') === 'exact';
const assemblyControl = element('assembly');
const meshView=()=>assemblyControl.value==='imports';
let importControls,importVersion=0;
async function enterExhibit(){
  const version=++importVersion;scene=null;
  element('field-status').textContent='Preparing the imported model.';
  try{
    const {createImportControls}=await import('./imports/controls.js');
    if(version!==importVersion||!meshView())return;
    importControls??=createImportControls((packet,caption)=>{
      if(!meshView())return;
      scene={transport:'external-mesh',packet};element('scene-caption').textContent=caption;requestView();
    },message=>{
      if(!scene && meshView()){element('field-status').textContent=message;viewport.setAttribute('aria-busy','false');}
    });
    importControls.enter();
  }catch(e){
    if(version===importVersion){
      element('field-status').textContent='Could not start the importer. Install dependencies with npm ci.';
      element('mesh-status').textContent=e.message;viewport.setAttribute('aria-busy','false');
    }
  }
}
const waterScene=()=>Object.hasOwn(waterSettings,assemblyControl.value);
const waterSite=()=>waterSettings[assemblyControl.value];
const references=assemblyControl.querySelector('optgroup');
for(const [key,site] of Object.entries(waterSettings)){
  if(key!=='pool')assemblyControl.insertBefore(new Option(site.title,key),references);
}
const sampling = element('pixel-sampling');
sampling.disabled = exactOnly;
if (!exactOnly && new URLSearchParams(location.search).get('sampling') === 'adaptive') sampling.value = 'adaptive';
const initialScene = new URLSearchParams(location.search).get('scene');
const requestedPoolTime=new URLSearchParams(location.search).get('time');
const poolStart=requestedPoolTime===null?0:clamp(Number(requestedPoolTime)||0,0,10.8);
const initialPoolView=new URLSearchParams(location.search).get('view');
const initialWater=new URLSearchParams(location.search).get('water');
const openWindowView = new URLSearchParams(location.search).get('view') === 'window';
if (exactOnly) {
  for (const key of ['limestone','courtyard','materials','imports','lamp-sequence',...Object.keys(waterSettings)]) assemblyControl.querySelector('[value='+key+']').disabled=true;
  assemblyControl.value='room';
} else if (Array.from(assemblyControl.options).some(o=>o.value===initialScene)) assemblyControl.value=initialScene;
if(interiorCameras[assemblyControl.value]) element('resolution').value='360';
if(waterScene()||meshView())element('resolution').value='540';
const requestedSize=new URLSearchParams(location.search).get('resolution');
if(Array.from(element('resolution').options).some(o=>o.value===requestedSize))element('resolution').value=requestedSize;
const viewFor = (key) => ({ ...(interiorCameras[key] ?? START_CAMERA), position:[...(interiorCameras[key] ?? START_CAMERA).position] });
const renderer = exactOnly ? new PhysicalRenderer(viewport) : new PlayableRoom(viewport);
const keys = new Set();
let scene,
  busy = false,
  scheduled = false,
  dirty = false,
  lastFrame = 0,
  previousTime = 0;
const intervals = [];
let playingLamp=false;
let playingWater=false, waterClockStart=0, waterClockPose=0, poolDetail=false;
const pouring=()=>['pour','catch'].includes(element('water-state').value);
function poolDetailCamera(){
  return pouring()?{position:[8.65,1.09,5.86],yaw:-.86,pitch:-.28}:{position:[9.06,.38,4.38],yaw:-.68,pitch:-.25};
}
function detailLabel(){element('pool-detail').textContent=pouring()?'View pour':'View cork';}
function setWaterPlaying(value){
  playingWater=value;waterClockStart=0;
  element('pool-play').textContent=value?'Pause':'Play';
  element('pool-play').setAttribute('aria-pressed',String(value));
}
function copyCamera(view){return {...view,position:[...view.position]};}
function setPoolView(view,detail=false){
  poolDetail=detail;camera=copyCamera(view);
  element('pool-view').textContent=camera.position[1]<0?'Return to deck':'Dive underwater';
}
function updatePool(){
  const time=Number(element('pool-time').value);
  element('pool-clock').value=time.toFixed(2)+' s';
  scene={transport:'paddle-pool',setting:assemblyControl.value,time,stroke:element('water-state').value,
    angle:Number(element('sun-angle').value),offset:assemblyControl.value==='pool'?Number(element('pool-screen').value):0};
  element('sun-angle-value').value=scene.angle+'°';
  element('pool-screen-value').value=scene.offset.toFixed(1)+' m';
  requestView();
}
function requestScene(time = performance.now()) {
  if(meshView()){if(scene)requestView();return;}
  if(waterScene()){updatePool();return;}
  const t = time / 1000,
    play = element('animate').checked;
  const shelves=element('assembly').value==='shelves';
  const assembly=assemblyControl.value;
  const materialOptions={
    material:element('specimen').value,layout:element('layout').value,intensity:Number(element('lamp').value)/100,
    roughness:Number(element('roughness').value),density:Number(element('density').value),cloudMove:Number(element('cloud-move').value),
    lampMove:Number(element('source-move').value),angle:Number((Number(element('material-angle').value)*radians).toPrecision(14)),deformed:element('deform').checked,
  };
  if(assembly==='lamp-sequence'){
    scene=lampSequenceRoom(element('lamp-frame').valueAsNumber,materialOptions.intensity);requestView(true);return;
  }
  if (assembly==='area-light') {
    const center=['x','y','z'].map(axis=>element('blocker-'+axis).valueAsNumber);
    if(!center.every(Number.isFinite))return;
    scene=areaLightRoom(center,materialOptions.intensity);
    requestView(true);
    return;
  }
  scene = assembly==='limestone' ? limestoneStudio(materialOptions)
    : assembly==='courtyard' ? roseCourtyard(materialOptions)
    : assembly==='materials' ? materialRoom(materialOptions) : shelves ? crossedShelves(element('reflector').value,element('near-wall').checked,Number(element('lamp').value)/100) : buildRoom({
    assembly: element('assembly').value,
    illumination: element('illumination').value,
    intensity: Number(element('lamp').value) / 100,
    slats: Number(element('slats').value),
    radius: element('radius').value + 'e-3',
    secondRadius: element('radius2').value + 'e-3',
    angle: (Number(element('angle').value) + (play ? 20 * Math.sin(t * 1.7) : 0)) * radians,
    secondBlind: element('second').checked,
    secondAngle: (Number(element('angle2').value) + (play ? 24 * Math.sin(t * 1.1 + 0.8) : 0)) * radians,
    layout: element('layout').value,
    floor: element('floor').value,
  });
  if ((shelves || element('assembly').value === 'room') && element('illumination').value === 'lamp') {
    scene.lightPosition = scene.lightPosition.map((v, k) => v + (k === 1 ? Number(element('lamp-height').value) / 100 : k === 2 ? Number(element('lamp-depth').value) / 100 : 0));
  }
  if (!exactOnly) element('field-status').textContent = 'Preparing illumination for this scene.';
  requestView(true);
}
function requestView(edited = false) {
  dirty = true;
  viewport.setAttribute('aria-busy', 'true');
  if (!busy && !scheduled && !document.hidden) {
    scheduled = true;
    if(edited===true && idleRefresh){
      idleRefresh=false;
      queueMicrotask(render);
    }else if (element('cap-fps').checked) requestAnimationFrame(render);
    else setTimeout(render, 0);
  }
}
function walk(dt) {
  const turn = Number(keys.has('ArrowRight')) - Number(keys.has('ArrowLeft'));
  camera.yaw += turn * dt * 1.6;
  const right = Number(keys.has('KeyD')) - Number(keys.has('KeyA'));
  const forward =
    Number(keys.has('KeyW') || keys.has('ArrowUp')) - Number(keys.has('KeyS') || keys.has('ArrowDown'));
  const step = (dt * 2.3) / Math.max(1, Math.hypot(right, forward));
  const c = Math.cos(camera.yaw),
    s = Math.sin(camera.yaw);
  const bounds=waterScene() ? camera.position[1]<0
    ? {minX:.08,maxX:poolLength-.08,minZ:.08,maxZ:poolWidth-.08} : POOL_BOUNDS : meshView()?exhibitBounds:WALK_BOUNDS;
  camera.position[0] = clamp(
    camera.position[0] + step * (c * right + s * forward),
    bounds.minX,
    bounds.maxX,
  );
  camera.position[2] = clamp(
    camera.position[2] + step * (s * right - c * forward),
    bounds.minZ,
    bounds.maxZ,
  );
}

let pendingSampling;
let idleRefresh=false;
async function render() {
  scheduled = false;
  if (busy || !dirty || document.hidden || !scene) return;
  dirty = false;
  busy = true;
  idleRefresh=false;
  const start = performance.now();
  walk(Math.min((start - previousTime) / 1000, 0.15));
  previousTime = start;
  const q = element('resolution').value;
  const size =
    q === 'native'
      ? [
          Math.max(1, Math.round(viewport.clientWidth * devicePixelRatio)),
          Math.max(1, Math.round(viewport.clientHeight * devicePixelRatio)),
        ]
      : [Math.round((Number(q) * 16) / 9), Number(q)];
  try {
    const result = await renderer.render(scene, camera, size, Number(element('lamp').value)/100, sampling.value === 'adaptive');
    element('dimensions').textContent = size.join(' × ');
    element('update-time').textContent = result.compileMs.toFixed(1) + ' ms';
    element('frame-time').textContent = (performance.now() - start).toFixed(1) + ' ms';
    const end = performance.now();
    if (lastFrame && result.published) {
      intervals.push(end - lastFrame);
      if (intervals.length > 120) intervals.shift();
    }
    if (intervals.length) {
      element('fps-avg').textContent = (
        (1000 * intervals.length) /
        intervals.reduce((a, b) => a + b)
      ).toFixed(2);
      const tail = intervals
        .slice()
        .sort((a, b) => b - a)
        .slice(0, Math.ceil(intervals.length / 100));
      element('fps-low').textContent = ((1000 * tail.length) / tail.reduce((a, b) => a + b)).toFixed(2);
    }
    lastFrame = end;
    element('field-status').textContent = result.published
      ? result.approximate
        ? 'Continuous equilibrium approximation · ' + result.method + '.'
        : result.certificate
        ? 'Settled field · maximum radiance error ' + Math.max(...result.certificate.settledErrorRGB.flat()).toExponential(2) + '.'
        : result.method ? 'Settled field · ' + result.method + '.' : 'Settled field · ' + result.covered + ' visible surface positions.'
      : result.reason + ' No illumination frame is available.';
    if(scene?.transport==='paddle-pool' && result.counters){
      const c=result.counters;
      element('field-status').textContent=c.poured?c.phase+' · '+(1000*c.poured.pool).toFixed(2)+' L in pool · '+(1000*c.poured.tray).toFixed(2)+' L in tray':c.stroke==='quiet'?'Still water':c.phase+' · Cork heave '+(c.heave*1000).toFixed(2)+' mm';
    }
    if (result.samplingReady && pendingSampling !== result.samplingReady) {
      pendingSampling = result.samplingReady;
      const resident = renderer.gpu;
      pendingSampling.then(() => {
        if (resident === renderer.gpu && sampling.value === 'adaptive') requestView();
      });
    }
    if (!meshView() && scene?.transport!=='paddle-pool' && result.published && sampling.value === 'adaptive') {
      const mode = result.approximate && JSON.parse(viewport.dataset.gpu).pixelSampling === 'adaptive';
      element('field-status').textContent += mode ? ' Adaptive matte sampling.' :
        result.samplingReady ? ' Full quality while adaptive matte sampling prepares.' : ' Full pixel sampling for this view.';
    }
    if (!result.published) {
      intervals.length=0;
      element('fps-avg').textContent=element('fps-low').textContent='—';
    }
    element('problem').hidden = true;
  } catch (e) {
    if (e.name !== 'AbortError') {
      element('problem').textContent = e.message;
      element('problem').hidden = false;
      if (!dirty) return;
    }
  } finally {
    busy = false;
    viewport.setAttribute('aria-busy', String(dirty));
  }
  if(waterScene() && playingWater && !document.hidden){
    const now=performance.now();
    if(!waterClockStart){
      waterClockStart=now;
      waterClockPose=Number(element('pool-time').value);
    }
    const t=Math.min(10.8,waterClockPose+(now-waterClockStart)/1000);
    element('pool-time').value=t.toFixed(2);
    if(t>=10.8)setWaterPlaying(false);
    updatePool();
  }else if(playingLamp && assemblyControl.value==='lamp-sequence' && !document.hidden){
    const control=element('lamp-frame');
    if(control.valueAsNumber<lampSequenceEnd){control.stepUp();requestScene();}
    else playingLamp=false;
  }else if (element('animate').checked) requestScene();
  else if (keys.size || dirty) requestView();
  else {
    lastFrame=0;
    // A completed refresh while idle satisfies the frame cap for one later edit.
    requestAnimationFrame(()=>{if(!busy && !scheduled)idleRefresh=true;});
  }
}
element('cap-fps').addEventListener('change', requestView);
sampling.addEventListener('input', requestView);
for (const id of [
  'assembly',
  'reflector', 'specimen', 'roughness', 'density', 'cloud-move', 'source-move', 'material-angle', 'deform',
  'near-wall',
  'lamp',
  'lamp-height',
  'lamp-depth',
  'illumination',
  'angle',
  'angle2',
  'second',
  'slats',
  'radius',
  'radius2',
  'animate',
  'layout',
  'floor',
  'resolution',
]) {
  element(id).addEventListener('input', () => {
    if (id === 'assembly') {
      const assembly = element('assembly').value;
      const pool=waterScene();
      const imported=meshView();
      importVersion++;importControls?.cancel();
      element('import-controls').hidden=!imported;
      if(imported)enterExhibit();
      const block=assembly==='area-light',lampDemo=assembly==='lamp-sequence';
      playingLamp=false;element('lamp-sequence-controls').hidden=!lampDemo;
      if(lampDemo){element('lamp-frame').value='0';if(!requestedSize)element('resolution').value='90';}
      element('blocker-controls').hidden=!block;
      const interior=lampDemo||block||pool||imported||Boolean(interiorCameras[assembly]);
      setWaterPlaying(false);
      element('pool-controls').hidden=!pool;
      element('pool-view').hidden=!pool;
      element('pool-detail').hidden=!pool;
      poolDetail=false;
      sampling.disabled=exactOnly||pool||imported;
      if(pool){
        element('sun-angle').value=waterSite().angle;
        element('pool-screen').hidden=assembly!=='pool';
        document.querySelector('label[for="pool-screen"]').hidden=assembly!=='pool';
        detailLabel();
        element('pool-time').value=poolStart;
        setWaterPlaying(requestedPoolTime===null&&!matchMedia('(prefers-reduced-motion: reduce)').matches);
        element('pool-view').textContent='Dive underwater';
        if(!requestedSize && element('resolution').value==='90')element('resolution').value='540';
      }
      viewport.setAttribute('aria-label',(pool?'Walkable pool.':'Walkable room.')+' Drag to look and use W A S D to move.');
      const lab=assembly==='materials';
      const limestone=assembly==='limestone';
      const excerpt = assembly !== 'room';
      element('legacy-controls').hidden=interior;
      element('light-type-controls').hidden=interior;
      element('research-links').hidden=interior;
      element('scene-title').textContent=interior?assemblyControl.selectedOptions[0].textContent:'Room study';
      element('scene-caption').textContent=lampDemo?'Play to change the lamp’s power and color, then move it across the blocker.':block?'Move the opaque panel in three dimensions to change the shadow on the floor.':pool?waterSite().caption:assembly==='courtyard'?'Travertine steps lead to a glass orb. Across the glazed channel, an arched doorway opens onto an ochre wall.':'';
      element('scene-caption').hidden=!interior;
      element('window-view').hidden=!limestone;
      document.querySelector('.room-stats').hidden=interior;
      for(const key of ['source-move','material-angle','cloud-move']){
        element(key).hidden=limestone;
        document.querySelector('label[for="'+key+'"]').hidden=limestone;
      }
      if (limestone) {
        element('specimen').value='mixed';
        element('roughness').value='.24';
        element('density').value='1';
        element('deform').checked=false;
      } else if (lab) element('roughness').value='.22';
      {
        const url=new URL(location.href);
        url.searchParams.set('scene',assembly);
        url.searchParams.delete('view');
        history.replaceState(null,'',url);
      }
      for (const control of ['illumination', 'floor', 'slats', 'second', 'angle2', 'radius2'])
        element(control).disabled = excerpt;
      for (const control of ['angle', 'radius', 'animate'])
        element(control).disabled = excerpt && assembly !== 'slat';
      element('layout').disabled = assembly === 'slat' || assembly === 'shelves';
      element('material-controls').hidden = !lab && !limestone;
      element('shelf-controls').hidden = assembly !== 'shelves';
      const finiteLamp = element('illumination').querySelector('[value=finite]');
      finiteLamp.hidden = assembly !== 'materials';
      if (assembly === 'materials') element('illumination').value = 'finite';
      else if (excerpt || element('illumination').value === 'finite') element('illumination').value = 'lamp';
      if (excerpt) {
        element('animate').checked = false;
      }
      const views = {
        materials: {...materialCamera,position:[...materialCamera.position]},
        shelves: {...CROSSBAY_CAMERA,position:[...CROSSBAY_CAMERA.position]},
        window: { position: [-2.35, 1.42, 0.25], yaw: 1.00, pitch: -0.17 },
        'seat-window': {position:[0.2,1.45,1.35],yaw:-0.16,pitch:-0.28},
        horizon: { position: [-0.3, 1.2, 0.3], yaw: -0.55, pitch: -0.4 },
        seat: { position: [0.20, 1.45, 1.35], yaw: -0.16, pitch: -0.28 },
        slat: { position: [-0.65, 2.90, 1.05], yaw: -0.87, pitch: -0.24 },
      };
      camera = lampDemo ? copyCamera(lampSequenceCamera) : block ? copyCamera(areaLightCamera) : imported ? copyCamera(exhibitCamera) : pool ? copyCamera(waterSite().camera) : interior ? viewFor(assembly) : { ...freshCamera(), ...views[assembly] };
    }
    if (id !== 'resolution' && (!waterScene()&&!meshView()||id==='assembly')) renderer.interrupt();
    if (id === 'slats')
      for (const radius of ['radius', 'radius2']) {
        element(radius).max = element('slats').value === '1' ? '45' : '12';
        element(radius).value = element('slats').value === '1' ? '28' : '8';
      }
    for (const radius of ['radius', 'radius2'])
      element(radius + '-value').textContent = element(radius).value + ' mm';
    if (
      [
        'assembly',
        'reflector', 'specimen', 'roughness', 'density', 'cloud-move', 'source-move', 'material-angle', 'deform',
        'near-wall',
        'lamp',
        'lamp-height',
        'lamp-depth',
        'illumination',
        'angle',
        'angle2',
        'second',
        'slats',
        'radius',
        'radius2',
        'animate',
        'layout',
        'floor',
      ].includes(id)
    )
      requestScene();
    else requestView();
    for (const id of ['lamp-height','lamp-depth']) {
      element(id).disabled = !['room','shelves'].includes(element('assembly').value) || element('illumination').value !== 'lamp';
      element(id+'-value').textContent = element(id).value + ' cm';
    }
    if (['materials','limestone'].includes(assemblyControl.value)) {
      const specimen = element('specimen').value;
      const air = ['dust', 'absorbing air', 'mixed'].includes(specimen);
      element('roughness').disabled = !['gloss', 'mixed'].includes(specimen);
      for (const control of ['density', 'material-angle', 'cloud-move']) element(control).disabled = !air;
      const studio = assemblyControl.value === 'limestone';
      element('deform').disabled = !['putty', 'wax', 'mixed', ...(studio ? [] : ['gel'])].includes(specimen);
      if (studio) {
        const captions = {
          mixed: 'Afternoon sun crosses the glazed west window and rounded oak slats. The glass sphere and amber wax share the bench beneath the copper print and mirror.',
          matte: 'Sunlight through the glazed blind falls on the bare oak bench and print.',
          glass: 'The sphere bends the view of the bench and focuses the window light on the oak.',
          mirror: 'The hinged silver mirror reflects the west window and its rounded oak slats.',
          gloss: 'The copper print changes with the viewing angle. Adjust its roughness to broaden the reflection.',
          pane: 'One pane fills the west opening from sill to head. The nine rounded blades sit just outside the glass.',
          gel: 'The entire window is glazed in sea-green glass.',
          putty: 'An opaque ochre wedge rests on the bench. Flatten it to change its geometry.',
          wax: 'Light enters the amber wax through one face and scatters out through the others.',
          dust: 'Dust fills the room from floor to ceiling. Adjust its density to change the shafts of window light.',
          'absorbing air': 'Light loses strength and changes color as it travels through the room.',
        };
        element('scene-caption').textContent = captions[specimen];
      }
      for (const control of ['roughness', 'density', 'material-angle', 'cloud-move', 'source-move'])
        element(control + '-value').textContent = element(control).value;
    }
    element('lamp-value').textContent = element('lamp').value + '%';
    element('angle-value').textContent = element('angle').value + '°';
    element('angle2-value').textContent = element('angle2').value + '°';
    element('second-controls').hidden = !element('second').checked;
  });
}

element('lamp-frame').addEventListener('input',()=>{playingLamp=false;requestScene();});
element('lamp-replay').addEventListener('click',()=>{
  element('lamp-frame').value='0';playingLamp=true;requestScene();
});
for(const axis of ['x','y','z']){
  element('blocker-'+axis).addEventListener('input',()=>{
    if(assemblyControl.value==='area-light')requestScene();
  });
}

const moveKeys = ['KeyW', 'KeyA', 'KeyS', 'KeyD', 'ArrowUp', 'ArrowDown', 'ArrowLeft', 'ArrowRight'];
window.addEventListener('keydown', (event) => {
  if (
    !moveKeys.includes(event.code) ||
    event.ctrlKey ||
    event.metaKey ||
    event.altKey ||
    event.target.matches?.('input,select,button,textarea,[contenteditable=true]')
  )
    return;
  event.preventDefault();
  keys.add(event.code);
  requestView();
});
window.addEventListener('keyup', (event) => keys.delete(event.code));
window.addEventListener('blur', () => keys.clear());

let drag = null;
viewport.addEventListener('pointerdown', (event) => {
  if (event.button !== 0) return;
  viewport.focus();
  viewport.setPointerCapture(event.pointerId);
  drag = [event.clientX, event.clientY];
});
viewport.addEventListener('pointermove', (event) => {
  if (!drag || !viewport.hasPointerCapture(event.pointerId)) return;
  camera.yaw += (event.clientX - drag[0]) * 0.005;
  camera.pitch = clamp(camera.pitch - (event.clientY - drag[1]) * 0.005, -1.45, 1.45);
  drag = [event.clientX, event.clientY];
  requestView();
});
viewport.addEventListener('lostpointercapture', () => {
  drag = null;
});
for (const button of document.querySelectorAll('[data-move]')) {
  button.addEventListener('pointerdown', (event) => {
    button.setPointerCapture(event.pointerId);
    keys.add(button.dataset.move);
    requestView();
  });
  button.addEventListener('lostpointercapture', () => keys.delete(button.dataset.move));
}
element('window-view').addEventListener('click', () => {
  camera = { ...windowCamera, position: [...windowCamera.position] };
  const url = new URL(location.href);
  url.searchParams.set('view', 'window');
  history.replaceState(null, '', url);
  requestView();
});
element('reset-camera').addEventListener('click', () => {
  const url = new URL(location.href);
  url.searchParams.delete('view');
  history.replaceState(null, '', url);
  if(assemblyControl.value==='lamp-sequence'){camera=copyCamera(lampSequenceCamera);requestView();return;}
  if(assemblyControl.value==='area-light'){camera=copyCamera(areaLightCamera);requestView();return;}
  if(meshView()){camera=copyCamera(exhibitCamera);requestView();return;}
  if(waterScene()){setPoolView(waterSite().camera);requestView();return;}
  camera = interiorCameras[assemblyControl.value] ? viewFor(assemblyControl.value) : element('assembly').value === 'materials' ? {...materialCamera,position:[...materialCamera.position]} : element('assembly').value === 'shelves'
    ? { ...CROSSBAY_CAMERA, position: [...CROSSBAY_CAMERA.position] }
    : freshCamera();
  requestView();
});
element('pool-view').addEventListener('click',()=>{
  setPoolView(camera.position[1]<0?waterSite().camera:DIVE_CAMERA);requestView();
});
element('pool-time').addEventListener('input',()=>{setWaterPlaying(false);updatePool();});
element('pool-play').addEventListener('click',()=>{
  if(!playingWater && Number(element('pool-time').value)>=10.8)element('pool-time').value='0';
  setWaterPlaying(!playingWater);updatePool();
});
element('pool-replay').addEventListener('click',()=>{
  element('pool-time').value='0';setWaterPlaying(true);updatePool();
});
element('pool-detail').addEventListener('click',()=>{setPoolView(poolDetailCamera(),true);requestView();});
element('water-state').addEventListener('input',()=>{
  detailLabel();if(poolDetail)setPoolView(poolDetailCamera(),true);
  element('pool-time').value='0';setWaterPlaying(false);updatePool();
});
for(const id of ['sun-angle','pool-screen']) element(id).addEventListener('input',updatePool);
new ResizeObserver(() => {
  if (element('resolution').value === 'native') requestView();
}).observe(viewport);
document.addEventListener('visibilitychange', () => {
  waterClockStart=0;
  if (!document.hidden) requestView();
});
if([...element('water-state').options].some(o=>o.value===initialWater))element('water-state').value=initialWater;
assemblyControl.dispatchEvent(new Event('input'));
if(waterScene() && ['underwater','pour','cork'].includes(initialPoolView)){
  if(initialPoolView==='underwater')setPoolView(DIVE_CAMERA);else setPoolView(poolDetailCamera(),true);
  const url=new URL(location.href);url.searchParams.set('view',initialPoolView);history.replaceState(null,'',url);requestView();
}
if (openWindowView && assemblyControl.value === 'limestone') element('window-view').click();
