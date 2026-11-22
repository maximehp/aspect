import { PhysicalRenderer } from './room-display.js';
import { buildRoom, START_CAMERA, WALK_BOUNDS } from './room.js';

const element = (id) => document.getElementById(id);
const viewport = element('room');
const radians = Math.PI / 180;
const clamp = (value, min, max) => Math.max(min, Math.min(max, value));
const freshCamera = () => ({ ...START_CAMERA, position: [...START_CAMERA.position] });
let camera = freshCamera();
const renderer = new PhysicalRenderer(viewport);
const keys = new Set();
let scene,
  busy = false,
  scheduled = false,
  dirty = false,
  lastFrame = 0,
  previousTime = 0;
const intervals = [];
function requestScene(time = performance.now()) {
  const t = time / 1000,
    play = element('animate').checked;
  scene = buildRoom({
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
  requestView();
}
function requestView() {
  dirty = true;
  viewport.setAttribute('aria-busy', 'true');
  if (!busy && !scheduled && !document.hidden) {
    scheduled = true;
    if (element('cap-fps').checked) requestAnimationFrame(render);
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
  camera.position[0] = clamp(
    camera.position[0] + step * (c * right + s * forward),
    WALK_BOUNDS.minX,
    WALK_BOUNDS.maxX,
  );
  camera.position[2] = clamp(
    camera.position[2] + step * (s * right - c * forward),
    WALK_BOUNDS.minZ,
    WALK_BOUNDS.maxZ,
  );
}

async function render() {
  scheduled = false;
  if (busy || !dirty || document.hidden) return;
  dirty = false;
  busy = true;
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
    const result = await renderer.render(scene, camera, size);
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
      ? 'Settled field · ' + result.covered + ' visible surface positions.'
      : result.reason + ' No illumination frame is available.';
    if (!result.published) {
      intervals.length=0;
      element('fps-avg').textContent=element('fps-low').textContent='—';
    }
    element('problem').hidden = true;
  } catch (e) {
    if (e.name !== 'AbortError') {
      element('problem').textContent = e.message;
      element('problem').hidden = false;
      return;
    }
  } finally {
    busy = false;
    viewport.setAttribute('aria-busy', String(dirty));
  }
  if (element('animate').checked) requestScene();
  else if (keys.size || dirty) requestView();
  else lastFrame = 0;
}
element('cap-fps').addEventListener('change', requestView);
for (const id of [
  'lamp',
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
    if (id !== 'resolution') renderer.interrupt();
    if (id === 'illumination')
      element('reference-image').href =
        element(id).value === 'ceiling'
          ? './benchmarks/ceiling-response.png'
          : './benchmarks/studio-response.png';
    if (id === 'slats')
      for (const radius of ['radius', 'radius2']) {
        element(radius).max = element('slats').value === '1' ? '45' : '12';
        element(radius).value = element('slats').value === '1' ? '28' : '8';
      }
    for (const radius of ['radius', 'radius2'])
      element(radius + '-value').textContent = element(radius).value + ' mm';
    if (
      [
        'lamp',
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
    element('lamp-value').textContent = element('lamp').value + '%';
    element('angle-value').textContent = element('angle').value + '°';
    element('angle2-value').textContent = element('angle2').value + '°';
    element('second-controls').hidden = !element('second').checked;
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
element('reset-camera').addEventListener('click', () => {
  camera = freshCamera();
  requestView();
});
new ResizeObserver(() => {
  if (element('resolution').value === 'native') requestView();
}).observe(viewport);
document.addEventListener('visibilitychange', () => {
  if (!document.hidden) requestView();
});
requestScene();
