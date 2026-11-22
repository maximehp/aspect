import { specimen } from './flow-specimen.js';
import { drawPaddlePool, setPoolViewModes } from './pool-paddle-view.js';
import {offCenterCork} from './pool-stroke.js';

const $ = id => document.getElementById(id);
const canvas = $('tank'), ctx = canvas.getContext('2d');
const query=new URLSearchParams(location.search), release=query.has('release'), echo=release || query.has('echo');
const largePool = echo || query.has('pool');
const displayGain = largePool ? 4 : 24;
if (largePool) {
  document.title='Paddle pool · Aspect';
  document.querySelector('h1').textContent='Paddle pool';
  document.querySelector('.title-row p').textContent='Drive the paddle 10 cm, bring it to rest, then release it into the returning waves.';
  document.querySelector('.foot span:last-child').textContent='12 m × 5 m × 2 m pool · Playback at ¼ speed';
  $('otherTank').href=location.pathname; $('otherTank').textContent='Small tank ↗';
  $('stroke').replaceChildren(new Option('10 cm · translate and rotate','mixed'),new Option('Quiet-water control','quiet'));
  $('magnify').checked=false;
  document.querySelector('.gain').lastChild.textContent=' Magnify section displacement ×4';
  $('gainLabel').textContent='Motion ×1';
  canvas.setAttribute('aria-label','Plan view of surface height and lengthwise section of the 12 metre paddle pool');
  if(echo){
    document.title='Returning wave · Aspect';
    document.querySelector('h1').textContent='Returning wave';
    document.querySelector('.title-row p').textContent='The paddle strokes once and stops. Watch the reflected wave reach a floating cork off to one side.';
    document.querySelector('legend').textContent='Paddle & cork';
    document.querySelector('label[for="hold"]').hidden=true;$('hold').hidden=true;
    document.querySelector('.foot span:last-child').textContent='12 m × 5 m × 2 m pool · Real-time playback';
    $('otherTank').href='?pool';$('otherTank').textContent='Drive & release ↗';
    $('energy').parentElement.firstChild.textContent='Cork heave';
    $('impulse').parentElement.firstChild.textContent='Paddle force · x';
    if(release){
      document.title='Paddle release · Aspect';
      document.querySelector('h1').textContent='Paddle release';
      document.querySelector('.title-row p').textContent='The paddle is released into the returning wave at 6.60 s. The cork is free to move along, across and up in the pool.';
      $('otherTank').href='?echo';$('otherTank').textContent='Held paddle ↗';
      const division=$('otherTank').cloneNode(false);division.removeAttribute('id');division.href='./division.html';
      division.textContent='Liquid division ↗';$('otherTank').before(division);
      $('energy').parentElement.firstChild.textContent='Cork across pool';
      $('impulse').parentElement.firstChild.textContent='Paddle torque';
    }else{
      const link=$('otherTank').cloneNode(false);link.removeAttribute('id');link.href='?release';
      link.textContent='Free paddle & cork ↗';$('otherTank').before(link);
    }
    document.querySelector('.ticks').replaceChildren(...['Stroke',release?'Release at 6.60 s':'Paddle held','10.8 s'].map(t=>{
      const span=document.createElement('span');span.textContent=t;return span;
    }));
  } else {
    $('otherTank').href='?echo';$('otherTank').textContent='Returning wave & cork ↗';
  }
}
const workerFile=echo?'./pool-echo-worker.js':largePool?'./pool-paddle-worker.js':'./flow-map-worker.js';
const workerURL=new URL(workerFile,import.meta.url);
if(release)workerURL.searchParams.set('release','1');
const worker = new Worker(workerURL, { type: 'module' });
let traces, frame, time = 0, running = false, previousTick = 0, waiting = false, pending = false, version = 0;
const end = () => echo?10.8:0.72 + Number($('hold').value) + 0.35;
function fill(input) {
  input.style.setProperty('--fill', 100*(input.value-input.min)/(input.max-input.min)+'%');
}
function requestFrame() {
  if (!traces) return;
  if (waiting) { pending = true; return; }
  pending = false; waiting = true;
  worker.postMessage({ id:version, time, stroke:$('stroke').value, hold:Number($('hold').value) });
}
function transport() {
  $('pause').textContent = running ? 'Pause' : 'Resume';
  $('pause').disabled = !running && (time <= 0 || time >= end());
  $('time').max = end().toFixed(3);
  $('time').value = time;
  $('clock').textContent = time.toFixed(2)+' s';
  fill($('time')); fill($('hold'));
}
function seek(t, play) {
  version++; time = t; running = play; previousTick = 0;
  transport(); requestFrame();
}
function animate(stamp) {
  if (!running) return;
  if (previousTick) time = Math.min(end(), time + (stamp-previousTick)/(echo?1000:4000));
  previousTick = stamp;
  if (time >= end()) running = false;
  transport(); requestFrame();
  if (running) animation = requestAnimationFrame(animate);
}
let animation = 0;
function play(t) {
  cancelAnimationFrame(animation);
  seek(t, true);
  animation = requestAnimationFrame(animate);
}
$('run').onclick = () => play(0);
$('pause').onclick = () => running ? seek(time,false) : play(time);
$('reset').onclick = () => seek(0,false);
$('time').oninput = () => seek(Number($('time').value),false);
$('stroke').onchange = () => seek(0,false);
$('hold').oninput = () => {
  $('holdValue').textContent = Number($('hold').value).toFixed(2)+' s';
  seek(0,false);
};
$('magnify').onchange = () => { $('gainLabel').textContent = 'Motion ×'+($('magnify').checked ? displayGain : 1); draw(); };
document.addEventListener('visibilitychange',() => { previousTick = 0; });

function draw() {
  const w = canvas.clientWidth, h = canvas.clientHeight, dpr = window.devicePixelRatio || 1;
  if (!w || !h) return;
  if (canvas.width !== Math.round(w*dpr) || canvas.height !== Math.round(h*dpr)) {
    canvas.width = Math.round(w*dpr); canvas.height = Math.round(h*dpr);
  }
  ctx.setTransform(dpr,0,0,dpr,0,0);
  if (largePool) {
    drawPaddlePool(ctx,w,h,frame?.position,$('magnify').checked ? displayGain : 1,echo?(frame?.cork??offCenterCork):null);
    return;
  }
  ctx.fillStyle = '#122e34'; ctx.fillRect(0,0,w,h);
  const scale = Math.min((w-56)/6, (h-131)/3.25);
  const left = (w-6*scale)/2, bottom = (h+3*scale)/2-3;
  const X = x => left+x*scale, Y = y => bottom-(y+3)*scale;
  const gain = $('magnify').checked ? 24 : 1;
  const q = frame?.position ?? new Float64Array(11);
  const water = ctx.createLinearGradient(0,Y(0),0,Y(-3));
  water.addColorStop(0,'#2a7477'); water.addColorStop(0.48,'#20575e'); water.addColorStop(1,'#163c45');
  ctx.beginPath();
  for (let i = 0; i <= 180; i++) {
    let eta = 0;
    for (let k = 0; k < 8; k++) eta += q[k]*Math.cos((k+1)*Math.PI*i/180);
    const x = X(6*i/180), y = Y(gain*eta);
    if (i === 0) ctx.moveTo(x,y); else ctx.lineTo(x,y);
  }
  ctx.strokeStyle = '#9de8d5'; ctx.lineWidth = 2; ctx.stroke();
  ctx.lineTo(X(6),Y(-3)); ctx.lineTo(X(0),Y(-3)); ctx.closePath(); ctx.fillStyle = water; ctx.fill();
  ctx.save(); ctx.clip();
  if (frame) {
    ctx.strokeStyle = '#86d9ca66'; ctx.lineWidth = 1; ctx.beginPath();
    traces.forEach(([x,y,start],i) => {
      const px = X(x+gain*frame.offsets[2*i]), py = Y(y+gain*frame.offsets[2*i+1]);
      if (start) ctx.moveTo(px,py); else ctx.lineTo(px,py);
    });
    ctx.stroke();
  }
  const [cx,cy] = specimen.center, angle = gain*q[10], c = Math.cos(angle), s = Math.sin(angle);
  ctx.beginPath();
  specimen.polygon.forEach(([x,y],i) => {
    const px = X(cx+gain*q[8]+c*(x-cx)-s*(y-cy));
    const py = Y(cy+gain*q[9]+s*(x-cx)+c*(y-cy));
    if (i) ctx.lineTo(px,py); else ctx.moveTo(px,py);
  });
  ctx.closePath(); ctx.fillStyle = '#cd9565'; ctx.fill(); ctx.strokeStyle = '#ffe0ad'; ctx.lineWidth = 1.5; ctx.stroke();
  ctx.beginPath(); ctx.arc(X(cx+gain*q[8]),Y(cy+gain*q[9]),3,0,2*Math.PI); ctx.fillStyle = '#503c30'; ctx.fill();
  ctx.restore();
  ctx.strokeStyle = '#90aaa9'; ctx.lineWidth = 1; ctx.beginPath();
  ctx.moveTo(X(0),Y(0.12)); ctx.lineTo(X(0),Y(-3)); ctx.lineTo(X(6),Y(-3)); ctx.lineTo(X(6),Y(0.12)); ctx.stroke();
  ctx.fillStyle = '#aac4c3'; ctx.font = '10px ui-monospace, monospace'; ctx.textAlign = 'center';
  for (let i=0; i<=6; i++) {
    ctx.fillRect(X(i)-0.5,Y(-3),1,5); ctx.fillText(i === 6 ? '6 m' : String(i),X(i),Y(-3)+18);
  }
}
worker.onmessage = ({data}) => {
  if (data.traces) { if(data.modes)setPoolViewModes(data.modes);traces = data.traces; requestFrame(); return; }
  waiting = false;
  if (data.id === version) {
    frame = data; $('controls').disabled = false;
    $('phase').textContent = data.phase;
    $('energy').textContent = release ? (data.sideways*1000).toFixed(2)+' mm' : echo ? (data.heave*1000).toFixed(2)+' mm' : data.energy.toFixed(3)+' J';
    $('impulse').textContent = release ? data.torque.toFixed(3)+' N·m' : echo ? data.force.toFixed(2)+' N' : (Math.abs(data.impulse)<0.0005 ? 0 : data.impulse).toFixed(3)+' N·s';
    draw();
  }
  if (pending) requestFrame();
};
worker.onerror = () => {
  running = false; $('controls').disabled = true; $('phase').textContent = 'Tank failed to initialize. Reload to retry.';
};
new ResizeObserver(draw).observe(canvas);
transport();
