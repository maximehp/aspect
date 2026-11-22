import { Flume, depth, passages, pourVolume } from './flume-law.js';
import { createFlumeView } from './flume-view.js';
const $=id=>document.getElementById(id);
const host=$('scene');
let sim=new Flume(),paused=false,previous=null,dirty=true,noticeTimer,view,lastBrush=-Infinity;
sim.brush(3,.22,.095);sim.advance(.085);
const fill=el=>el.style.setProperty('--fill',((el.value-el.min)/(el.max-el.min)*100)+'%');
function notice(s){$('notice').textContent=s;clearTimeout(noticeTimer);noticeTimer=setTimeout(()=>$('notice').textContent='',2000);}
function info(){
  const load=sim.loads(),p=sim.piston.at(sim.time).sum;
  $('volume').textContent=(1000*sim.volume()).toFixed(2)+' L';
  $('catch').textContent=Math.round(1e6*sim.caught())+' mL';
  $('load').textContent=load.gate.toFixed(2)+' N';
  $('position').textContent=(1000*p).toFixed(1)+' mm';
  $('pour').disabled=!sim.stock || sim.time<sim.inletEnds;
  $('push').disabled=sim.time<sim.strokeEnds;
  $('dip').disabled=sim.time<sim.dipEnds;
  $('jug').textContent=(Math.max(0,4*pourVolume-sim.nozzle.at(sim.time).sum)*1000).toFixed(2)+' L available';
  $('gateValue').textContent=sim.gate===1?'Open':(sim.gate===0?'Closed':Math.round(sim.gate*100)+'%');
  $('tiltValue').textContent=sim.tilt===0?'Level':(Math.abs(sim.tilt)*180/Math.PI).toFixed(2)+'° '+(sim.tilt>0?'left down':'right down');
  $('play').textContent=paused?'Resume':'Pause';
}
function wake(){if(paused){paused=false;previous=null;}dirty=true;}
function control(tool,hit){
  if(tool==='pour'){if(sim.pour()){wake();notice('Pouring 450 mL');}}
  if(tool==='paddle'){if(sim.shove()){wake();notice('Paddle pushed');}}
  if(tool==='cork'){if(sim.dip()){wake();notice('Cork dipped');}}
  if(tool==='gate'){$('gate').value=sim.gate>.5?0:100;setGate();}
  if(tool==='water' && sim.time-lastBrush>.14){sim.brush(hit.e,hit.s,hit.velocity);lastBrush=sim.time;wake();}
  info();
}
function setGate(){sim.setGate(+$('gate').value/100);fill($('gate'));wake();info();}
function setTilt(){sim.setTilt(+$('tilt').value);fill($('tilt'));wake();info();}
function pause(){paused=!paused;previous=null;info();}
function reset(){sim=new Flume();previous=null;lastBrush=-Infinity;paused=false;dirty=true;$('gate').value=100;$('tilt').value=0;fill($('gate'));fill($('tilt'));info();notice('Water reset');}
$('pour').onclick=()=>control('pour');$('push').onclick=()=>control('paddle');$('dip').onclick=()=>control('cork');$('gate').oninput=setGate;$('tilt').oninput=setTilt;
$('level').onclick=()=>{$('tilt').value=0;setTilt();};$('restart').onclick=reset;$('play').onclick=pause;
$('tip').onclick=()=>{$('tilt').value=-2;setTilt();};
document.addEventListener('keydown',e=>{
 if(e.repeat || e.altKey||e.ctrlKey||e.metaKey||/INPUT|SELECT/.test(e.target.tagName))return;
 if(e.code==='Space'&&e.target.tagName!=='BUTTON'){e.preventDefault();pause();}
 if(e.code==='KeyW')control('pour');if(e.code==='KeyP')control('paddle');if(e.code==='KeyC')control('cork');
});
try{view=createFlumeView(host,control);}
catch(error){
 console.warn('Using the plan view',error);host.replaceChildren();
 const cv=document.createElement('canvas');host.append(cv);const ctx=cv.getContext('2d');
 let scale,ox,oz;
 function draw(){
   const w=cv.width=host.clientWidth,h=cv.height=host.clientHeight;
   scale=Math.min(w/1.14,h/.65);ox=w/2;oz=h/2-.09*scale;
   ctx.fillStyle='#254349';ctx.fillRect(0,0,w,h);
   for(let e=0;e<passages.length;e++){
     const r=passages[e],cuts=sim.profile(e,128);
     for(let i=1;i<cuts.length;i++){
       const x=cuts[i-1],length=cuts[i]-x,f=sim.sample(e,x+length/2);
       const light=Math.max(30,Math.min(78,52+(f.height-depth)*800+f.slope*40));
       ctx.fillStyle='hsl(177 39% '+light+'%)';ctx.fillRect(ox+(r.x+x)*scale,oz+(r.z-r.width/2)*scale,length*scale+.5,r.width*scale);
     }
   }
   ctx.fillStyle='#ba935c';ctx.fillRect(ox-2,oz-.17*scale,4,(1-sim.gate)*.135*scale);
   ctx.fillStyle='#cf966c';ctx.fillRect(ox+(.48+sim.piston.at(sim.time).sum)*scale,oz-.17*scale,5,.34*scale);
   ctx.fillStyle='#d09e6d';ctx.beginPath();ctx.arc(ox-.24*scale,oz+.099*scale,.036*scale,0,2*Math.PI);ctx.fill();
 }
 cv.onpointerdown=e=>{const b=cv.getBoundingClientRect(),x=(e.clientX-b.left-ox)/scale,z=(e.clientY-b.top-oz)/scale;
   const index=passages.findIndex(r=>x>=r.x&&x<=r.x+r.length&&Math.abs(z-r.z)<=r.width/2);
   if(index>=0)control('water',{e:index,s:x-passages[index].x,velocity:.15});};
 view={update(){},draw,home:draw};new ResizeObserver(draw).observe(host);notice('Plan view · WebGL is unavailable');
}
$('home').onclick=()=>view.home();
document.addEventListener('visibilitychange',()=>previous=null);
let nextText=0,visible=true;
new IntersectionObserver(([entry])=>{visible=entry.isIntersecting;dirty=true;}).observe(host);
function frame(now){
 if(!document.hidden){
   if(previous!==null && !paused){
     const active=sim.fronts.list.length||sim.kicks.length||sim.tilt||sim.piston.at(sim.time).v;
     sim.advance((now-previous)/1000);if(active)dirty=true;
   }
   if(dirty&&visible){view.update(sim);view.draw();dirty=false;}
   if(now>=nextText){info();nextText=now+80;}
 }
 previous=now;requestAnimationFrame(frame);
}
fill($('gate'));fill($('tilt'));info();requestAnimationFrame(frame);
