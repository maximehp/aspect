import { aperture, attraction, impact, opening, sheet, SheetPair } from './contact-law.js';
import { makeView } from './contact-view.js';

const $ = id => document.getElementById(id);
const host = $('scene');
let view;
try { view = makeView(host); }
catch (error) {
  console.warn('Using the section renderer', error);
  host.replaceChildren();
  const canvas=document.createElement('canvas');host.append(canvas);
  const ctx=canvas.getContext('2d');
  let current;
  function draw(){
    if(!current)return;
    canvas.width=host.clientWidth;canvas.height=host.clientHeight;
    const w=canvas.width,h=canvas.height,s=Math.min(w/.26,h/.13);
    ctx.fillStyle='#20383e';ctx.fillRect(0,0,w,h);
    for(const side of [-1,1]){
      ctx.beginPath();ctx.moveTo(w/2+side*s*current.back,h/2-s*aperture);
      for(let i=0;i<=160;i++){const y=aperture*(i/80-1);ctx.lineTo(w/2+side*s*current.gap(Math.abs(y))/2,h/2+s*y);}
      ctx.lineTo(w/2+side*s*current.back,h/2+s*aperture);ctx.closePath();
      ctx.fillStyle='#5aa8ac';ctx.fill();ctx.strokeStyle='#b2efdf';ctx.stroke();
      if(current.target!==undefined){
        ctx.save();ctx.clip();ctx.strokeStyle='#8dd7cb';
        for(let stripe=-2;stripe<=2;stripe++){
          ctx.beginPath();
          for(let j=0;j<=100;j++){
            const q=j/100;
            const y=stripe*.026+.0045*Math.cos(4*q)+side*current.shearTravel*Math.sin(2*Math.PI*q);
            const x=w/2+side*s*(current.gap(0)/2+q*sheet.depth);
            if(j===0)ctx.moveTo(x,h/2-s*y);else ctx.lineTo(x,h/2-s*y);
          }
          ctx.stroke();
        }
        ctx.restore();
      }
    }
  }
  view={field(f){current=f;},draw,home:draw,setCut:draw};new ResizeObserver(draw).observe(host);
  $('renderError').hidden=false;$('renderError').textContent='WebGL unavailable · showing the same liquid in cross-section.';
  $('section').disabled=$('home').disabled=true;
}

let pair=new SheetPair(),mode='sheets',running=true,progress=0,lastFrame=null;
let redraw=true,lastGap=NaN,lastReaction=NaN,lastTravel=NaN;
const descriptions={
  sheets:'Bring two sheets of water together and pull on them after they meet.',
  impact:'Watch the contact patch grow as two curved water surfaces approach.',
  opening:'Follow the opening between two water surfaces as the central load falls.'
};
const mm=value=>(1000*value).toFixed(1)+' mm';
const pa=value=>Math.round(value)+' Pa';
function fill(el){el.style.setProperty('--fill',(100*(el.value-el.min)/(el.max-el.min))+'%');}
function readings(labels,values) {
  for(let i=0;i<3;i++){
    const label=$('measure'+(i+1)),value=$('value'+(i+1));
    if(label.textContent!==labels[i])label.textContent=labels[i];
    if(value.textContent!==values[i])value.textContent=values[i];
  }
}
function ui(){
  $('play').textContent=running?'Pause':(mode!=='sheets' && progress>=1?'Replay':'Play');
  $('tap').disabled=mode==='sheets' && pair.h===0;
  $('target').value=1000*pair.target;$('targetValue').textContent=mm(pair.target);
  $('incidentValue').textContent=$('incident').value+' mm/s';$('rateValue').textContent=$('rate').value+' Pa/s';
  for(const id of ['target','incident','rate','time'])fill($(id));
}
function update(){
  let frame,state,geometryChanged=true;
  if(mode==='sheets'){
    const normal=pair.reaction(), gap=pair.h;
    geometryChanged=redraw || !(Math.abs(gap-lastGap)<1e-12) || normal!==lastReaction;
    if(!geometryChanged && pair.shearTravel===lastTravel)return;
    lastGap=gap;lastReaction=normal;lastTravel=pair.shearTravel;
    frame={gap:()=>gap,pressure:()=>normal,back:sheet.depth+gap/2,target:pair.target,pressureScale:80,shearTravel:pair.shearTravel};
    state=gap===0?'In contact':(Math.abs(pair.v)<1e-5?'Separated':(pair.v<0?'Approaching':'Moving apart'));
    readings(['Gap','Cohesive pull','Contact pressure'],[mm(gap),pa(attraction(gap)),pa(normal)]);
  }else{
    if(!redraw && !running)return;
    const n=+$('profile').value,speed=+$('incident').value/1000;
    const end=0.014*({2:2/3,4:8/15,6:16/35})[n]*(.67**n)/speed;
    const t=mode==='impact'?(progress*1.55-.55)*end:progress*.128;
    const solution=mode==='impact'?impact(t,n,speed):opening(Math.max(t,0),+$('rate').value);
    frame={...solution,back:mode==='impact'?.040:.032,pressureScale:mode==='impact'?30:4};
    if(mode==='impact'){
      state=t<0?'Approaching':'Contact spreading';
      readings(['Patch radius','Force per side','Impulse per side'],[mm(solution.a),Number.isFinite(solution.force)?solution.force.toFixed(3)+' N':'∞', (solution.impulse*1000).toFixed(3)+' mN·s']);
    }else{
      state=t===0?'In contact':'Center opening';
      readings(['Open radius','Center gap','Open volume'],[mm(solution.a),mm(solution.gap(0)),(solution.volume*1e6).toFixed(2)+' mL']);
    }
    $('time').value=Math.round(progress*1000);fill($('time'));$('timeValue').textContent=(t*1000).toFixed(1)+' ms';
  }
  $('state').textContent=state;$('tap').disabled=pair.h===0;
  view.field(frame,geometryChanged);view.draw();redraw=false;
}
function reset(){
  pair=new SheetPair();progress=0;running=true;redraw=true;lastFrame=null;
  ui();update();
}
function actionTarget(target){pair.pull(target);running=true;redraw=true;ui();update();}
$('close').onclick=()=>actionTarget(-.005);
$('pull').onclick=()=>actionTarget(.055);
$('target').oninput=()=>actionTarget(+$('target').value/1000);
$('tap').onclick=()=>{pair.tap();running=true;redraw=true;ui();update();};
$('stir').onclick=()=>{pair.stir();running=true;redraw=true;ui();update();};
$('home').onclick=()=>{view.home();view.draw();};
$('restart').onclick=reset;
function play(){
  if(!running && mode!=='sheets' && progress>=1)progress=0;
  running=!running;lastFrame=null;redraw=true;ui();update();
}
$('play').onclick=play;
$('section').onchange=()=>{view.setCut($('section').checked);redraw=true;update();};
$('experiment').onchange=()=>{
  mode=$('experiment').value;
  $('sheetControls').hidden=mode!=='sheets';$('impactControls').hidden=mode!=='impact';$('openingControls').hidden=mode!=='opening';
  $('timeline').hidden=mode==='sheets';
  document.querySelector('.title-row p').textContent=descriptions[mode];
  view.home();reset();
};
for(const id of ['incident','profile','rate'])$(id).oninput=()=>{redraw=true;ui();update();};
$('time').oninput=()=>{progress=+$('time').value/1000;running=false;redraw=true;ui();update();};
document.addEventListener('keydown',e=>{
  if(e.target.closest('input,select,button,a') || e.repeat)return;
  if(e.code==='Space'){e.preventDefault();play();}
  if(e.key.toLowerCase()==='r')reset();
});
document.addEventListener('visibilitychange',()=>{lastFrame=null;});
function tick(now){
  const delta=lastFrame===null?0:(now-lastFrame)/1000;
  lastFrame=now;
  if(!document.hidden && running && delta>0){
    if(mode==='sheets')pair.advance(delta*.24);
    else{
      progress=Math.min(1,progress+delta/5);
      if(progress===1){running=false;redraw=true;ui();}
    }
    update();
  }
  requestAnimationFrame(tick);
}
ui();update();requestAnimationFrame(tick);
