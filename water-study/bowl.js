import {stage,R,rim,volume} from './bowl-law.js';
import {AffineBowl,materialPoint,singularValues} from './bowl-affine.js';
import {createBowlView} from './bowl-view.js';
const $=id=>document.getElementById(id),host=$('scene');
let model=new AffineBowl(),t=0,previous=null,paused=false,dirty=true,view,pointer,noticeTimer;
function notice(str){$('notice').textContent=str;clearTimeout(noticeTimer);noticeTimer=setTimeout(()=>$('notice').textContent='',2000);}
function planView(){
 const canvas=document.createElement('canvas');host.replaceChildren(canvas);const ctx=canvas.getContext('2d');
 function meters(){return Math.min(host.clientWidth,host.clientHeight)*.84/(2*rim);}
 function point(cx,cy,s){const b=host.getBoundingClientRect(),f=meters(),body=stage(s);
  const x=(cx-b.left-b.width/2)/f-body.x,z=(cy-b.top-b.height/2)/f-body.z;
  return {x,z,wet:Math.hypot(...materialPoint(s,x,z))<=R};}
 function draw(s){
  if(canvas.width!==host.clientWidth||canvas.height!==host.clientHeight){canvas.width=host.clientWidth;canvas.height=host.clientHeight;}
  const f=meters(),body=stage(s);
  ctx.setTransform(1,0,0,1,0,0);ctx.fillStyle='#344e52';ctx.fillRect(0,0,canvas.width,canvas.height);
  ctx.setTransform(f,0,0,f,canvas.width/2+body.x*f,canvas.height/2+body.z*f);
  const circle=(r,fill)=>{ctx.beginPath();ctx.arc(0,0,r,0,2*Math.PI);if(fill){ctx.fillStyle=fill;ctx.fill();}else ctx.stroke();};
  circle(rim,'#c3c8b7');ctx.lineWidth=.0015;ctx.strokeStyle='#849291';
  for(let i=1;i<=9;i++)circle(.05*i);
  ctx.save();ctx.rotate(s.heading);ctx.strokeStyle='#3f5352';ctx.lineWidth=.003;
  for(let i=0;i<12;i++){ctx.beginPath();ctx.moveTo(i===0?.346:.378,0);ctx.lineTo(.405,0);ctx.stroke();ctx.rotate(Math.PI/6);}ctx.restore();
  ctx.translate(s.x,s.z);ctx.transform(s.A[0],s.A[2],s.A[1],s.A[3],0,0);
  const pigment=ctx.createRadialGradient(0,0,0,0,0,R);pigment.addColorStop(0,'#3f9c9eeb');pigment.addColorStop(1,'#82c4bdba');circle(R,pigment);
  ctx.strokeStyle='#327f8e';ctx.lineWidth=.006;ctx.beginPath();ctx.arc(.077,-.035,.066,-1.8,1.7);ctx.stroke();
 }
 return {point,draw,home(){},orbit(){},zoom(){}};
}
try{view=createBowlView(host);}catch(error){console.warn('Using the bowl plan view',error);view=planView();notice('Plan view · WebGL is unavailable');}
function toggle(){paused=!paused;previous=null;dirty=true;$('play').textContent=paused?'Resume':'Pause';}
function wake(){if(paused)toggle();dirty=true;}
function drive(vx,vz,db,j,strain=0){
 const fraction=model.drive(t,vx,vz,db,j,strain);wake();
 if(fraction<.6)notice('Stroke limited at the rim');
}
function reset(){model=new AffineBowl();t=0;previous=null;paused=false;dirty=true;$('play').textContent='Pause';notice('Water reset');}
$('push').onclick=()=>drive(.40,-.12,0,0);$('spread').onclick=()=>drive(0,0,1.65,0);
$('spin').onclick=()=>drive(0,0,0,1.95);$('reverse').onclick=()=>drive(0,0,0,-1.95);
$('stretch').onclick=()=>drive(0,0,0,0,1.15);
$('play').onclick=toggle;$('restart').onclick=reset;$('home').onclick=()=>{view.home();dirty=true;};
document.addEventListener('keydown',e=>{
 if(e.altKey||e.ctrlKey||e.metaKey||e.repeat)return;
 if(e.code==='Space'&&e.target.tagName!=='BUTTON'){e.preventDefault();toggle();}
 const id={KeyP:'push',KeyS:'spin',KeyE:'spread',KeyX:'stretch'}[e.code];if(id)$(id).click();
});
host.onpointerdown=e=>{
 if(!e.isPrimary)return;host.setPointerCapture(e.pointerId);
 const state=model.state(t),hit=view.point(e.clientX,e.clientY,state);
 pointer={cx:e.clientX,cy:e.clientY,px:e.clientX,py:e.clientY,hit,state,
  orbit:e.button!==0||e.altKey||!hit?.wet};
};
host.onpointermove=e=>{
 if(!pointer)return;if(pointer.orbit){view.orbit(e.clientX-pointer.px,e.clientY-pointer.py);dirty=true;}
 pointer.px=e.clientX;pointer.py=e.clientY;
};
host.onpointerup=e=>{
 const p=pointer;pointer=null;if(!p||p.orbit)return;
 const to=view.point(e.clientX,e.clientY,p.state);if(!to)return;
 let x=to.x-p.hit.x,z=to.z-p.hit.z;
 if(Math.hypot(e.clientX-p.cx,e.clientY-p.cy)<4){x=.042;z=0;}
 const reach=Math.hypot(x,z),gain=4.0*Math.min(1,.21/Math.max(reach,1e-10));
 // Carry the grabbed material point to the release time.
 const s=model.state(t),[X,Z]=materialPoint(p.state,p.hit.x,p.hit.z);
 const ax=s.x+s.A[0]*X+s.A[1]*Z,az=s.z+s.A[2]*X+s.A[3]*Z;
 if(model.swipe(t,ax,az,gain*x,gain*z)<.6)notice('Stroke limited at the rim');wake();
};
host.onlostpointercapture=()=>{pointer=null;};host.oncontextmenu=e=>e.preventDefault();
host.addEventListener('wheel',e=>{e.preventDefault();view.zoom(e.deltaY);dirty=true;},{passive:false});
new ResizeObserver(()=>dirty=true).observe(host);document.addEventListener('visibilitychange',()=>previous=null);
let nextRead=0,visible=true;
new IntersectionObserver(([entry])=>{visible=entry.isIntersecting;dirty=true;}).observe(host);
function frame(now){
 if(!document.hidden){
  if(previous!==null&&!paused)t+=(now-previous)/1000;
  const s=model.state(t),body=stage(s);
  const start=model.origin,moving=!model.still||start.vx||start.vz||start.x||start.z||start.spin;
  if(visible&&(dirty||(!paused&&moving))){view.draw(s);dirty=false;}
  if(now>nextRead){$('volume').textContent=(1000*volume).toFixed(2)+' L';$('diameter').textContent=(200*R*singularValues(s.A)[0]).toFixed(1)+' cm';
   $('travel').textContent=(1000*Math.hypot(body.x,body.z)).toFixed(1)+' mm';$('force').textContent=Math.hypot(body.fx,body.fz).toFixed(2)+' N';nextRead=now+80;}
 }
 previous=now;requestAnimationFrame(frame);
}
model.drive(0,.21,-.08,0,.85,.55);requestAnimationFrame(frame);
