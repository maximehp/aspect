import {planarFront} from './open-front.js';
const get=id=>document.getElementById(id);
const panel=get('open-channel'),cv=get('channel-view'),ctx=cv.getContext('2d');
const left=get('left-current'),right=get('right-current'),h=.06;
const duration=1.15;
let front,time=0,last=0,frame=0;
function configure(){
  const u=+left.value,v=+right.value;
  for(const [input,label,speed] of [[left,'left-speed',u],[right,'right-speed',v]]){
    get(label).textContent=speed.toFixed(2)+' m/s';
    input.style.setProperty('--fill',((speed+2.5)/5*100)+'%');
  }
  front=planarFront({h,u,v:.06},{h,u:v,v:-.06});time=0;cancelAnimationFrame(frame);frame=0;draw();
}
function draw(){
 if(!panel.open)return;
 const w=cv.clientWidth,H=cv.clientHeight,dpr=Math.min(devicePixelRatio,1.6);
 if(cv.width!==Math.round(w*dpr)||cv.height!==Math.round(H*dpr)){cv.width=Math.round(w*dpr);cv.height=Math.round(H*dpr);}
 ctx.setTransform(dpr,0,0,dpr,0,0);
 const L=3.2,scale=(w*.89)/(2*L),vert=H*2.45,base=H*.77,skew=w*.042,back=H*.15;
 const x=v=>w*.035+(v+L)*scale;
 const poly=(pts,color)=>{ctx.beginPath();ctx.moveTo(...pts[0]);for(const p of pts.slice(1))ctx.lineTo(...p);ctx.closePath();ctx.fillStyle=color;ctx.fill();};
 const sky=ctx.createLinearGradient(0,0,0,H);sky.addColorStop(0,'#365359');sky.addColorStop(1,'#233d41');ctx.fillStyle=sky;ctx.fillRect(0,0,w,H);
 poly([[x(-L),base],[x(L),base],[x(L)+skew,base-back],[x(-L)+skew,base-back]],'#a99e87');
 for(let mark=-3;mark<=3;mark+=.25){ctx.beginPath();ctx.moveTo(x(mark),base);ctx.lineTo(x(mark)+skew,base-back);ctx.strokeStyle='#7f796e';ctx.lineWidth=.7;ctx.stroke();}
 // Real fronts determine the analytic pieces. Only the curved fan is tessellated for drawing.
 const cuts=[-L,...new Set((time?front.knots:[0]).map(v=>v*time).filter(v=>v>-L&&v<L)),L];
 let dry=0;
 for(let i=1;i<cuts.length;i++){
   const a=cuts[i-1],b=cuts[i];if(b<=a)continue;
   const state=s=>time?front.sample(s/time):{h,v:s<0?.06:-.06};
   const center=state((a+b)/2);if(center.h===0){dry+=b-a;continue;}
   const frontEdge=[],rear=[];
   for(let j=0;j<=16;j++){
     const s=a+(b-a)*j/16;
     // Evaluate each one-sided edge from the interior so an actual bore stays vertical.
     const f=state(s+(j===0?1:j===16?-1:0)*(b-a)*1e-9),y=base-f.h*vert;
     frontEdge.push([x(s),y]);rear.push([x(s)+skew,y-back]);
   }
   const blue=center.v>=0;
   poly([...frontEdge,...rear.slice().reverse()],blue?'#8bd4ce':'#a4ded4');
   poly([...frontEdge,[x(b),base],[x(a),base]],blue?'#448b90':'#518f90');
   const end=frontEdge.length-1;
   poly([frontEdge[end],rear[end],[rear[end][0],base-back],[frontEdge[end][0],base]],blue?'#529d9c':'#67a8a2');
 }
 ctx.font='11px system-ui';ctx.textAlign='center';ctx.fillStyle='#c3d8d3';
 for(let n=-3;n<=3;n++){ctx.fillText(n+' m',x(n),base+18);}
 get('channel-time').textContent=time.toFixed(2)+' s since release';
 get('channel-depth').textContent=dry>.0001?'Dry gap '+dry.toFixed(2)+' m':'Depth at center '+(100*(time?front.sample(0).h:h)).toFixed(1)+' cm';
}
function tick(now){
 if(!panel.open||document.hidden){frame=0;return;}
 if(last)time=Math.min(duration,time+(now-last)/1000);
 last=now;draw();frame=time<duration?requestAnimationFrame(tick):0;
}
function release(){configure();last=0;if(panel.open)frame=requestAnimationFrame(tick);}
left.oninput=right.oninput=configure;get('release-currents').onclick=release;
get('reverse-currents').onclick=()=>{left.value=-(+left.value);right.value=-(+right.value);release();};
panel.addEventListener('toggle',()=>{if(panel.open)release();else{cancelAnimationFrame(frame);frame=0;}});
new ResizeObserver(draw).observe(cv);
function followLink(){if(location.hash==='#open-channel'){panel.open=true;panel.scrollIntoView();}}
window.addEventListener('hashchange',followLink);configure();followLink();
