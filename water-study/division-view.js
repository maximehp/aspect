const byId=id=>document.getElementById(id);
const worker=new Worker(new URL('./division-worker.js',import.meta.url),{type:'module'});
const canvas=byId('tank'),ctx=canvas.getContext('2d'),layer=document.createElement('canvas');
const end=()=>byId('forcing').value==='reverse'?60:40;
let pending=false,busy=false,request=0,frame=0,playing=false,lastTime=0;
function seek(value){
  frame=Math.min(value,end());byId('time').max=end();byId('time').value=frame;
  byId('time').style.setProperty('--fill',(frame/end()*100)+'%');byId('endTime').textContent=(end()*.004).toFixed(3);
  byId('clock').textContent=(frame*.004).toFixed(3);request++;
  if(busy){pending=true;return;}
  busy=true;worker.postMessage({id:request,frame,forcing:byId('forcing').value});
}
function draw(){
  const w=canvas.clientWidth,h=canvas.clientHeight;if(!w||!h)return;
  const scale=window.devicePixelRatio||1;
  canvas.width=w*scale;canvas.height=h*scale;ctx.setTransform(scale,0,0,scale,0,0);
  ctx.fillStyle='#122e34';ctx.fillRect(0,0,w,h);
  if(layer.width===160){
    const size=Math.min(w-16,h-12);
    ctx.drawImage(layer,(w-size)/2,(h-size)/2,size,size);
  }
}
worker.onmessage=({data})=>{
  busy=false;
  if(data.id===request){
    const n=data.size;layer.width=n;layer.height=n;
    const c=layer.getContext('2d'),pixels=c.createImageData(n,n);
    for(let x=0;x<n;x++)for(let y=0;y<n;y++){
      const rho=data.image[x*n+y],i=4*((n-1-y)*n+x);
      const t=Math.max(0,Math.min(1,(rho-2)*5));
      const rgb=rho>2?[114-49*t,199-22*t,190-17*t]:[18,46,52];
      pixels.data.set([...rgb,255],i);
    }
    c.putImageData(pixels,0,0);draw();byId('controls').disabled=false;
    byId('phase').textContent=data.components===1?'Connected liquid':'Separated · '+data.components+' lobes';
    byId('gap').textContent=data.gap.toFixed(3);
    byId('speed').textContent=data.velocities.map(v=>Math.abs(v)<.0005?'0.000':v.toFixed(3)).join(' / ');
  }
  if(pending){pending=false;seek(frame);}
};
worker.onerror=()=>{playing=false;byId('phase').textContent='Liquid calculation failed';};
function stop(){playing=false;byId('pause').disabled=true;}
function animate(t){
  if(!playing)return;
  if(!lastTime)lastTime=t;
  if(t-lastTime>=90 && !busy){lastTime=t;seek(Math.min(end(),frame+1));}
  if(frame===end())stop();else requestAnimationFrame(animate);
}
byId('run').onclick=()=>{if(playing)return;if(frame===end())seek(0);playing=true;lastTime=0;byId('pause').disabled=false;requestAnimationFrame(animate);};
byId('pause').onclick=stop;
byId('reset').onclick=()=>{stop();seek(0);};
byId('time').oninput=()=>{stop();seek(Number(byId('time').value));};
byId('forcing').onchange=()=>seek(frame);
new ResizeObserver(draw).observe(canvas);seek(0);
