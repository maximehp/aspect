import { basin, Liquid } from './material.js';
import { Reconstruction } from './reconstruction.js';
import { Skin } from './surface.js';
const $ = id => document.getElementById(id);
const host=$('scene'),sim=new Liquid(),scene=new THREE.Scene();
const renderer=new THREE.WebGLRenderer({antialias:true,alpha:false,powerPreference:'high-performance'});
renderer.setPixelRatio(Math.min(window.devicePixelRatio,1.7));
renderer.outputEncoding=THREE.sRGBEncoding;
renderer.shadowMap.enabled=true; renderer.shadowMap.type=THREE.PCFSoftShadowMap;renderer.shadowMap.autoUpdate=false;
host.appendChild(renderer.domElement);
scene.background=new THREE.Color(0x213b44).convertSRGBToLinear();scene.fog=new THREE.FogExp2(new THREE.Color(0x325059).convertSRGBToLinear(),.066);
const worldToClip=new THREE.Matrix4();
const camera=new THREE.PerspectiveCamera(35,1,.30,80),target=new THREE.Vector3(0,.32,0);
let yaw=.40,pitch=.54,zoom=1,paused=false,mode='paddle',drag=null,previous=0,accumulator=0;
let feedbackTimer,dirty=true;
function feedback(t){$('feedback').textContent=t;$('feedback').classList.add('on');clearTimeout(feedbackTimer);feedbackTimer=setTimeout(()=>$('feedback').classList.remove('on'),1650);}
function cameraPose(){
  const distance=Math.max(7.30,12.1/camera.aspect)*zoom;
  camera.position.set(target.x+distance*Math.cos(pitch)*Math.sin(yaw),target.y+distance*Math.sin(pitch),target.z+distance*Math.cos(pitch)*Math.cos(yaw));
  dirty=true; camera.lookAt(target);camera.updateMatrixWorld();worldToClip.multiplyMatrices(camera.projectionMatrix,camera.matrixWorldInverse);
}
const basic=(color,roughness=.65,metalness=0)=>new THREE.MeshStandardMaterial({color:new THREE.Color(color).convertSRGBToLinear(),roughness,metalness});
function box(w,h,d,material,x,y,z,parent=scene){
  const mesh=new THREE.Mesh(new THREE.BoxGeometry(w,h,d),material);mesh.position.set(x,y,z);
  mesh.receiveShadow=true;mesh.castShadow=true;parent.add(mesh);return mesh;
}
const hemisphere=new THREE.HemisphereLight(0xe2faff,0x77908b,.82);scene.add(hemisphere);
const key=new THREE.DirectionalLight(0xffecd3,1.32);key.position.set(-3,7,3);key.castShadow=true;
Object.assign(key.shadow.camera,{left:-4.5,right:4.5,top:4,bottom:-4,near:.1,far:20});key.shadow.mapSize.set(1024,1024);key.shadow.bias=-.0006;key.shadow.normalBias=.012;scene.add(key);
const rimLight=new THREE.DirectionalLight(0xa3dce6,.58);rimLight.position.set(3,3,-5);scene.add(rimLight);
function texture(size,paint,repeat=1){
  const cv=document.createElement('canvas');cv.width=cv.height=size;paint(cv.getContext('2d'),size);
  const t=new THREE.CanvasTexture(cv);t.wrapS=t.wrapT=THREE.RepeatWrapping;t.repeat.set(repeat,repeat);t.anisotropy=Math.min(8,renderer.capabilities.getMaxAnisotropy());t.encoding=THREE.sRGBEncoding;return t;
}
let seed=53921;
function rand(){seed=(1664525*seed+1013904223)>>>0;return seed/4294967296;}
const tile=texture(512,(ctx,s)=>{
  ctx.fillStyle='#c3d0c6';ctx.fillRect(0,0,s,s);
  for(let i=0;i<9000;i++){ctx.fillStyle=i%2?'#344c5020':'#ffffff32';ctx.fillRect(rand()*s,rand()*s,1.8,1.8);}
  ctx.lineWidth=6;ctx.strokeStyle='#728d8d';ctx.strokeRect(0,0,s,s);
  ctx.lineWidth=2;ctx.strokeStyle='#a2b6b0';
  for(let i=1;i<4;i++){ctx.beginPath();ctx.moveTo(s*i/4,0);ctx.lineTo(s*i/4,s);ctx.moveTo(0,s*i/4);ctx.lineTo(s,s*i/4);ctx.stroke();}
});
tile.repeat.set(6,4);
const floorMat=new THREE.MeshStandardMaterial({map:tile,roughness:.48});
const plinth=basic(0x35474b,.53,.12),trim=basic(0x829997,.37,.35),trace=basic(0xbed6cb,.52);
const ground=box(100,.12,100,basic(0x324b53,.91),0,-.48,0);
ground.castShadow=false;
box(4.92,.25,3.36,plinth,0,-.24,0);
box(4.76,.13,3.21,[trim,trim,floorMat,trim,trim,trim],0,-.065,0);
const AX=basin.x,AZ=basin.z,wallHeight=1.12;
const glass=new THREE.MeshPhongMaterial({color:0xafdcdb,specular:0xf2fffa,shininess:110,transparent:true,opacity:.038,depthWrite:false,side:THREE.DoubleSide});
const glassPanels=[];
for(const sign of [-1,1]){
  glassPanels.push(box(AX*2,wallHeight,.022,glass,0,wallHeight/2,sign*(AZ+.017)));
  glassPanels.push(box(.022,wallHeight,AZ*2,glass,sign*(AX+.017),wallHeight/2,0));
}
for(const m of glassPanels){m.castShadow=false;m.receiveShadow=false;m.renderOrder=4;}
const edge=new THREE.LineBasicMaterial({color:0xc5e4df,transparent:true,opacity:.53});
const fine=new THREE.LineBasicMaterial({color:0xafcac2,transparent:true,opacity:.36});
function lines(points,material){
  const mesh=new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(points.map(p=>new THREE.Vector3(...p))),material);
  mesh.renderOrder=5;scene.add(mesh);return mesh;
}
const outline=[],ticks=[];
for(const s of [-1,1]){
  outline.push([-AX,wallHeight,s*AZ],[AX,wallHeight,s*AZ],[s*AX,wallHeight,-AZ],[s*AX,wallHeight,AZ]);
  for(const t of [-1,1])outline.push([s*AX,0,t*AZ],[s*AX,wallHeight,t*AZ]);
}
for(let i=1;i<11;i++)ticks.push([-AX+.04,i*.1,-AZ],[-AX+(i%5===0?.24:.13),i*.1,-AZ]);
for(let i=0;i<44;i++)ticks.push([-2.16+i*.1,-.08,1.625],[-2.16+i*.1,-.08-(i%5===0?.06:.025),1.625]);
lines(outline,edge);lines(ticks,fine);
const blade=new THREE.Group();scene.add(blade);
const woodTex=texture(256,(c,s)=>{
  c.fillStyle='#bd7751';c.fillRect(0,0,s,s);
  for(let i=0;i<260;i++){const x=rand()*s;c.strokeStyle=i%3?'#70482838':'#efd4a846';c.beginPath();c.moveTo(x,0);c.bezierCurveTo(x+rand()*9,55,x-6,166,x+3,s);c.stroke();}
});
const wood=new THREE.MeshStandardMaterial({map:woodTex,color:0xffc19d,roughness:.36});
const bladeShape=new THREE.Shape();
bladeShape.moveTo(-.32,0);bladeShape.quadraticCurveTo(-.455,0,-.455,.13);bladeShape.lineTo(-.455,.61);
bladeShape.quadraticCurveTo(-.45,.72,-.29,.74);bladeShape.lineTo(-.09,.84);bladeShape.lineTo(.09,.84);
bladeShape.lineTo(.29,.74);bladeShape.quadraticCurveTo(.455,.72,.455,.61);bladeShape.lineTo(.455,.13);bladeShape.quadraticCurveTo(.455,0,.32,0);bladeShape.closePath();
const bladeGeo=new THREE.ExtrudeGeometry(bladeShape,{depth:.10,bevelEnabled:true,bevelSegments:3,steps:1,bevelSize:.025,bevelThickness:.025,curveSegments:8});
bladeGeo.translate(0,.10,-.05);bladeGeo.rotateY(Math.PI/2);
const bladeMesh=new THREE.Mesh(bladeGeo,wood);bladeMesh.castShadow=true;blade.add(bladeMesh);
function cylinder(radius,height,mat,parent,y){
  const mesh=new THREE.Mesh(new THREE.CylinderGeometry(radius,radius,height,24),mat);
  mesh.position.y=y;mesh.castShadow=true;parent.add(mesh);return mesh;
}
cylinder(.065,.75,wood,blade,1.23);cylinder(.073,.19,basic(0x343f3e,.46),blade,1.52);cylinder(.072,.032,basic(0xd6b786,.35,.45),blade,1.417);
const corkTexture=texture(256,(ctx,s)=>{
  ctx.fillStyle='#cc9a64';ctx.fillRect(0,0,s,s);
  for(let i=0;i<6500;i++){const w=rand()*2+.5;ctx.fillStyle=['#8d5e38','#e9bf86','#ac774c','#765039','#dbad7c'][i%5];ctx.fillRect(rand()*s,rand()*s,w,w*(.5+rand()));}
});
const corkMat=new THREE.MeshStandardMaterial({map:corkTexture,roughness:.94});
const corkGeo=new THREE.SphereGeometry(.215,32,20),corkMeshes=new Map();
function syncObjects(){
  blade.position.set(sim.paddle.x,0,sim.paddle.z);blade.rotation.y=sim.paddle.angle;
  for(const [id,obj] of corkMeshes)if(!sim.corks.some(b=>b.id===id)){scene.remove(obj);corkMeshes.delete(id);}
  for(const b of sim.corks){
    let o=corkMeshes.get(b.id);
    if(!o){o=new THREE.Mesh(corkGeo,corkMat);o.castShadow=true;o.receiveShadow=true;scene.add(o);corkMeshes.set(b.id,o);}
    o.position.set(b.x,b.y,b.z);o.rotation.set(b.z*.6,b.id*2.4+b.x*.4,b.x*.7);
  }
}
const visibleField=new Reconstruction(sim.x.length),skin=new Skin(visibleField);
const hasVolume=renderer.capabilities.isWebGL2;
const opticalBytes=hasVolume?new Uint8Array(visibleField.size):null;
const opticalField=hasVolume?new THREE.DataTexture3D(opticalBytes,visibleField.nx,visibleField.ny,visibleField.nz):null;
if(opticalField){opticalField.format=THREE.RedFormat;opticalField.minFilter=opticalField.magFilter=THREE.LinearFilter;opticalField.unpackAlignment=1;}
function rebuildSkin(){
  visibleField.rebuild(sim);skin.update();
  if(opticalField){
    const src=visibleField.density;
    for(let i=0;i<src.length;i++)opticalBytes[i]=Math.min(255,Math.round(255*src[i]));
    opticalField.needsUpdate=true;
  }
}
const rt=new THREE.WebGLRenderTarget(512,512,{minFilter:THREE.LinearFilter,magFilter:THREE.LinearFilter,depthBuffer:true,stencilBuffer:false});
const waterMaterial=new THREE.ShaderMaterial({
  defines:hasVolume ? {HAS_VOLUME:1} : {},
  side:THREE.DoubleSide,
  uniforms:{liquidField:{value:opticalField},fieldOrigin:{value:new THREE.Vector3(...visibleField.origin)},fieldDim:{value:new THREE.Vector3(visibleField.nx,visibleField.ny,visibleField.nz)},fieldStep:{value:visibleField.step},
    paddleXZ:{value:new THREE.Vector2()},balls:{value:Array.from({length:8},()=>new THREE.Vector4())},woodMap:{value:woodTex},corkMap:{value:corkTexture},worldToClip:{value:worldToClip},behind:{value:rt.texture},viewport:{value:new THREE.Vector2(1,1)}},
  vertexShader:`varying vec3 vWorld;varying vec3 vNormal;
  void main(){vec4 p=modelMatrix*vec4(position,1.0);vWorld=p.xyz;vNormal=normalize(mat3(modelMatrix)*normal);gl_Position=projectionMatrix*viewMatrix*p;}`,
  fragmentShader:`
  #ifdef HAS_VOLUME
  precision highp sampler3D;
  uniform sampler3D liquidField;uniform vec3 fieldOrigin,fieldDim;uniform float fieldStep;
  float densityAt(vec3 p){return texture(liquidField,((p-fieldOrigin)/fieldStep+.5)/fieldDim).r;}
  #endif
  uniform vec2 paddleXZ;uniform vec4 balls[8];uniform sampler2D woodMap,corkMap;
  void props(vec3 o,vec3 d,inout float distance,inout vec3 color){
    for(int i=0;i<8;i++){
      if(balls[i].w<=0.)continue;vec3 v=o-balls[i].xyz;float b=dot(v,d),disc=b*b-dot(v,v)+balls[i].w*balls[i].w;
      if(disc<=0.)continue;float t=-b-sqrt(disc);
      if(t<0. || t>=distance)continue;distance=t;
      vec3 n=normalize(v+t*d);vec2 st=vec2(.5+atan(n.z,n.x)/6.283185,.5+asin(n.y)/3.14159);
      color=pow(texture2D(corkMap,st).rgb,vec3(2.2))*(.73+.42*max(0.,dot(n,normalize(vec3(-3.,7.,3.)))));
    }
    vec3 v=o-vec3(paddleXZ.x,.51,paddleXZ.y);
    mat2 rot=mat2(.887,-.462,.462,.887);v.xz=rot*v.xz;vec3 l=d;l.xz=rot*l.xz;
    vec3 inv=sign(l)/max(abs(l),vec3(.0001)),b=vec3(.073,.41,.447);
    vec3 a=(-b-v)*inv,c=(b-v)*inv,lo=min(a,c),hi=max(a,c);
    float t=max(lo.x,max(lo.y,lo.z)),exitT=min(hi.x,min(hi.y,hi.z));
    if(t>0. && t<exitT && t<distance){
      distance=t;vec3 hit=v+t*l;
      color=pow(texture2D(woodMap,vec2(hit.z+.5,hit.y+.5)).rgb,vec3(2.2))*.87;
    }
  }
  uniform mat4 worldToClip;uniform sampler2D behind;uniform vec2 viewport;varying vec3 vWorld;varying vec3 vNormal;
  void main(){
    vec3 N=normalize(vNormal),V=normalize(cameraPosition-vWorld);
    if(dot(V,N)<0.)N=-N;
    vec3 R=reflect(-V,N);float nv=max(dot(N,V),0.);
    vec2 uv=gl_FragCoord.xy/viewport;
    vec3 ray=refract(-V,N,.751),outRay=ray;
    float path=max(.015,clamp(vWorld.y/max(.16,-ray.y),0.,2.8));
    #ifdef HAS_VOLUME
    float prev=.39;
    for(int i=1;i<=45;i++){
      float t=float(i)*.068,q=densityAt(vWorld+ray*t);
      if(q<.39){
        path=t-.068+.068*clamp((prev-.39)/max(.00001,prev-q),0.,1.);
        vec3 e=vWorld+ray*path;float s=fieldStep;
        vec3 n=vec3(densityAt(e-vec3(s,0,0))-densityAt(e+vec3(s,0,0)),densityAt(e-vec3(0,s,0))-densityAt(e+vec3(0,s,0)),densityAt(e-vec3(0,0,s))-densityAt(e+vec3(0,0,s)));
        if(dot(n,n)>.00001 && e.y>.055){
          vec3 transmitted=refract(ray,-normalize(n),1.333);
          if(dot(transmitted,transmitted)>.01)outRay=transmitted;
        }
        break;
      }
      prev=q;
    }
    #endif
    vec3 exitP=vWorld+ray*path;
    float air=clamp(exitP.y/max(.10,-outRay.y),0.,4.);
    vec3 hit=exitP+outRay*air;
    vec4 clip=worldToClip*vec4(hit,1.);
    vec2 sampleUV=clamp(.5+.5*clip.xy/max(.1,clip.w),vec2(.002),vec2(.998));
    vec3 backdrop=texture2D(behind,sampleUV).rgb;
    props(exitP,outRay,air,backdrop);
    float objectDistance=path+.09;
    props(vWorld,ray,objectDistance,backdrop);
    path=min(path,objectDistance);
    vec3 trans=exp(-vec3(1.03,.24,.15)*max(.015,path));
    vec3 body=mix(vec3(.013,.21,.23),backdrop,trans);
    float fres=.022+.86*pow(1.-nv,4.5);
    vec3 sky=mix(vec3(.11,.26,.29),vec3(.69,.85,.83),smoothstep(-.05,.9,R.y));
    float key=pow(max(0.,dot(R,normalize(vec3(-.55,.8,.24)))),33.);
    float strip=exp(-pow((R.x+.38*R.y+.18)*12.,2.))*smoothstep(-.15,.65,R.y)*smoothstep(-.75,.1,R.z);
    float rim=pow(max(0.,dot(R,normalize(vec3(.7,.51,-.37)))),58.);
    vec3 col=mix(body,sky,fres)+vec3(.87,.98,.94)*(.24*key+.16*strip+.32*rim);
    gl_FragColor=vec4(col,1.);
    #include <encodings_fragment>
  }`
});
const water=new THREE.Mesh(skin.geometry,waterMaterial);water.renderOrder=1;scene.add(water);
function resize(){
  const {width,height}=host.getBoundingClientRect();
  renderer.setSize(width,height,false);camera.aspect=width/height;camera.updateProjectionMatrix();cameraPose();
  renderer.getDrawingBufferSize(waterMaterial.uniforms.viewport.value);
  rt.setSize(Math.max(1,Math.round(width)),Math.max(1,Math.round(height)));
}
new ResizeObserver(resize).observe(host);
function render(){
  syncObjects();renderer.shadowMap.needsUpdate=true;
  const uniforms=waterMaterial.uniforms;
  uniforms.paddleXZ.value.set(sim.paddle.x,sim.paddle.z);
  uniforms.balls.value.forEach((v,i)=>{const b=sim.corks[i];if(b)v.set(b.x,b.y,b.z,b.r);else v.set(0,0,0,0);});
  water.visible=false;glassPanels.forEach(m=>m.visible=false);
  // The refraction background retains prop shadows. Submerged portions
  // of the paddle and corks are resolved along the bent light ray.
  for(const m of [wood,corkMat]){m.colorWrite=false;m.depthWrite=false;}
  renderer.setRenderTarget(rt);renderer.render(scene,camera);
  for(const m of [wood,corkMat]){m.colorWrite=true;m.depthWrite=true;}
  renderer.setRenderTarget(null);water.visible=true;glassPanels.forEach(m=>m.visible=true);
  renderer.render(scene,camera);
}
function setPaused(value){
  paused=value;accumulator=0;$('status').textContent=value?'Paused':'Live';
  document.querySelector('.live').classList.toggle('stopped',value);
  $('pause').innerHTML='<span class="pause-icon'+(value?' play':'')+'"></span>';
  $('pause').setAttribute('aria-label',value?'Resume':'Pause');
}
function setMode(m){
  mode=m;$('paddleMode').setAttribute('aria-pressed',String(m==='paddle'));$('orbitMode').setAttribute('aria-pressed',String(m==='orbit'));
  $('hint').textContent=m==='paddle'?'Drag in the basin to paddle':'Drag to rotate the view';
}
function pour(){const ok=sim.pour();if(ok)setPaused(false);feedback(ok?'Pouring water':'Basin is full · reset to pour again');}
function cork(){sim.dropCork();setPaused(false);feedback('Cork released');}
function setMaterial(){
  const s=Number($('cohesion').value),g=Number($('gravity').value);
  sim.sigma=.24*(s/100)**2.3;sim.gravity=9.81*g/100;
  $('cohesionValue').textContent=s+'%';$('gravityValue').textContent=(g/100).toFixed(2)+' g';
  $('cohesion').style.setProperty('--fill',s+'%');$('gravity').style.setProperty('--fill',g/1.5+'%');
}
function home(){yaw=.40;pitch=.54;zoom=1;cameraPose();}
function reset(newShape=false){
  const shape=$('shape').value;
  if(newShape) $('gravity').value=shape==='drop'?0:100;
  sim.reset(shape);setMaterial();setPaused(false);home();setMode('paddle');rebuildSkin();dirty=true;
  feedback(shape==='drop'?'Stretched drop released':'Basin reset');
}
$('shape').onchange=()=>reset(true);
$('pour').onclick=pour;$('cork').onclick=cork;$('reset').onclick=()=>reset();$('home').onclick=home;$('pause').onclick=()=>setPaused(!paused);
$('cohesion').oninput=setMaterial;$('gravity').oninput=setMaterial;$('paddleMode').onclick=()=>setMode('paddle');$('orbitMode').onclick=()=>setMode('orbit');
const ray=new THREE.Raycaster(),plane=new THREE.Plane(new THREE.Vector3(0,1,0),-.44),point=new THREE.Vector3();
function steer(e){
  const r=host.getBoundingClientRect();ray.setFromCamera({x:2*(e.clientX-r.left)/r.width-1,y:1-2*(e.clientY-r.top)/r.height},camera);
  if(ray.ray.intersectPlane(plane,point)){
    sim.paddle.tx=Math.max(-basin.x+.38,Math.min(basin.x-.38,point.x));sim.paddle.tz=Math.max(-basin.z+.51,Math.min(basin.z-.51,point.z));
  }
}
host.onpointerdown=e=>{
  if(drag || (e.button!==0 && e.button!==2))return;
  host.focus({preventScroll:true});host.setPointerCapture(e.pointerId);
  drag={id:e.pointerId,x:e.clientX,y:e.clientY,mode:e.button===2?'orbit':mode};
  if(drag.mode==='paddle'){setPaused(false);steer(e);}e.preventDefault();
};
host.onpointermove=e=>{
  if(!drag || e.pointerId!==drag.id)return;
  if(drag.mode==='paddle')steer(e);
  else{yaw-=(e.clientX-drag.x)*.008;pitch=Math.max(.15,Math.min(1.33,pitch+(e.clientY-drag.y)*.007));cameraPose();}
  drag.x=e.clientX;drag.y=e.clientY;
};
host.onpointerup=host.onpointercancel=host.onlostpointercapture=e=>{if(drag?.id===e.pointerId)drag=null;};
host.oncontextmenu=e=>e.preventDefault();
host.addEventListener('wheel',e=>{e.preventDefault();zoom=Math.max(.74,Math.min(1.6,zoom*Math.exp(e.deltaY*.001)));cameraPose();},{passive:false});
window.addEventListener('keydown',e=>{
  if(e.altKey||e.ctrlKey||e.metaKey||e.repeat||/INPUT|SELECT/.test(e.target.tagName)||(e.code==='Space'&&e.target.tagName==='BUTTON'))return;
  if(e.code==='Space'){e.preventDefault();setPaused(!paused);}
  if(e.key.toLowerCase()==='w')pour();
  if(e.key.toLowerCase()==='c')cork();
});
function frame(t){
  const dt=previous?Math.min((t-previous)/1000,.05):0;previous=t;
  if(!paused){
    accumulator+=dt;
    let n=0;while(accumulator>=1/60 && n<3){sim.step(1/60);accumulator-=1/60;n++;}
    if(n){rebuildSkin();dirty=true;}
  }
  if(dirty){render();dirty=false;}requestAnimationFrame(frame);
}
resize();setMaterial();for(let i=0;i<26;i++)sim.step(1/60);rebuildSkin();requestAnimationFrame(frame);
