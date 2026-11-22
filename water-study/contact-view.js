import { aperture, sheet } from './contact-law.js';

const T = window.THREE;
const sceneScale = 30;
const radius = aperture * sceneScale;
const rings = 80;
const arcs = 56;

// A polar drawing of each cropped surface. These vertices are only used by the renderer.
function specimen(side, material, cut) {
  const vertices = [], normals = [], weights = [], index = [], refs = [];
  const angles = cut ? Math.PI : 2*Math.PI;
  function surface(rows, columns, kind, point) {
    const start = refs.length;
    for (let i=0; i<=rows; ++i) for (let j=0; j<=columns; ++j) {
      const [ring, angle, depth] = point(i,j);
      const cy = Math.cos(angle), sz = -Math.sin(angle);
      vertices.push(0, radius * ring/rings * cy, radius * ring/rings * sz);
      normals.push(0,0,0); weights.push(0);
      refs.push({ring,cy,sz,depth,kind});
    }
    for (let i=0; i<rows; ++i) for (let j=0; j<columns; ++j) {
      const a = start+i*(columns+1)+j, b=a+columns+1;
      index.push(a,b,a+1,a+1,b,b+1);
    }
  }
  surface(rings,arcs,'face',(i,j)=>[i,angles*j/arcs,0]);
  surface(1,arcs,'back',(i,j)=>[rings*i,angles*j/arcs,1]);
  surface(1,arcs,'outer',(i,j)=>[rings,angles*j/arcs,i]);
  if (cut) for (const angle of [0,Math.PI]) {
    surface(rings,4,'section',(i,j)=>[i,angle,[0,0.021,0.07,0.28,1][j]]);
  }
  const geometry=new T.BufferGeometry();
  const position=new T.Float32BufferAttribute(vertices,3), normal=new T.Float32BufferAttribute(normals,3);
  const heat=new T.Float32BufferAttribute(weights,1);
  geometry.setAttribute('position',position);geometry.setAttribute('normal',normal);geometry.setAttribute('heat',heat);
  geometry.setIndex(index);
  const mesh=new T.Mesh(geometry,material);
  mesh.frustumCulled=false;
  function update(profile,slope,pressure,back) {
    for (let i=0; i<refs.length; ++i) {
      const {ring,cy,sz,depth,kind}=refs[i], edge=profile[ring];
      position.array[3*i]=side*(edge+(back-edge)*depth)*sceneScale;
      const derivative=slope[ring], norm=1/Math.hypot(1,derivative);
      if (kind==='face') normal.setXYZ(i,-side*norm,cy*derivative*norm,sz*derivative*norm);
      else if (kind==='back') normal.setXYZ(i,side,0,0);
      else if (kind==='outer') normal.setXYZ(i,0,cy,sz);
      else normal.setXYZ(i,0,0,1);
      heat.array[i]=pressure[ring]*Math.max(0,1-depth/0.07);
    }
    position.needsUpdate=normal.needsUpdate=heat.needsUpdate=true;
  }
  return {mesh, update};
}

const vertexShader = `
attribute float heat;
varying vec3 loc;
varying vec3 nrm;
varying float load;
void main() {
  loc=(modelMatrix*vec4(position,1.)).xyz;
  nrm=mat3(modelMatrix)*normal;
  load=heat;
  gl_Position=projectionMatrix*viewMatrix*vec4(loc,1.);
}`;
const fragmentShader = `
varying vec3 loc;
varying vec3 nrm;
varying float load;
uniform float sheetDepth;
uniform float faceOffset;
uniform float shearTravel;
void main() {
  vec3 n=normalize(nrm), eye=normalize(cameraPosition-loc);
  if(dot(n,eye)<0.) n=-n;
  vec3 reflectDir=reflect(-eye,n);
  float fres=pow(1.-max(0.,dot(n,eye)),3.);
  vec3 through=refract(-eye,n,0.75);
  float optical=clamp(.53+.20*loc.y+.18*through.y,.08,.96);
  vec3 col=mix(vec3(.028,.235,.285),vec3(.27,.72,.72),optical);
  col+=vec3(.09,.14,.105)*smoothstep(.12,.92,through.z+through.y*.4);
  float strip=exp(-19.*abs(reflectDir.y-.46+.12*reflectDir.x));
  float top=pow(max(0.,dot(reflectDir,normalize(vec3(-.42,.85,.28)))),16.);
  if(through.y<-.065) {
    float dist=(loc.y+1.62)/(-through.y);
    vec2 bench=loc.xz+dist*through.xz;
    vec2 grid=abs(fract(bench/.40+.5)-.5);
    float line=1.-smoothstep(.005,.046,min(grid.x,grid.y));
    float attenuation=.34*exp(-.14*dist)*(1.-fres);
    col=mix(col,mix(vec3(.49,.66,.63),vec3(.16,.36,.37),line),attenuation);
  }
  if(sheetDepth>0.) {
    float q=clamp((abs(loc.x)-faceOffset)/sheetDepth,0.,1.);
    float y0=loc.y-sign(loc.x)*shearTravel*sin(6.2831853*q);
    float phase=3.15*y0+.40*sin(3.5*q+.55*loc.z)+.32*sin(7.*q-.7*loc.z);
    float line=sin(phase),edge=sin(phase-.17);
    float ribbon=exp(-4.8*line*line);
    col=mix(col,vec3(.11,.55,.59),ribbon*.22);
    col+=vec3(.13,.21,.16)*exp(-36.*edge*edge)*.6;
  }
  col+=vec3(.48,.72,.69)*strip*.64+vec3(.79,.83,.72)*top;
  col=mix(col,vec3(.67,.89,.86),.58*fres);
  col=mix(col,vec3(.98,.63,.29),clamp(load,0.,.90));
  gl_FragColor=vec4(col,1.);
}`;

export function makeView(host) {
  const scene=new T.Scene();
  scene.background=new T.Color(0x20373e);
  scene.fog=new T.FogExp2(0x20373e,0.039);
  const renderer=new T.WebGLRenderer({antialias:true,powerPreference:'low-power'});
  renderer.setPixelRatio(Math.min(window.devicePixelRatio,1.6));
  host.append(renderer.domElement);
  const camera=new T.PerspectiveCamera(32,1,0.1,100);
  let yaw,pitch,zoom,drag,cut=true,dirty=true;
  function home() { yaw=0.33;pitch=.28;zoom=1;dirty=true; }
  home();
  const steel=new T.MeshStandardMaterial({color:0x769490,roughness:.36,metalness:.48});
  const base=new T.MeshStandardMaterial({color:0x334f55,roughness:.67,metalness:.22});
  function box(w,h,d,x,y,z,mat) {
    const o=new T.Mesh(new T.BoxGeometry(w,h,d),mat);o.position.set(x,y,z);scene.add(o);return o;
  }
  scene.add(new T.HemisphereLight(0xe5fff7,0x64716b,1.32));
  const lamp=new T.DirectionalLight(0xffeed1,1.6);lamp.position.set(-3,7,5);scene.add(lamp);
  box(140,.3,140,0,-2.05,0,new T.MeshStandardMaterial({color:0x34484e,roughness:1}));
  box(10.8,.20,3.72,0,-1.77,0,base);
  box(10.6,.045,3.57,0,-1.65,0,steel);
  const grid=new T.GridHelper(10.5,42,0x819f9d,0x72908e);
  grid.scale.z=0.335;grid.position.y=-1.62;scene.add(grid);
  const ticks=[];
  for(let i=-24;i<=24;i++) {
    const x=i*.20;ticks.push(x,-1.65,1.796,x,-1.65-(i%5===0?.13:.055),1.796);
  }
  const tickGeo=new T.BufferGeometry();tickGeo.setAttribute('position',new T.Float32BufferAttribute(ticks,3));
  scene.add(new T.LineSegments(tickGeo,new T.LineBasicMaterial({color:0xccdbcd})));
  const fluid=new T.ShaderMaterial({vertexShader,fragmentShader,side:T.DoubleSide,
    uniforms:{sheetDepth:{value:0},faceOffset:{value:0},shearTravel:{value:0}}});
  let bodies=[];
  function rebuild() {
    for(const b of bodies){scene.remove(b.mesh);b.mesh.geometry.dispose();}
    bodies=[specimen(-1,fluid,cut),specimen(1,fluid,cut)];
    for(const b of bodies) scene.add(b.mesh);
  }
  rebuild();
  // The fixtures show the actual position of the spring anchors.
  const fixtures=[-1,1].map(side=>{
    const group=new T.Group();scene.add(group);
    const points=[];
    for(let i=0;i<=200;++i) {
      const a=i/200*Math.PI*12;points.push(new T.Vector3(i/200,.10*Math.cos(a),.10*Math.sin(a)));
    }
    const coil=new T.Mesh(new T.TubeGeometry(new T.CatmullRomCurve3(points),132,.021,6,false),steel);
    group.add(coil);
    const anchor=box(.10,.65,.72,0,0,0,base);group.add(anchor);
    const pad=box(.05,.50,.68,0,0,0,steel);group.add(pad);
    return {side,group,coil,anchor,pad};
  });
  const profile=new Float64Array(rings+1),slope=new Float64Array(rings+1),heat=new Float64Array(rings+1);
  function field(frame,geometryChanged=true) {
    fluid.uniforms.sheetDepth.value=frame.target!==undefined?sheet.depth*sceneScale:0;
    fluid.uniforms.faceOffset.value=frame.gap(0)*sceneScale/2;
    fluid.uniforms.shearTravel.value=(frame.shearTravel||0)*sceneScale;
    if(!geometryChanged){dirty=true;return;}
    for(let i=0;i<=rings;i++){
      const r=aperture*i/rings;
      profile[i]=frame.gap(r)/2;
      const p=frame.pressure(r);
      heat[i]=p/(p+frame.pressureScale);
    }
    for(let i=0;i<=rings;i++){
      const lo=Math.max(0,i-1),hi=Math.min(rings,i+1);
      slope[i]=(profile[hi]-profile[lo])*rings/((hi-lo)*aperture);
    }
    for(const b of bodies)b.update(profile,slope,heat,frame.back);
    for(const {side,group,coil,anchor,pad} of fixtures) {
      group.visible=frame.target!==undefined;
      if(!group.visible)continue;
      const end=(sheet.depth+frame.target/2)*sceneScale+1.02;
      const start=frame.back*sceneScale;
      anchor.position.x=side*end;pad.position.x=side*start;
      coil.position.x=side*start;coil.scale.x=side*(end-start);
    }
    dirty=true;
  }
  function draw() {
    if(!dirty)return;
    dirty=false;
    const d=Math.max(8.0,15/camera.aspect)*zoom;
    camera.position.set(d*Math.cos(pitch)*Math.sin(yaw),d*Math.sin(pitch)+.02,d*Math.cos(pitch)*Math.cos(yaw));
    camera.lookAt(0,-.12,0);renderer.render(scene,camera);
  }
  function resize() {
    const {width,height}=host.getBoundingClientRect();
    renderer.setSize(width,height,false);camera.aspect=width/Math.max(1,height);camera.updateProjectionMatrix();dirty=true;draw();
  }
  new ResizeObserver(resize).observe(host);
  host.addEventListener('pointerdown',e=>{if(!e.isPrimary)return;drag=[e.clientX,e.clientY];host.setPointerCapture(e.pointerId);});
  host.addEventListener('pointermove',e=>{if(!drag)return;yaw-=(e.clientX-drag[0])*.008;pitch=Math.max(-.32,Math.min(1.25,pitch+(e.clientY-drag[1])*.008));drag=[e.clientX,e.clientY];dirty=true;draw();});
  const stop=()=>{drag=null;};host.addEventListener('pointerup',stop);host.addEventListener('lostpointercapture',stop);
  host.addEventListener('contextmenu',e=>e.preventDefault());
  host.addEventListener('wheel',e=>{e.preventDefault();zoom=Math.max(.65,Math.min(2,zoom*Math.exp(e.deltaY*.001)));dirty=true;draw();},{passive:false});
  resize();
  return {field,draw,home,setCut(value){cut=value;rebuild();dirty=true;}};
}
