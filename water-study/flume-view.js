import { passages, depth, fall, flightTime, pourVolume, pistonLimit, cork, crest, spillPort, spillTime, spillDrop, supplyFlight, spillFlight } from './flume-law.js';
const T=window.THREE, W=.34, left=-.48,right=.48;
const nozzle=supplyFlight.at(0),jar={x:-.565,z:-.07,r:.052,y:.015};
const waterVert=`
varying vec3 pos;varying vec3 norm;varying vec3 eye;varying float drift;
attribute float motion;
void main(){
 pos=position;norm=normal;drift=motion;
 vec3 world=(modelMatrix*vec4(position,1.)).xyz;
 eye=(vec4(cameraPosition-world,0.)*modelMatrix).xyz;
 gl_Position=projectionMatrix*viewMatrix*vec4(world,1.);
}`;
const waterFrag=`
varying vec3 pos;varying vec3 norm;varying vec3 eye;varying float drift;
uniform sampler2D tile;
void main(){
 vec3 n=normalize(norm),v=normalize(eye);
 if(dot(n,v)<0.)n=-n;
 vec3 ray=refract(-v,n,.7502);
 float floorY=pos.z>.205?-.116:0.;
 float path=clamp(-(pos.y-floorY)/min(ray.y,-.035),0.,.58);
 vec2 hit=pos.xz+ray.xz*path;
 vec3 floorCol=texture2D(tile,hit/.12).rgb;
 float bank=1.-smoothstep(.0001,.012,max(abs(hit.x)-.24,abs(hit.y)-.035));
 floorCol=mix(floorCol,vec3(.22,.26,.235),bank*.78);
 vec3 absorb=exp(-vec3(6.5,2.5,1.6)*path);
 vec3 col=floorCol*absorb+vec3(.016,.34,.37)*(1.-absorb);
 vec3 refl=reflect(-v,n);
 float sky=clamp(.35+.65*refl.y,0.,1.);
 vec3 env=mix(vec3(.085,.16,.17),vec3(.66,.85,.86),sky);
 float window=exp(-9.*abs(refl.z-.45*refl.x+.33))*smoothstep(-.16,.45,refl.y);
 env+=vec3(.39,.42,.39)*window;
 float fres=.021+.979*pow(1.-max(0.,dot(n,v)),5.);
 col=mix(col,env,fres);
 float windowLine=refl.y+.25*refl.x;
 float mullion=.45+.55*smoothstep(.015,.065,abs(fract(2.3*refl.x+.4)-.5));
 float glint=exp(-48.*abs(windowLine-.54))+.38*exp(-64.*abs(windowLine-.61));
 col+=vec3(.38,.41,.405)*glint*mullion*smoothstep(.12,.5,refl.y);
 // Highlights respond to the actual surface slope.
 col+=vec3(.12,.17,.15)*min(.8,abs(n.x)*1.4)*smoothstep(.25,.85,n.y);
 gl_FragColor=vec4(col,1.);
}`;

function tileTexture(){
 const c=document.createElement('canvas');c.width=c.height=256;const ctx=c.getContext('2d');
 ctx.fillStyle='#a1c2b6';ctx.fillRect(0,0,256,256);
 let seed=17;const rnd=()=>((seed=1664525*seed+1013904223>>>0)/4294967296);
 for(let r=0;r<2;r++)for(let s=0;s<2;s++){ctx.fillStyle=['#acc8be','#b5d0c3','#afcabe','#a9c5ba'][r*2+s];ctx.fillRect(r*128+1,s*128+1,126,126);}
 for(let i=0;i<4500;i++){ctx.fillStyle=rnd()>.5?'#f1f3d51a':'#37554a16';ctx.fillRect(rnd()*256,rnd()*256,1.4,1.3);}
 ctx.lineWidth=3;ctx.strokeStyle='#657f76';for(const i of [0,128,256]){ctx.beginPath();ctx.moveTo(i,0);ctx.lineTo(i,256);ctx.moveTo(0,i);ctx.lineTo(256,i);ctx.stroke();}
 const tex=new T.CanvasTexture(c);tex.wrapS=tex.wrapT=T.RepeatWrapping;return tex;
}
const mat=(color,roughness=.55,metalness=0)=>new T.MeshStandardMaterial({color,roughness,metalness});
function glass(opacity){return new T.MeshPhongMaterial({color:0x94c7c3,specular:0xf6fff3,shininess:110,transparent:true,depthWrite:false,opacity,side:T.DoubleSide});}

class LiquidSkin{
 constructor(material,parent){
  this.mesh=new T.Mesh(new T.BufferGeometry(),material);this.mesh.frustumCulled=false;parent.add(this.mesh);this.size=0;
 }
 allocate(n){
  if(n<=this.size)return;
  this.mesh.geometry.dispose();this.size=2**Math.ceil(Math.log2(n));
  const g=this.mesh.geometry=new T.BufferGeometry();
  for(const [name,k] of [['position',3],['normal',3],['motion',1]]){
    const attr=new T.BufferAttribute(new Float32Array(this.size*k),k);attr.setUsage(T.DynamicDrawUsage);g.setAttribute(name,attr);
  }
 }
 update(sim){
  const faces=[];
  function quad(a,b,c,d,n,motion,far=n){faces.push([a,b,c,d,n,motion,far]);}
  const piston=sim.piston.at(sim.time).sum;
  for(let e=0;e<passages.length;e++){
    const reach=passages[e],points=sim.profile(e,128), z0=reach.z-reach.width/2,z1=reach.z+reach.width/2;
    const stretch=e===4?1+piston/reach.length:1,floor=reach.floor||0;
    for(let i=1;i<points.length;i++){
      const s0=points[i-1],s1=points[i],mid=(s0+s1)/2,span=(s1-s0)/2;
      const f=sim.sample(e,mid);
      const sections=points.sampled?1:Math.min(12,Math.max(1,Math.ceil((s1-s0)*Math.sqrt(Math.abs(f.curvature)/.0009))));
      const surface=x=>floor+depth+(f.height-depth+x*(f.slope+x*f.curvature/2))/stretch;
      const up=x=>[-(f.slope+x*f.curvature)/(stretch*stretch),1,0];
      for(let part=0;part<sections;part++){
        const u=-span+2*span*part/sections,v=-span+2*span*(part+1)/sections;
        const first=points.sampled?sim.sample(e,s0):null,last=points.sampled?sim.sample(e,s1):null;
        const y0=first?floor+depth+(first.height-depth)/stretch:surface(u),y1=last?floor+depth+(last.height-depth)/stretch:surface(v);
        const x0=reach.x+(mid+u)*stretch,x1=reach.x+(mid+v)*stretch;
        const a=[x0,y0,z0],b=[x0,y0,z1],c=[x1,y1,z1],d=[x1,y1,z0];
        quad(a,b,c,d,first?[-first.slope/(stretch*stretch),1,0]:up(u),f.velocity,last?[-last.slope/(stretch*stretch),1,0]:up(v));
        quad(b,[x0,floor,z1],[x1,floor,z1],c,[0,0,1],0);
        quad(d,[x1,floor,z0],[x0,floor,z0],a,[0,0,-1],0);
        if(i===1 && !part)quad(a,[x0,floor,z0],[x0,floor,z1],b,[-1,0,0],0);
        if(i===points.length-1 && part===sections-1)quad(c,[x1,floor,z1],[x1,floor,z0],d,[1,0,0],0);
      }
    }
  }
  this.allocate(faces.length*6);
  const g=this.mesh.geometry,p=g.attributes.position,n=g.attributes.normal,m=g.attributes.motion;let i=0;
  for(const [a,b,c,d,normal,v,far] of faces)for(const vertex of [a,b,c,a,c,d]){
    p.setXYZ(i,...vertex);n.setXYZ(i,...(vertex===c||vertex===d?far:normal));m.setX(i,v);i++;
  }
  p.needsUpdate=n.needsUpdate=m.needsUpdate=true;g.setDrawRange(0,i);
 }
}

export function createFlumeView(host,interact){
 const renderer=new T.WebGLRenderer({antialias:true,powerPreference:'low-power'});
 renderer.setPixelRatio(Math.min(window.devicePixelRatio,1.6));host.append(renderer.domElement);
 const scene=new T.Scene(),table=new T.Group();scene.add(table);
 scene.background=new T.Color(0x30494c);scene.fog=new T.FogExp2(0x30494c,.27);
 const camera=new T.PerspectiveCamera(34,1,.015,14);
 const target=new T.Vector3(-.034,.026,.060);
 let yaw,pitch,zoom,drag;
 function home(){yaw=.20;pitch=.62;zoom=1;}
 home();
 function pose(){const d=Math.max(.94,2.48/camera.aspect)*zoom;camera.position.set(target.x+d*Math.cos(pitch)*Math.sin(yaw),target.y+d*Math.sin(pitch),target.z+d*Math.cos(pitch)*Math.cos(yaw));camera.lookAt(target);camera.updateMatrixWorld();}
 const hemi=new T.HemisphereLight(0xf0fcff,0xa6a591,1.10);scene.add(hemi);
 const sun=new T.DirectionalLight(0xffefcd,1.37);sun.position.set(-2,3,1.4);scene.add(sun);
 function box(w,h,d,x,y,z,material,parent=table){
   const o=new T.Mesh(new T.BoxGeometry(w,h,d),material);o.position.set(x,y,z);parent.add(o);return o;
 }
 function cylinder(top,bottom,h,x,y,z,material,parent=table){
   const o=new T.Mesh(new T.CylinderGeometry(top,bottom,h,56),material);o.position.set(x,y,z);parent.add(o);return o;
 }
 const frame=mat(0x355253,.45,.25),brass=mat(0xbe9554,.33,.62), slate=mat(0x525d56,.85), silver=mat(0xa7bbb0,.32,.55);
 const oak=mat(0xb16b40,.58),edgeMat=new T.LineBasicMaterial({color:0xb5d9d4,transparent:true,opacity:.63});
 const pick=[];
 function tag(o,name){o.userData.tool=name;pick.push(o);return o;}
 box(12,.04,12,0,-.183,0,mat(0x495b5c,.95),scene);
 for(const x of [-.45,.44])for(const z of [-.14,.14])box(.065,.10,.067,x,-.085,z,frame,scene);
 box(1.21,.031,.407,-.041,-.024,0,frame);
 box(1.20,.007,.401,-.041,-.006,0,silver);
 const tex=tileTexture();const tile=tex.clone();tile.needsUpdate=true;tile.repeat.set(.997/.12,.34/.12);
 box(.997,.003,.340,.014,-.0015,0,new T.MeshStandardMaterial({map:tile,roughness:.52}));
 function outlines(mesh){
   const l=new T.LineSegments(new T.EdgesGeometry(mesh.geometry),edgeMat);
   l.position.copy(mesh.position);table.add(l);l.renderOrder=4;return l;
 }
 const wall=glass(.105);
 outlines(box(1.015,.137,.004,.02,.067,-.173,wall));
 // The front rail has a real lip leading to the lower receiving tray.
 const mouthLeft=spillPort.x-spillPort.width/2,mouthRight=spillPort.x+spillPort.width/2;
 for(const [a,b] of [[-.4875,mouthLeft],[mouthRight,.5275]])outlines(box(b-a,.137,.004,(a+b)/2,.067,.173,wall));
 outlines(box(spillPort.width,crest,.004,spillPort.x,crest/2,.173,wall));
 for(const x of [left-.002,right+pistonLimit+.008])outlines(box(.004,.136,.346,x,.067,0,wall));
 const lower=passages[5], cx=lower.x+lower.length/2;
 box(lower.length+.023,.017,lower.width+.019,cx,lower.floor-.010,lower.z,frame);
 const lowerTile=tex.clone();lowerTile.needsUpdate=true;lowerTile.repeat.set(lower.length/.12,lower.width/.12);
 box(lower.length,.003,lower.width,cx,lower.floor-.0015,lower.z,new T.MeshStandardMaterial({map:lowerTile,roughness:.52}));
 for(const sign of [-1,1]){
   outlines(box(lower.length+.005,.114,.003,cx,lower.floor+.057,lower.z+sign*(lower.width/2+.0015),wall));
   outlines(box(.003,.114,lower.width, cx+sign*(lower.length/2+.0015),lower.floor+.057,lower.z,wall));
 }
 box(spillPort.width,.004,.019,spillPort.x,crest-.002,.180,brass);
 for(const sign of [-1,1])box(.002,.012,.021,spillPort.x+sign*.024,crest+.003,.18,brass);
 const dropEnd=spillPort.z+spillPort.velocity*spillTime;
 // The catcher fixes the arrival height. Water then enters the lower flume.
 const receiver=new T.Mesh(new T.CylinderGeometry(.034,.017,.031,48,1,true),brass.clone());
 receiver.material.side=T.DoubleSide;receiver.position.set(spillPort.x,crest-spillDrop-.0155,dropEnd);
 table.add(receiver);cylinder(.014,.014,.041,spillPort.x,crest-spillDrop-.050,dropEnd,brass);
 const marks=[];
 for(let i=0;i<49;i++){const x=left+i*.02;marks.push(x,-.013,.205,x,-.013-(i%5===0?.013:.005),.205);}
 for(let i=1;i<=10;i++)marks.push(-.466,.01*i,.175,-.466+(i%5===0?.023:.010),.01*i,.175);
 const lines=new T.BufferGeometry();lines.setAttribute('position',new T.Float32BufferAttribute(marks,3));table.add(new T.LineSegments(lines,edgeMat));
 box(.480,.096,.070,0,.048,0,slate);
 box(.472,.004,.063,0,.098,0,mat(0x819284,.75));
 // A movable sluice sits across the back arm. The frame stays above the bed.
 const gate=tag(box(.009,.123,.134,0,.11,-.1025,brass),'gate');
 for(const z of [-.171,-.033])box(.012,.169,.008,0,.084,z,frame);
 tag(box(.02,.011,.164,0,.172,-.1025,frame),'gate');
 const gateHandle=tag(cylinder(.016,.016,.012,0,.19,-.1025,brass),'gate');
 const paddle=tag(box(.010,.129,.337,right,.066,0,oak),'paddle');
 const grip=tag(cylinder(.006,.008,.061,right,.155,0,oak),'paddle');
 const top=tag(cylinder(.011,.011,.023,right,.190,0,frame),'paddle');
 // The stock vessel supplies a calibrated pour into a fixed receiving lip.
 cylinder(jar.r+.006,jar.r+.005,.009,jar.x,.007,jar.z,brass);
 const jarWall=tag(cylinder(jar.r,jar.r,.237,jar.x,jar.y+.1185,jar.z,glass(.15)),'pour');jarWall.renderOrder=4;
 const reserve=tag(cylinder(jar.r-.001,jar.r-.001,1,jar.x,0,jar.z,mat(0x4d9c9d,.18,.16)),'pour');
 for(let i=0;i<5;i++){const ring=new T.Mesh(new T.TorusGeometry(jar.r,.0009,6,64,Math.PI*1.65),silver);
  ring.rotation.x=Math.PI/2;ring.position.set(jar.x,jar.y+.006+i*.05,jar.z);table.add(ring);}
 const tubePoints=[[jar.x,jar.y+.227,jar.z],[jar.x,.256,jar.z],[jar.x+.026,.267,jar.z],[nozzle.x-.022,.245,nozzle.z],[nozzle.x,.198,nozzle.z],[nozzle.x,nozzle.y,nozzle.z]].map(v=>new T.Vector3(...v));
 const pipe=tag(new T.Mesh(new T.TubeGeometry(new T.CatmullRomCurve3(tubePoints),32,.016,24,false),brass),'pour');table.add(pipe);
 const funnel=new T.Mesh(new T.CylinderGeometry(.031,.014,.021,48,1,true),new T.MeshStandardMaterial({color:0xbd9357,roughness:.39,metalness:.55,side:T.DoubleSide}));
 funnel.position.set(nozzle.x,nozzle.y-fall-.0105,nozzle.z);table.add(funnel);tag(funnel,'pour');
 cylinder(.012,.012,.072,nozzle.x,nozzle.y-fall-.054,nozzle.z,brass);
 const rind=document.createElement('canvas');rind.width=256;rind.height=128;const ink=rind.getContext('2d');
 ink.fillStyle='#c99158';ink.fillRect(0,0,256,128);
 for(let i=0;i<2600;i++){const x=(Math.sin(i*41.3)*43758.54%1+1)%1,y=(Math.sin(i*17.37+.4)*18237.2%1+1)%1;
   ink.fillStyle=i%4===0?'#8c5b36':'#ddaf78';ink.fillRect(256*x,128*y,1+i%4,1+i%2);}
 const corkMat=new T.MeshStandardMaterial({map:new T.CanvasTexture(rind),roughness:.84});
 const float=tag(cylinder(cork.radius,cork.radius,cork.height,-.24,depth,.099,corkMat),'cork');
 const water=new T.ShaderMaterial({vertexShader:waterVert,fragmentShader:waterFrag,uniforms:{tile:{value:tex}},side:T.DoubleSide});
 const skin=new LiquidSkin(water,table);
 const jetMaterial=new T.MeshPhongMaterial({color:0x77c6c7,specular:0xf9fff1,shininess:100,transparent:true,opacity:.84,side:T.DoubleSide});
 const jetRows=23,jetSides=16,jetGeometry=new T.BufferGeometry();
 const jetPosition=new T.BufferAttribute(new Float32Array((jetRows+1)*(jetSides+1)*3),3),jetIndex=[];
 for(let i=0;i<jetRows;i++)for(let j=0;j<jetSides;j++){const a=i*(jetSides+1)+j,b=a+jetSides+1;jetIndex.push(a,b,a+1,b,b+1,a+1);}
 jetGeometry.setAttribute('position',jetPosition);jetGeometry.setIndex(jetIndex);
 const jet=new T.Mesh(jetGeometry,jetMaterial);jet.frustumCulled=false;table.add(jet);
 const spillGeometry=new T.BufferGeometry(),vertices=new T.BufferAttribute(new Float32Array((jetRows+1)*4*3),3),indices=[];
 for(let i=0;i<jetRows;i++)for(let j=0;j<4;j++){const a=i*4+j,b=i*4+(j+1)%4;indices.push(a,b,a+4,b,b+4,a+4);}
 spillGeometry.setAttribute('position',vertices);spillGeometry.setIndex(indices);
 const waterfall=new T.Mesh(spillGeometry,jetMaterial);waterfall.frustumCulled=false;table.add(waterfall);
 function update(sim){
   table.rotation.z=sim.tilt;skin.update(sim);
   const x=right+sim.piston.at(sim.time).sum;paddle.position.x=grip.position.x=top.position.x=x;
   gate.position.y=.0615+sim.gate*.092;gateHandle.position.y=.195+sim.gate*.010;
   float.position.y=sim.floatState().bottom+cork.height/2;
   const supply=Math.max(0,4*pourVolume-sim.nozzle.at(sim.time).sum);
   const waterHeight=supply/(Math.PI*(jar.r-.001)**2);reserve.visible=waterHeight>1e-7;
   reserve.scale.y=waterHeight;reserve.position.y=jar.y+waterHeight/2;
   jet.visible=sim.nozzle.at(sim.time).sum-sim.inlet.at(sim.time).sum>1e-12;
   if(jet.visible){
     for(let i=0;i<=jetRows;i++){
       const age=flightTime*i/jetRows,{y,vy}=supplyFlight.at(age);
       const flux=Math.max(0,sim.nozzle.at(sim.time-age).v),r=Math.sqrt(flux/(Math.PI*Math.abs(vy)));
       for(let j=0;j<=jetSides;j++){const a=2*Math.PI*j/jetSides;jetPosition.setXYZ(i*(jetSides+1)+j,nozzle.x+r*Math.cos(a),y,nozzle.z+r*Math.sin(a));}
     }
     jetPosition.needsUpdate=true;jetGeometry.computeVertexNormals();
   }
   waterfall.visible=sim.inFlight()>1e-12;
   if(waterfall.visible){
     for(let i=0;i<=jetRows;i++){
       const age=spillTime*i/jetRows,{y,z,vy,vz}=spillFlight.at(age),v=Math.hypot(vy,vz);
       const q=Math.max(0,sim.spill.at(sim.time-age).v);
       const half=q/(2*spillPort.width*v);
       for(let j=0;j<4;j++){
         const side=j===0||j===3?-1:1,face=j<2?-1:1;
         vertices.setXYZ(4*i+j,spillPort.x+side*(q>1e-13?spillPort.width/2:0),
           y+face*half*vz/v,z-face*half*vy/v);
       }
     }
     vertices.needsUpdate=true;spillGeometry.computeVertexNormals();
   }
 }
 function draw(){pose();renderer.render(scene,camera);}
 function resize(){const w=host.clientWidth,h=host.clientHeight;renderer.setSize(w,h,false);camera.aspect=w/Math.max(1,h);camera.updateProjectionMatrix();draw();}
 new ResizeObserver(resize).observe(host);resize();
 const ray=new T.Raycaster(),plane=new T.Plane(new T.Vector3(0,1,0),-depth);
 function location(e){
   const bounds=host.getBoundingClientRect();ray.setFromCamera(new T.Vector2((e.clientX-bounds.left)/bounds.width*2-1,1-(e.clientY-bounds.top)/bounds.height*2),camera);
   const hit=ray.intersectObjects(pick).find(h=>h.object.visible);
   if(hit)return {tool:hit.object.userData.tool};
   const local=ray.ray.clone().applyMatrix4(table.matrixWorld.clone().invert());
   for(const [index,r] of passages.entries()){
     plane.constant=-depth-(r.floor||0);const p=local.intersectPlane(plane,new T.Vector3());
     if(p && p.x>=r.x && p.x<=r.x+r.length && Math.abs(p.z-r.z)<=r.width/2)return {tool:'water',e:index,s:p.x-r.x};
   }
   return {};
 }
 host.addEventListener('pointerdown',e=>{
   if(!e.isPrimary)return;host.setPointerCapture(e.pointerId);
   drag={x:e.clientX,y:e.clientY,start:e.clientX,sy:e.clientY,hit:e.button===0&&!e.altKey?location(e):{},moved:false};
 });
 host.addEventListener('pointermove',e=>{
   if(!drag)return;const dx=e.clientX-drag.x,dy=e.clientY-drag.y;
   if(Math.hypot(e.clientX-drag.start,e.clientY-drag.sy)>4)drag.moved=true;
   if(!drag.hit.tool){yaw-=dx*.006;pitch=Math.max(.16,Math.min(1.46,pitch+dy*.006));draw();}
   drag.x=e.clientX;drag.y=e.clientY;
 });
 host.addEventListener('pointerup',e=>{
   if(!drag)return;const h=drag.hit,dx=e.clientX-drag.start;
   if(h.tool==='water')interact('water',{...h,velocity:Math.abs(dx)>4?Math.sign(dx*Math.cos(yaw))*.17:.115});
   else if(h.tool&&!drag.moved)interact(h.tool);
   drag=null;
 });
 host.addEventListener('lostpointercapture',()=>{drag=null;});host.addEventListener('contextmenu',e=>e.preventDefault());
 host.addEventListener('wheel',e=>{e.preventDefault();zoom=Math.max(.64,Math.min(1.8,zoom*Math.exp(e.deltaY*.001)));draw();},{passive:false});
 return {update,draw,home(){home();draw();}};
}
