import {H,R,rim,curvature,stage} from './bowl-law.js';
import {det} from './bowl-affine.js';

const glaze=`
uniform float heading;
vec3 ceramic(vec2 p){
 float r=length(p);
 float line=1.-smoothstep(.00045,.00165,abs(fract(r/.050+.5)-.5)*.050);
 float border=smoothstep(.42,.425,r)*(1.-smoothstep(.443,.447,r));
 float fleck=.004*sin(251.*p.x+sin(67.*p.y))*sin(247.*p.y);
 vec3 color=mix(vec3(.785,.795,.69),vec3(.60,.64,.59),smoothstep(.00,.49,r));
 color=mix(color,vec3(.40,.47,.45),.52*line);
 float az=atan(p.y,p.x)-heading;
 float mark=(1.-smoothstep(.003,.012,abs(sin(az*6.))))*smoothstep(.378,.38,r)*(1.-smoothstep(.404,.406,r));
 float major=(1.-smoothstep(.003,.012,abs(sin(az))))*step(0.,cos(az))*smoothstep(.346,.348,r)*(1.-smoothstep(.42,.422,r));
 color=mix(color,vec3(.24,.32,.32),.85*max(mark,major));
 return mix(color,vec3(.255,.385,.395),.77*border)+fleck;
}
`;
const vertex=`
uniform vec2 center;uniform vec4 shape;uniform vec4 invShape;uniform float area;uniform float radius;uniform float height;uniform float k;uniform bool wet;
varying vec3 p;varying vec3 n;varying vec3 eye;
void main(){
 vec2 xz=position.xz*radius;
 if(wet)xz=center+vec2(dot(shape.xy,xz),dot(shape.zw,xz));
 float y=k*dot(xz,xz);
 vec2 grad=2.*k*xz;
 if(wet){
  y+=height/area*(1.-dot(position.xz,position.xz));
  vec2 label=position.xz*radius;
  grad-=2.*k/area*vec2(dot(invShape.xz,label),dot(invShape.yw,label));
 }
 p=vec3(xz.x,y,xz.y);n=normalize(vec3(-grad.x,1.,-grad.y));
 eye=cameraPosition-(modelMatrix*vec4(p,1.)).xyz;
 gl_Position=projectionMatrix*modelViewMatrix*vec4(p,1.);
}
`;
const bedFrag=`varying vec3 p;varying vec3 n;`+glaze+`
void main(){
 float light=.76+.25*max(0.,dot(normalize(n),normalize(vec3(-.4,1.,.7))));
 gl_FragColor=vec4(ceramic(p.xz)*light,1.);
}`;
const wetFrag=`
uniform vec2 center;uniform vec4 shape;uniform vec4 invShape;uniform float area;uniform float k;
varying vec3 p;varying vec3 n;varying vec3 eye;
`+glaze+`
void main(){
 vec3 normal=normalize(n), view=normalize(eye), ray=refract(-view,normal,1./1.333);
 float A=k*dot(ray.xz,ray.xz);
 float B=2.*k*dot(p.xz,ray.xz)-ray.y;
 float localDepth=max(0.,p.y-k*dot(p.xz,p.xz));
 float path=2.*localDepth/max(.00001,B+sqrt(max(0.,B*B+4.*A*localDepth)));
 vec2 hit=p.xz+path*ray.xz;
 vec3 trans=exp(-path*vec3(16.7,6.2,4.9));
 vec3 under=ceramic(hit)*trans+vec3(.015,.415,.445)*(1.-trans);
 vec2 offset=p.xz-center;
 vec2 uv=vec2(dot(invShape.xy,offset),dot(invShape.zw,offset));
 vec2 d=uv-vec2(.077,-.035);
 float az=atan(d.y,d.x);
 float ribbon=length(d)-(.066+.008*sin(2.*az+.9));
 float ink=exp(-ribbon*ribbon/.000017)*smoothstep(-.93,-.46,cos(az-.40));
 float trail=exp(-dot(uv-vec2(-.081,.092),uv-vec2(-.081,.092))/.00015);
 under=mix(under,vec3(.052,.314,.385),(.63*ink+.37*trail)*smoothstep(0.,.004,localDepth));
 vec3 refl=reflect(-view,normal);
 float sky=.5+.5*refl.y;
 vec3 env=mix(vec3(.10,.16,.18),vec3(.77,.87,.88),sky);
 float band=exp(-24.*abs(refl.x+.35*refl.z+.16))*smoothstep(.04,.72,refl.y);
 env+=vec3(.9,.82,.68)*band;
 float fres=.022+.978*pow(1.-max(0.,dot(normal,view)),5.);
 float window=refl.z+.38*refl.x;
 float glint=(exp(-28.*abs(window+.71))+.5*exp(-52.*abs(window+.79)))*smoothstep(.1,.7,refl.y);
 gl_FragColor=vec4(mix(under,env,fres)+vec3(.23,.25,.23)*glint,1.);
}`;

export function createBowlView(host){
 const T=window.THREE,renderer=new T.WebGLRenderer({antialias:true,powerPreference:'low-power'});
 renderer.setPixelRatio(Math.min(devicePixelRatio,1.6));host.append(renderer.domElement);
 const scene=new T.Scene(),bowl=new T.Group();scene.add(bowl);
 scene.background=new T.Color(0x354d50);scene.fog=new T.Fog(0x354d50,1.7,4.5);
 const camera=new T.PerspectiveCamera(35,1,.01,12),focus=new T.Vector3(0,.032,0);
 let yaw=0,pitch=0,zoom=1;
 function home(){yaw=.29;pitch=.66;zoom=1;}
 home();
 function pose(){
  const distance=Math.max(1.40,1.94/camera.aspect)*zoom;
  camera.position.set(distance*Math.cos(pitch)*Math.sin(yaw),focus.y+distance*Math.sin(pitch),distance*Math.cos(pitch)*Math.cos(yaw));
  camera.lookAt(focus);camera.updateMatrixWorld();
 }
 const floor=new T.Mesh(new T.PlaneGeometry(10,10),new T.MeshStandardMaterial({color:0x29393b,roughness:.91}));
 floor.rotation.x=-Math.PI/2;floor.position.y=-.042;scene.add(floor);
 const contactShadow=new T.Mesh(new T.PlaneGeometry(1.1,1.1),new T.ShaderMaterial({
  transparent:true,depthWrite:false,vertexShader:'varying vec2 p;void main(){p=position.xy;gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.);}',
  fragmentShader:'varying vec2 p;void main(){float d=length(p);gl_FragColor=vec4(.035,.067,.069,.43*(1.-smoothstep(.095,.50,d)));}'}));
 contactShadow.rotation.x=-Math.PI/2;contactShadow.position.y=-.040;bowl.add(contactShadow);
 const grid=new T.GridHelper(6,60,0x546765,0x3e5050);grid.position.y=-.041;scene.add(grid);
 scene.add(new T.HemisphereLight(0xfaf8e8,0xb4c0c4,.98));
 const sun=new T.DirectionalLight(0xffead1,1.55);sun.position.set(-1,2,1);scene.add(sun);
 const glazeMat=new T.MeshStandardMaterial({color:0x556967,metalness:.07,roughness:.26,side:T.DoubleSide});
 const top=curvature*rim*rim;
 const profile=[[.005,-.02],[.12,-.02]];
 for(let i=0;i<=28;i++){const r=.12+(rim-.12)*i/28;profile.push([r+.009,curvature*r*r-.018]);}
 profile.push([rim+.010,top-.005],[rim+.007,top+.0005],[rim+.003,top+.002],[rim,top]);
 const shell=new T.Mesh(new T.LatheGeometry(profile.map(([r,y])=>new T.Vector2(r,y)),128),glazeMat);bowl.add(shell);
 const foot=new T.Mesh(new T.CylinderGeometry(.135,.13,.019,72),glazeMat);foot.position.y=-.03;bowl.add(foot);
 const uniforms={center:{value:new T.Vector2()},shape:{value:new T.Vector4(1,0,0,1)},invShape:{value:new T.Vector4(1,0,0,1)},area:{value:1},k:{value:curvature},height:{value:H},heading:{value:0}};
 function surface(wet){
  // These triangles draw a smooth surface. All water samples and forces are independent of them.
  const geometry=new T.RingGeometry(.000001,1,144,36);geometry.rotateX(-Math.PI/2);
  const material=new T.ShaderMaterial({vertexShader:vertex,fragmentShader:wet?wetFrag:bedFrag,
    uniforms:{...uniforms,wet:{value:wet},radius:{value:wet?R:rim}},side:T.FrontSide,
    polygonOffset:wet,polygonOffsetFactor:wet?-1:0,polygonOffsetUnits:wet?-2:0});
  const m=new T.Mesh(geometry,material);m.frustumCulled=false;m.renderOrder=wet?2:1;bowl.add(m);
 }
 surface(false);surface(true);
 const ray=new T.Raycaster(),plane=new T.Plane(new T.Vector3(0,1,0),-H);
 function point(clientX,clientY,s){
  const rect=host.getBoundingClientRect();ray.setFromCamera(new T.Vector2(2*(clientX-rect.left)/rect.width-1,1-2*(clientY-rect.top)/rect.height),camera);
  // Intersect the actual water paraboloid in the moving vessel frame.
  const shift=stage(s),o=ray.ray.origin,d=ray.ray.direction,x=o.x-shift.x,z=o.z-shift.z;
  const A=s.A,area=det(A),coef=curvature/area,ax=x-s.x,az=z-s.z;
  const sx=(A[3]*ax-A[1]*az)/area,sz=(-A[2]*ax+A[0]*az)/area;
  const ux=(A[3]*d.x-A[1]*d.z)/area,uz=(-A[2]*d.x+A[0]*d.z)/area;
  const a=curvature*(d.x*d.x+d.z*d.z)-coef*(ux*ux+uz*uz);
  const b=2*(curvature*(x*d.x+z*d.z)-coef*(sx*ux+sz*uz))-d.y;
  const c=curvature*(x*x+z*z)+H/area-coef*(sx*sx+sz*sz)-o.y;
  let roots=[];
  if(Math.abs(a)<1e-12){if(Math.abs(b)>1e-12)roots=[-c/b];}
  else if(b*b>=4*a*c){const q=-.5*(b+Math.sign(b||1)*Math.sqrt(b*b-4*a*c));roots=[q/a,c/q];}
  for(const t of roots.filter(t=>t>0).sort((a,b)=>a-b)){
    const px=x+t*d.x,pz=z+t*d.z;
    if(Math.hypot(sx+t*ux,sz+t*uz)<=R)return {x:px,z:pz,wet:true};
  }
  const at=ray.ray.intersectPlane(plane,new T.Vector3());return at?{x:at.x-shift.x,z:at.z-shift.z,wet:false}:null;
 }
 function resize(){
  const w=host.clientWidth,h=host.clientHeight;
  renderer.setSize(w,h,false);camera.aspect=w/Math.max(1,h);camera.updateProjectionMatrix();pose();renderer.render(scene,camera);
 }
 new ResizeObserver(resize).observe(host);resize();
 return {home,point,orbit(dx,dy){yaw-=dx*.006;pitch=Math.max(.33,Math.min(1.52,pitch+dy*.006));},
  zoom(by){zoom=Math.max(.68,Math.min(1.65,zoom*Math.exp(by*.001)));},
  draw(s){const move=stage(s);bowl.position.set(move.x,0,move.z);uniforms.center.value.set(s.x,s.z);const a=s.A,d=det(a);uniforms.shape.value.set(...a);uniforms.invShape.value.set(a[3]/d,-a[1]/d,-a[2]/d,a[0]/d);uniforms.area.value=d;uniforms.heading.value=s.heading;
    pose();renderer.render(scene,camera);}};
}
