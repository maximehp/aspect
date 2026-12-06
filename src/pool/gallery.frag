#version 300 es
precision highp float;
precision highp int;
precision highp sampler2D;
out vec4 color;
uniform sampler2D tris,tree,waves,finishes;
uniform ivec3 roots;
uniform int treeStride;
uniform vec4 jet,tray;
uniform vec3 flight;
uniform float meanLevel;
uniform vec4 blade; // world position and roll about z
uniform vec3 corkAt,eye,sun,sunRGB,extinction,skyLow,skyHigh;
uniform vec2 turn,size,tank;
uniform float intensity,amplitude,slopeBound;
const float farT=1e4;
const float eps=.00035;
vec4 entry(sampler2D tex,int i) {return texelFetch(tex,ivec2(i%1024,i/1024),0);}
struct Hit {float t; int id; vec3 n; bool back; vec2 bary;};
vec3 rz(vec3 p,float a){float c=cos(a),s=sin(a);return vec3(c*p.x-s*p.y,s*p.x+c*p.y,p.z);}
void intersectGroup(vec3 o,vec3 d,int root,float roll,inout Hit h,bool anyHit) {
  vec3 inv=1./mix(vec3(1.e-10),d,greaterThan(abs(d),vec3(1.e-10)));
  int octant=(d.x<0.?1:0)+(d.y<0.?2:0)+(d.z<0.?4:0);
  root+=octant*treeStride;
  int end=int(entry(tree,2*root).w),j=root;
  while(j<end){
    vec4 a=entry(tree,2*j),b=entry(tree,2*j+1);
    vec3 u=(a.xyz-o)*inv,v=(b.xyz-o)*inv,lo=min(u,v),hi=max(u,v);
    if(max(max(max(lo.x,lo.y),lo.z),eps)>min(min(min(hi.x,hi.y),hi.z),h.t)+.00002){j=int(a.w);continue;}
    if(b.w>=0.){
      int code=int(b.w),start=code/8;
      for(int k=0;k<code%8;k++){
        int id=start+k;
        vec3 p=o-entry(tris,9*id).xyz,e=entry(tris,9*id+1).xyz,f=entry(tris,9*id+2).xyz;
        vec3 g=cross(d,f),q=cross(p,e);float det=dot(e,g);
        if(abs(det)<1e-9)continue;
        float u=dot(p,g)/det,v=dot(d,q)/det,t=dot(f,q)/det;
        if(min(u,v)<-.000002||u+v>1.000002||t<eps||t>h.t||(t==h.t&&(h.id<0||id>=h.id)))continue;
        h=Hit(t,id,rz(normalize(cross(e,f))*sign(det),roll),det<0.,vec2(u,v));
        if(anyHit)return;
      }
    }
    j++;
  }
}
Hit trace(vec3 o,vec3 d,float limit,bool anyHit) {
  Hit h=Hit(limit,-1,vec3(0),false,vec2(0));
  intersectGroup(o,d,roots.x,0.,h,anyHit);
  if(!anyHit||h.id<0)intersectGroup(rz(o-blade.xyz,-blade.w),rz(d,-blade.w),roots.y,blade.w,h,anyHit);
  if(!anyHit||h.id<0)intersectGroup(o-corkAt,d,roots.z,0.,h,anyHit);
  return h;
}
bool clearPath(vec3 o,vec3 d,float t){return trace(o,d,t,true).id<0;}
struct Surface {float h;vec2 g;vec3 second;};
Surface surface(vec2 xz){
  if(amplitude==0.)return Surface(meanLevel,vec2(0),vec3(0));
  ivec2 count=textureSize(waves,0)/ivec2(4,1);
  vec2 scale=vec2(count)/tank,uv=clamp(xz/tank,0.,1.)*vec2(count);
  ivec2 cell=min(ivec2(uv),count-1),base=cell*ivec2(4,1);
  vec2 t=uv-vec2(cell);
  mat4 P=mat4(texelFetch(waves,base,0),texelFetch(waves,base+ivec2(1,0),0),
    texelFetch(waves,base+ivec2(2,0),0),texelFetch(waves,base+ivec2(3,0),0));
  vec4 x=vec4(1.,t.x,t.x*t.x,t.x*t.x*t.x),z=vec4(1.,t.y,t.y*t.y,t.y*t.y*t.y);
  vec4 dx=vec4(0.,1.,2.*t.x,3.*t.x*t.x)*scale.x,dz=vec4(0.,1.,2.*t.y,3.*t.y*t.y)*scale.y;
  vec4 xx=vec4(0.,0.,2.,6.*t.x)*scale.x*scale.x,zz=vec4(0.,0.,2.,6.*t.y)*scale.y*scale.y;
  vec4 f=P*z,fz=P*dz;
  return Surface(meanLevel+dot(x,f),vec2(dot(dx,f),dot(x,fz)),vec3(dot(xx,f),dot(dx,fz),dot(x,P*zz)));
}
vec3 normalAt(Surface s){return normalize(vec3(-s.g.x,1.,-s.g.y));}
bool inside(vec2 p){return all(greaterThanEqual(p,vec2(0)))&&all(lessThanEqual(p,tank));}
float crossing(vec3 o,vec3 d,float limit){
  vec3 safe=mix(vec3(1e-9),d,greaterThan(abs(d),vec3(1e-9)));
  vec3 a=(vec3(0.,meanLevel-amplitude-.00002,0.)-o)/safe,b=(vec3(tank.x,meanLevel+amplitude+.00002,tank.y)-o)/safe;
  vec3 lo=min(a,b),hi=max(a,b);
  float t=max(eps,max(max(lo.x,lo.z),lo.y)),end=min(limit,min(min(hi.x,hi.z),hi.y));
  if(t>end)return farT;
  if(amplitude==0.)return (meanLevel-o.y)/safe.y;
  float bound=abs(d.y)+length(d.xz)*slopeBound;
  for(int i=0;i<40;i++){
    vec3 p=o+d*t;Surface s=surface(p.xz);float gap=p.y-s.h;
    if(abs(gap)<.000006)return t;
    float v=d.y-dot(s.g,d.xz);
    // A monotone crossing has a unique root. Newton is safeguarded by the slab.
    if(abs(d.y)>1.3*length(d.xz)*slopeBound){
      float next=t-gap/v;
      if(next<lo.y-.0001||next>end+.0001)return farT;
      t=clamp(next,max(eps,max(lo.x,lo.z)),end);
    }else t+=max(.000005,abs(gap)/max(bound,.00001));
    if(t>end+.00001)break;
  }
  return farT;
}
vec3 sky(vec3 d) {
  float h=sqrt(clamp(d.y,0.,1.)),disc=smoothstep(.999970,.999993,dot(sun,d));
  return mix(skyLow,skyHigh,h)+sunRGB*(disc*65.+.10*pow(max(0.,dot(d,sun)),24.));
}
float fresnel(float ci,float ct,float n1,float n2){
  float s=(n1*ci-n2*ct)/(n1*ci+n2*ct),p=(n1*ct-n2*ci)/(n1*ct+n2*ci);return .5*(s*s+p*p);
}
struct Beam {vec3 d;vec2 landing;mat2 jac;float transmission;};
Beam beam(vec2 q,float level){
  Surface s=surface(q);vec3 n=normalAt(s);const float eta=1./1.333;
  float ci=dot(sun,n),ct=sqrt(1.-eta*eta*(1.-ci*ci)),k=eta*ci-ct;
  vec3 d=-eta*sun+k*n;
  float h=(level-s.h)/d.y;
  mat2 jac;
  for(int i=0;i<2;i++){
    vec2 dg=i==0?s.second.xy:s.second.yz;
    vec3 raw=vec3(-dg.x,0.,-dg.y),dn=(raw-n*dot(n,raw))*n.y;
    float dc=dot(sun,dn);vec3 dd=k*dn+(eta-eta*eta*ci/ct)*dc*n;
    jac[i]=h*dd.xz-d.xz*(s.g[i]+h*dd.y)/d.y;
    jac[i][i]+=1.;
  }
  return Beam(d,q+h*d.xz,jac,1.-fresnel(ci,ct,1.,1.333));
}
vec3 submergedSun(vec3 p,vec3 normal) {
  vec3 flatRay=refract(-sun,vec3(0,1,0),1./1.333);
  vec2 q=p.xz-p.y*flatRay.xz/flatRay.y;
  for(int i=0;i<4;i++){
    Beam b=beam(q,p.y);vec2 delta=b.landing-p.xz;
    if(length(delta)<.0004)break;
    if(abs(determinant(b.jac))<.02)return vec3(0);
    q-=inverse(b.jac)*delta;
  }
  if(!inside(q))return vec3(0);
  Beam b=beam(q,p.y);if(length(b.landing-p.xz)>.003)return vec3(0);
  float mu=max(0.,-dot(b.d,normal));if(mu==0.)return vec3(0);
  Surface s=surface(q);vec3 source=vec3(q.x,s.h,q.y);
  float dist=length(source-p);
  if(!clearPath(source+sun*.0007,sun,farT)||!clearPath(p+normal*.0007,-b.d,dist-.0015))return vec3(0);
  float flux=(sun.y-dot(sun.xz,s.g))*b.transmission/(abs(b.d.y)*max(.035,abs(determinant(b.jac))));
  return sunRGB*exp(-extinction*dist)*mu*max(0.,flux);
}
float hashStone(vec3 p){
  p=fract(p*.1031);p+=dot(p,p.yzx+33.33);return fract((p.x+p.y)*p.z);
}
float stone(vec3 p){
  vec3 i=floor(p),t=fract(p);t=t*t*(3.-2.*t);
  return mix(mix(mix(hashStone(i),hashStone(i+vec3(1,0,0)),t.x),mix(hashStone(i+vec3(0,1,0)),hashStone(i+vec3(1,1,0)),t.x),t.y),
    mix(mix(hashStone(i+vec3(0,0,1)),hashStone(i+vec3(1,0,1)),t.x),mix(hashStone(i+vec3(0,1,1)),hashStone(i+vec3(1,1,1)),t.x),t.y),t.z);
}
vec3 finishColor(int mat,vec3 p,vec3 n,float footprint){
  vec4 base=texelFetch(finishes,ivec2(mat,0),0), tile=texelFetch(finishes,ivec2(mat,1),0);
  vec3 rgb=base.rgb;
  if(tile.w==1.){
    float bedding=stone(p*vec3(2.,8.,2.)),fine=stone(p*vec3(5.,40.,9.)+bedding)*max(0.,1.-footprint*15.);
    rgb*=.91+.14*bedding+.052*fine;
  }
  if(tile.w==2.){
    float leaves=stone(p*vec3(17.,8.,17.));
    rgb*=.77+.43*leaves;
  }
  if(tile.x==0.)return rgb;
  vec2 coord=abs(n.y)>.6?p.xz:(abs(n.x)>.6?p.zy:p.xy);
  if(tile.x>.8)coord.x+=mod(floor(coord.y/tile.y),2.)*tile.x*.5;
  vec2 cell=floor(coord/tile.xy),f=abs(fract(coord/tile.xy)-.5);
  vec2 edge=(.5-f)*tile.xy;
  float w=clamp(footprint,.0005,min(tile.x,tile.y)*.24);
  vec2 line=smoothstep(vec2(tile.z*.5-w),vec2(tile.z*.5+w),edge);
  float grain=fract(sin(dot(mod(cell,1000.),vec2(12.9898,78.233)))*4375.545);
  return rgb*mix(.58,.95+.09*grain,line.x*line.y);
}
vec3 shade(Hit h,vec3 p,vec3 d,bool wet,float cone){
  int mat=int(entry(tris,9*h.id).w);
  vec3 rgb=finishColor(mat,p,h.n,cone/max(.12,-dot(d,h.n)));
  int f=9*h.id+(h.back?6:3);
  vec3 ambient=(1.-h.bary.x-h.bary.y)*entry(tris,f).rgb+h.bary.x*entry(tris,f+1).rgb+h.bary.y*entry(tris,f+2).rgb;
  vec3 supply=vec3(0);float mu=dot(h.n,sun);
  if(wet){supply=submergedSun(p,h.n);ambient*=exp(-extinction*max(0.,-p.y));}
  else if(mu>0.&&clearPath(p+h.n*.0008,sun,farT))supply=sunRGB*mu;
  return rgb*(ambient+supply);
}
vec3 radiance(vec3 o,vec3 d, bool wet,float footprint) {
  Hit h=trace(o,d,farT,false);
  if(h.id<0)return wet?vec3(0):sky(d);
  vec3 light=shade(h,o+d*h.t,d,wet,footprint+h.t/size.y);
  return wet?light*exp(-extinction*h.t):mix(skyLow,light,exp(-.004*h.t));
}
vec3 project(vec3 origin,vec3 d,bool wet) {
  Hit h=trace(origin,d,farT,false);float t=crossing(origin,d,h.t);
  if(t>=h.t || t==farT){
    if(h.id<0)return sky(d);
    vec3 l=shade(h,origin+h.t*d,d,wet,h.t/size.y);
    return wet?l*exp(-extinction*h.t):mix(skyLow,l,exp(-.004*h.t));
  }
  vec3 p=origin+t*d;vec3 n=normalAt(surface(p.xz))*(wet?-1.:1.);
  vec3 reflection=radiance(p+n*.0006,reflect(d,n),wet,t/size.y);
  float n1=wet?1.333:1.,n2=wet?1.:1.333;
  vec3 pass=refract(d,n,n1/n2);
  vec3 result=reflection;
  if(dot(pass,pass)>.1){
    vec3 transmission=radiance(p-n*.0006,pass,!wet,t/size.y);
    result=mix(transmission*(n1*n1)/(n2*n2),reflection,fresnel(abs(dot(d,n)),abs(dot(pass,n)),n1,n2));
  }
  return wet?result*exp(-extinction*t):result;
}
#ifdef POOL_POUR
float jetHeight(float age){return jet.y-age*(flight.z+4.905*age);}
float jetRadius(float y){return sqrt(jet.w/(3.141593*sqrt(flight.z*flight.z+19.62*max(0.,jet.y-y))));}
bool jetHit(vec3 o,vec3 d,out float hit,out vec3 n){
  if(flight.y<=flight.x)return false;
  float top=jetHeight(flight.x),bottom=jetHeight(flight.y);
  float r=jetRadius(top),a=dot(d.xz,d.xz);vec2 delta=o.xz-jet.xz;
  float b=dot(delta,d.xz),disc=b*b-a*(dot(delta,delta)-r*r);
  if(disc<0.||a<1e-8)return false;
  float rad=sqrt(disc),lo=(-b-rad)/a,hi=(-b+rad)/a;
  vec2 caps=(vec2(bottom,top)-o.y)/(abs(d.y)>1e-8?d.y:1e-8);
  lo=max(eps,max(lo,min(caps.x,caps.y)));hi=min(hi,max(caps.x,caps.y));
  if(hi<=lo)return false;
  float mid=clamp(-b/a,lo,hi);
  for(int side=0;side<2;side++){
    float l=side==0?lo:mid,h=side==0?mid:hi;
    vec3 p=o+d*l,q=o+d*h;
    float s=length(p.xz-jet.xz)-jetRadius(p.y),t=length(q.xz-jet.xz)-jetRadius(q.y);
    if(side==0 && s<=0. && lo>eps){hit=lo;n=vec3(0.,d.y>0.?-1.:1.,0.);return true;}
    if(s*t>0.)continue;
    for(int i=0;i<12;i++){
      float c=(l+h)*.5;vec3 v=o+d*c;
      if((length(v.xz-jet.xz)-jetRadius(v.y))*s>0.)l=c;else h=c;
    }
    hit=(l+h)*.5;vec3 v=o+d*hit;
    float speed2=flight.z*flight.z+19.62*(jet.y-v.y);
    n=normalize(vec3(normalize(v.xz-jet.xz).x,-jetRadius(v.y)*4.905/speed2,normalize(v.xz-jet.xz).y));
    return true;
  }
  return false;
}
vec3 sceneRay(vec3 d,bool wet){
  if(flight.y<=flight.x && tray.w<=0.)return project(eye,d,wet);
  if(wet)return project(eye,d,true);
  Hit solid=trace(eye,d,farT,false);float nearest=min(solid.t,crossing(eye,d,solid.t));
  float t;vec3 n;
  if(jetHit(eye,d,t,n)&&t<nearest){
    vec3 p=eye+d*t,pass=refract(d,n,1./1.333),entry=p+pass*.0004;
    float exitT;vec3 exitN;
    vec3 reflected=project(p+n*.0005,reflect(d,n),false);
    if(jetHit(entry,pass,exitT,exitN)){
      vec3 outDir=refract(pass,-exitN,1.333);
      if(dot(outDir,outDir)>.1){
        vec3 trans=project(entry+pass*exitT+outDir*.0005,outDir,false)*exp(-extinction*exitT);
        return mix(trans,reflected,fresnel(abs(dot(d,n)),abs(dot(pass,n)),1.,1.333));
      }
    }
    return reflected;
  }
  t=(tray.y-eye.y)/d.y;vec3 p=eye+d*t;
  if(tray.w>0.&&t>0.&&t<nearest&&all(lessThan(abs(p.xz-tray.xz),vec2(tray.w)))){
    vec3 up=vec3(0,1,0),pass=refract(d,up,1./1.333);
    vec3 trans=radiance(p-up*.0005,pass,false,t/size.y);
    return mix(trans,project(p+up*.0005,reflect(d,up),false),fresnel(abs(d.y),abs(pass.y),1.,1.333));
  }
  return project(eye,d,wet);
}
#else
vec3 sceneRay(vec3 d,bool wet){return project(eye,d,wet);}
#endif
void main(){
  vec2 uv=(gl_FragCoord.xy*2.-size)/size.y;
  vec3 right=vec3(cos(turn.x),0.,sin(turn.x)),forward=vec3(sin(turn.x)*cos(turn.y),sin(turn.y),-cos(turn.x)*cos(turn.y));
  vec3 up=cross(right,forward);
  bool wet=inside(eye.xz)&&eye.y<surface(eye.xz).h;
  vec3 sum=vec3(0);int count=1;
  for(int i=0;i<count;i++){
    vec2 offset=vec2(0);
    if(i>0)offset=vec2((i&1)==0?.30:-.30,i>2?.30:-.30);
    vec2 sub=uv+2.*offset/size.y;
    vec3 d=normalize(forward+.57*(sub.x*right+sub.y*up));
    vec3 sampleLight=sceneRay(d,wet);
    sum+=sampleLight;
    if(i==0){
      vec3 change=fwidth(sampleLight)/(vec3(.22)+sampleLight);
      if(max(change.x,max(change.y,change.z))>.20)count=5;
    }
  }
  vec3 l=max(vec3(0),sum*intensity/float(count));
  // A common exposure and smooth shoulder preserve dark water detail.
  l=l/(.74+l);
  vec3 srgb=mix(12.92*l,1.055*pow(l,vec3(1./2.4))-.055,greaterThan(l,vec3(.0031308)));
  float noise=fract(52.9829189*fract(dot(gl_FragCoord.xy,vec2(.06711056,.00583715))))-.5;
  color=vec4(srgb+noise/255.,1);
}
