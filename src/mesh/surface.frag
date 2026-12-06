#version 300 es
precision highp float;
precision highp int;
precision highp sampler2D;
in vec3 position,normal,vertexColor,frontLight,backLight;
in vec2 uv;
flat in int material,receiver;
uniform sampler2D tree,geometry,finishes,images;
uniform int bankWidth;
uniform vec3 sun,sunRGB;
uniform float intensity;
out vec4 color;
vec4 entry(sampler2D bank,int i){return texelFetch(bank,ivec2(i%bankWidth,i/bankWidth),0);}
int wrap(int i,int n,int mode){
  if(mode==1)return clamp(i,0,n-1);
  int l=mode==2?2*n:n;
  int x=((i%l)+l)%l;return x<n?x:l-1-x;
}
vec3 texel(int start,ivec2 p,ivec2 size,int modes){
  int x=wrap(p.x,size.x,modes&3),y=wrap(p.y,size.y,modes>>2);
  vec3 s=entry(images,start+y*size.x+x).rgb;
  return mix(s/12.92,pow((s+.055)/1.055,vec3(2.4)),greaterThan(s,vec3(.04045)));
}
vec3 reflectance(){
  vec4 base=entry(finishes,2*material);
  vec3 rgb=base.rgb*vertexColor;
  if(base.w<0.)return rgb;
  vec4 meta=entry(finishes,2*material+1);
  ivec2 dims=ivec2(meta.xy);int modes=int(meta.z),start=int(base.w);
  vec2 coord=uv*vec2(dims);
  if(meta.w==0.)return rgb*texel(start,ivec2(floor(coord)),dims,modes);
  coord-=.5;ivec2 p=ivec2(floor(coord));vec2 f=fract(coord);
  return rgb*mix(mix(texel(start,p,dims,modes),texel(start,p+ivec2(1,0),dims,modes),f.x),
                 mix(texel(start,p+ivec2(0,1),dims,modes),texel(start,p+1,dims,modes),f.x),f.y);
}
bool sunVisible(vec3 o){
  vec3 inv=1./sun;int j=0,end=int(entry(tree,0).w);
  while(j<end){
    vec4 a=entry(tree,2*j),b=entry(tree,2*j+1);
    vec3 u=(a.xyz-o)*inv,v=(b.xyz-o)*inv,lo=min(u,v),hi=max(u,v);
    if(max(1e-7,max(lo.x,max(lo.y,lo.z)))>min(hi.x,min(hi.y,hi.z))+.00002){j=int(a.w);continue;}
    if(b.w>=0.){
      int code=int(b.w),first=code/8;
      for(int k=0;k<code%8;k++){
        if(first+k==receiver)continue;
        int id=3*(first+k);
        vec3 p=o-entry(geometry,id).xyz,e=entry(geometry,id+1).xyz,f=entry(geometry,id+2).xyz;
        vec3 h=cross(sun,f);float det=dot(e,h);
        if(abs(det)<1e-9)continue;
        float x=dot(p,h)/det;if(x<0.||x>1.)continue;
        vec3 q=cross(p,e);float y=dot(sun,q)/det;
        if(y>=0.&&x+y<=1.&&dot(f,q)/det>1e-7)return false;
      }
    }
    j++;
  }
  return true;
}
void main(){
  vec3 n=gl_FrontFacing?normal:-normal;
  float mu=max(0.,dot(n,sun));
  vec3 incident=gl_FrontFacing?frontLight:backLight;
  if(mu>0.&&sunVisible(position+n*2e-6))incident+=mu*sunRGB;
  vec3 l=reflectance()*incident*intensity;l=l/(l+.74);
  vec3 srgb=mix(12.92*l,1.055*pow(l,vec3(1./2.4))-.055,greaterThan(l,vec3(.0031308)));
  color=vec4(srgb,1);
}
