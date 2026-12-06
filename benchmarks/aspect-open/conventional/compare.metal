#include <metal_stdlib>
using namespace metal;
#include "shared.h"
#include "finish.inc"
float3 pos(Face f,float2 uv){
    float3 p; p[int(f.ax.x)]=f.ax.w;
    float2 q=mix(f.box.xy,f.box.zw,uv);
    p[int(f.ax.y)]=q.x;p[int(f.ax.z)]=q.y;return p;
}
float2 local(Face f,float3 p){return float2(p[int(f.ax.y)],p[int(f.ax.z)]);}
float3 readE(device const half4 *field,Face f,float2 q,bool plus){
    float2 x=saturate((q-f.box.xy)/(f.box.zw-f.box.xy))*float2(f.w-1,f.h-1);
    int2 i=min(int2(x),int2(f.w-2,f.h-2));float2 a=x-float2(i);
    int b=2*(f.base+i.x+f.w*i.y)+int(plus);
    return mix(mix(float3(field[b].xyz),float3(field[b+2].xyz),a.x),
        mix(float3(field[b+2*f.w].xyz),float3(field[b+2*f.w+2].xyz),a.x),a.y);
}
// Preorder nodes carry the first index after their subtree and a leaf index.
// Rays have finite endpoints for panel visibility. Sheet origins are excluded.
int hit(constant Params &s,device const Face *fs,device const Node *tree,float3 p,float3 d,int origin,thread float &t,bool anyHit,bool skipFamily=false){
    int win=-1;
    if(origin!=-2){
        float3 v=p-s.ball.xyz; float a=dot(d,d),b=dot(v,d),c=dot(v,v)-s.ball.w*s.ball.w;
        float det=b*b-a*c;
        if(det>=0){float x=(-b-sqrt(det))/a;if(x>1e-6f&&x<t){if(anyHit)return -2;t=x;win=-2;}}
    }
    float3 inv=1.f/select(d,float3(1e-25f),abs(d)<1e-25f);
    for(int i=0;i<s.nodes;){
        Node n=tree[i];float3 a=(n.lo.xyz-p)*inv,b=(n.hi.xyz-p)*inv;
        float3 l=min(a,b),h=max(a,b);
        if(max(max(l.x,l.y),max(l.z,1e-6f))>min(min(h.x,h.y),min(h.z,t))){i=int(n.lo.w);continue;}
        ++i;int j=int(n.hi.w);if(j<0||j==origin)continue;
        Face f=fs[j];if(skipFamily&&f.pad)continue;int k=int(f.ax.x);float x=(f.ax.w-p[k])*inv[k];
        if(x<=1e-6f||x>=t)continue;
        float2 q=local(f,p+x*d);
        if(all(q>=f.box.xy)&&all(q<=f.box.zw)){if(anyHit)return j;t=x;win=j;}
    }
    return win;
}
    #define COMMON constant Params &s [[buffer(0)]],device const Face *fs [[buffer(1)]],device const Node *tree [[buffer(2)]]
float3 normalAt(int i,int lon){
    float a=2*M_PI_F*(i%lon)/lon,b=M_PI_F*((i/lon)*2.f/lon-.5f);
    return float3(cos(a)*cos(b),sin(b),sin(a)*cos(b));
}
struct Raster {float4 clip [[position]];float3 p;float3 color;int id [[flat]];int fold [[flat]];float cut [[clip_distance]];};
vertex Raster project(uint i [[vertex_id]],constant Params &s [[buffer(0)]],device const Face *fs [[buffer(1)]],device const half4 *colors [[buffer(6)]],constant int2 &mode [[buffer(7)]]){
    Raster v;v.fold=mode.x;v.color=0;
    int b=int(i/6),c=int(i%6);int corner=c==0||c==3?0:c==1?1:c==5?2:3;
    int2 uv=int2(corner&1,corner>>1);
    if(mode.y==1){
        int a=(b%s.lon+uv.x)%s.lon+(b/s.lon+uv.y)*s.lon;
        v.id=-2;v.p=s.ball.xyz+s.ball.w*normalAt(a,s.lon);
        if(TIER>=5&&TIER<9)v.color=float3(colors[a+mode.x*s.lon*(1+s.lon/2)].xyz);
    }else{
        v.id=mode.y==2?s.mirror:b;v.p=pos(fs[v.id],float2(uv));
    }
    float3 q=v.p;v.cut=1;
    if(mode.x){v.cut=(q.y-s.water.x)*sign(s.cam.eye.y-s.water.x);q.y=2*s.water.x-q.y;}
    q-=s.cam.eye.xyz;float z=dot(q,s.cam.f.xyz);
    v.clip=float4(dot(q,s.cam.r.xyz)/dot(s.cam.r.xyz,s.cam.r.xyz),dot(q,s.cam.u.xyz)/dot(s.cam.u.xyz,s.cam.u.xyz),z-.01f,z);
    return v;
}
#define GEO constant Params &s,device const Face *fs,device const Node *tree
#define G s,fs,tree
uint scramble(uint v){
    v^=v>>16;v*=0x7feb352du;v^=v>>15;v*=0x846ca68bu;return v^(v>>16);
}
float rand1(thread uint &state){state+=0x9e3779b9u;return (float(scramble(state)>>9)+.5f)*0x1p-23f;}
float2 pairRand(thread uint &state){float a=rand1(state);return float2(a,rand1(state));}
float3 cone(float3 axis,float c,float phi){
    float3 x=normalize(cross(axis,abs(axis.x)<.9f?float3(1,0,0):float3(0,1,0)));
    return c*axis+sqrt(max(0.f,1-c*c))*(x*cos(phi)+cross(axis,x)*sin(phi));
}
float fresnel(float mu){
    float e=1.333f*1.333f,b=sqrt(e-1+mu*mu);
    float a=(mu-b)/(mu+b),c=(e*mu-b)/(e*mu+b);return .5f*(a*a+c*c);
}
float3 coat(Face f,float3 p){return finishRGB(f.mat,local(f,p)+f.ax.w*float2(.31f,-.17f));}
float3 emission(constant Params &s,float3 p,float3 d,float end){
    float3 L=0;if(d.y<=0)return L;
    for(int l=0;l<s.lights;l++){
        float4 a=s.panel[2*l],b=s.panel[2*l+1];float t=(a.y-p.y)/d.y;
        if(t>1e-6f&&t<end&&all(abs(p.xz+d.xz*t-a.xz)<=float2(a.w,b.w)))L+=b.xyz;
    }
    return L;
}
float3 bronzeRay(constant Params &s,float3 n,float3 d,float2 u,thread float3 &r){
    r=cone(reflect(d,n),1-u.x*(1-cos(.032f)),2*M_PI_F*u.y);
    float mu=-dot(n,d),v=dot(n,r);
    if(mu<=0||v<=0)return 0;
    float a=saturate(1-dot(r,normalize(r-d)));
    return mix(s.F.xyz,float3(1),a*a*a*a*a)*min(1.f,v/mu);
}
float3 toLight(float4 a,float4 b,float3 p,float2 uv){
    float3 d=a.xyz-p;d.xz+=(2*uv-1)*float2(a.w,b.w);return d;
}
float3 walk(GEO,float3 p,float3 d,thread uint &rng){
    float3 beta=1,L=0;int prev=-1;bool spec=false;
    for(int k=0;k<= (TIER==121?4:8);k++){
        float t=1e6f;int j=hit(G,p,d,prev,t,false);
        if(spec)L+=beta*emission(s,p,d,t);
        if(j==-1||k==(TIER==121?4:8))break;
        p+=d*t;prev=j;spec=true;
        if(j==-2){
            float3 r;beta*=bronzeRay(s,normalize(p-s.ball.xyz),d,pairRand(rng),r);d=r;
        }else{
            Face f=fs[j];int axis=int(f.ax.x);p[axis]=f.ax.w;
            float3 n=0;n[axis]=d[axis]>0?-1:1;
            if(f.mat.w<0){beta*=fresnel(abs(d[axis]));d=reflect(d,n);}
            else{
                spec=false;beta*=coat(f,p);
                // One uniform point per emitter. Diffuse continuations omit
                // emission until another specular event, avoiding double count.
                for(int l=0;l<s.lights;l++){
                    float4 a=s.panel[2*l],b=s.panel[2*l+1];if(a.y<=p.y)continue;
                    float3 v=toLight(a,b,p,pairRand(rng));float c=dot(n,v),end=.999999f;
                    if(c>0&&hit(G,p,v,j,end,true)==-1){
                        float q=dot(v,v);L+=beta*b.xyz*(4*a.w*b.w*c*v.y/(M_PI_F*q*q));
                    }
                }
                float2 u=pairRand(rng);d=cone(n,sqrt(u.x),2*M_PI_F*u.y);
            }
        }
        float peak=max(beta.x,max(beta.y,beta.z));if(peak<=0)break;
        if(k>=2){float survive=clamp(peak,.1f,.95f);if(rand1(rng)>survive)break;beta/=survive;}
    }
    return L;
}
vertex float4 screen(uint i [[vertex_id]]){return float4(i==1?3:-1,i==2?3:-1,0,1);}
half4 displayRGB(float3 L){
    float3 x=pow(1.65f*max(L,0.f),float3(1.24f));
    return half4(half3(pow(x/(.74f+x),float3(1.f/2.2f))),1);
}
struct Output{
    half4 color [[color(0)]];
#if LINEAR
    float4 radiance [[color(1)]];
#endif
};
fragment Output paths(float4 xy [[position]],COMMON,constant uint2 &batch [[buffer(7)]]){
    uint index=uint(xy.y)*3840+uint(xy.x);float3 L=0;
    for(uint i=0;i<batch.y;i++){
        uint rng=scramble(index^scramble(batch.x+i));
        float2 uv=(floor(xy.xy)+pairRand(rng))/float2(3840,2160)*2-1;
        float3 d=normalize(s.cam.f.xyz+uv.x*s.cam.r.xyz-uv.y*s.cam.u.xyz);
        L+=walk(G,s.cam.eye.xyz,d,rng);
    }
    L/=float(batch.y);Output out;
#if LINEAR
    out.radiance=float4(L,1);
#endif
    out.color=displayRGB(L);return out;
}
// Layered downward perspective depth maps. Outside projection, trace the
// actual segment. Store one layer for each stratified area sample.
constant int N=TIER==101?2:TIER==102?3:TIER==111?3:5;
constant float span=3.f,nearZ=.015f;
float2 uvLight(int i){return (float2(i%N,i/N)+.5f)/float(N);}
struct LightVertex{float4 clip [[position]];uint layer [[render_target_array_index]];};
vertex LightVertex shadow(uint i [[vertex_id]],uint layer [[instance_id]],
                          constant Params &s [[buffer(0)]],device const Face *fs [[buffer(1)]]){
    int b=i/6,c=i%6,k=c==0||c==3?0:c==1?1:c==5?2:3;
    int2 uv=int2(k&1,k>>1);float3 p;
    if(b<s.count)p=pos(fs[b],float2(uv));
    else{
        b-=s.count;int lon=48;
        p=s.ball.xyz+s.ball.w*normalAt((b%lon+uv.x)%lon+(b/lon+uv.y)*lon,lon);
    }
    int l=layer/(N*N);float3 d=toLight(s.panel[2*l],s.panel[2*l+1],p,uvLight(layer%(N*N)));
    return {float4(-d.x/span,-d.z/span,d.y-nearZ,d.y),layer};
}
#define MAP depth2d_array<float> maps
#define INPUTS GEO,MAP,device uint *bits
#define ARGS G,maps,bits
float visibility(GEO,MAP,float3 p,int j,float3 d,int layer){
#if TIER < 110
    float2 uv=.5f+float2(-d.x,d.z)*(.5f/(span*d.y));
    if(d.y>nearZ&&all(uv>.002f)&&all(uv<.998f)){
        constexpr sampler sm(coord::normalized,address::clamp_to_edge,filter::linear,compare_func::less_equal);
        return maps.sample_compare(sm,uv,layer,1-nearZ/d.y-2e-6f,level(0));
    }
#endif
    float t=.999999f;return hit(G,p,d,j,t,true)==-1?1.f:0.f;
}
float3 site(Face f,int i){
    int a=i-f.base;
    return pos(f,(float2(a%f.w,a/f.w)+.001f)/(float2(f.w,f.h)-.998f));
}
kernel void illuminate(COMMON,MAP [[texture(0)]],device uint *bits [[buffer(8)]],
    device half4 *direct [[buffer(3)]],device const uint *owners [[buffer(5)]],uint i [[thread_position_in_grid]]){
    int j=owners[i];Face f=fs[j];int k=int(f.ax.x);float3 p=site(f,i),e[2]={0,0};
    for(int l=0;l<s.lights;l++){
        float4 a=s.panel[2*l],b=s.panel[2*l+1];uint mask=0;
        if(a.y>p.y)for(int h=0;h<N*N;h++){
            float3 d=toLight(a,b,p,uvLight(h));float v=visibility(G,maps,p,j,d,l*N*N+h);
            if(v<=0)continue;
            mask|=1u<<h;float r=dot(d,d);
            e[d[k]>0]+=b.xyz*(v*4*a.w*b.w*abs(d[k])*d.y/(M_PI_F*N*N*r*r));
        }
#if TIER >= 110
        bits[i+s.sites*l]=mask;
#endif
    }
    for(int h=0;h<2;h++)direct[2*i+h]=half4(half3(min(e[h],65000.f)),0);
}
kernel void bounceLight(COMMON,device const half4 *direct [[buffer(3)]],device half4 *indirect [[buffer(4)]],
    device const uint *owners [[buffer(5)]],uint i [[thread_position_in_grid]]){
    int j=owners[i/2];Face f=fs[j];float3 p=site(f,i/2),e=0;
    for(int h=0;h<s.bounce;h++){
        float r=(h+.5f)/s.bounce,phi=h*2.39996323f;float3 d;
        d[int(f.ax.x)]=(i&1?1:-1)*sqrt(1-r);
        d[int(f.ax.y)]=sqrt(r)*cos(phi);d[int(f.ax.z)]=sqrt(r)*sin(phi);
        float t=1e5f;int id=hit(G,p,d,j,t,false);
        if(id<0||id==s.mirror)continue;
        Face g=fs[id];float3 q=p+t*d;
        e+=coat(g,q)*readE(direct,g,local(g,q),d[int(g.ax.x)]<0);
    }
    e/=s.bounce;
#if TIER == 101 || TIER == 111
    e+=float3(direct[i].xyz);
#endif
    indirect[i]=half4(half3(e),0);
}
// Four agreeing chart vertices predict common visibility. This is a
// heuristic. Thin blockers between vertices can escape classification.
float3 matte(INPUTS,device const half4 *indirect,int j,float3 p,float3 ray){
    Face f=fs[j];int k=int(f.ax.x);bool plus=ray[k]<0;float2 q=local(f,p);
    float3 E=readE(indirect,f,q,plus);
#if TIER == 101 || TIER == 111
    return coat(f,p)*E;
#else
    int2 cell=min(int2(saturate((q-f.box.xy)/(f.box.zw-f.box.xy))*float2(f.w-1,f.h-1)),int2(f.w-2,f.h-2));
    for(int l=0;l<s.lights;l++){
        float4 a=s.panel[2*l],b=s.panel[2*l+1];if(a.y<=p.y)continue;
        uint maybe=(1u<<(N*N))-1u,certain=0;
#if TIER >= 110
        int base=l*s.sites+f.base+cell.x+cell.y*f.w;
        uint x=bits[base],y=bits[base+1],z=bits[base+f.w],w=bits[base+f.w+1];
        maybe=x|y|z|w;certain=x&y&z&w;
#endif
        float sum=0;
        while(maybe){
            int h=ctz(maybe);maybe&=maybe-1;
            float3 d=toLight(a,b,p,uvLight(h));float c=plus?d[k]:-d[k];if(c<=0)continue;
            float v=(certain&(1u<<h))?1.f:visibility(G,maps,p,j,d,l*N*N+h);
            float r=dot(d,d);sum+=v*c*d.y/(r*r);
        }
        E+=b.xyz*(sum*4*a.w*b.w/(M_PI_F*N*N));
    }
    return coat(f,p)*E;
#endif
}
float3 glossy(INPUTS,device const half4 *indirect,float3 p,float3 d){
    float3 L=0;int samples=(TIER%10==1?4:16);
    float3 n=normalize(p-s.ball.xyz);p=s.ball.xyz+n*s.ball.w;
    for(int i=0;i<samples;i++){
        float3 r;float3 w=bronzeRay(s,n,d,float2((i+.5f)/samples,fract(i*.618034f)),r);
        if(!any(w>0))continue;
        float3 q=p;int prev=-2;
        for(int step=0;step<2;step++){
            float t=1e6f;int j=hit(G,q,r,prev,t,false);L+=w*emission(s,q,r,t);
            if(j<0)break;
            q+=t*r;if(j!=s.mirror){L+=w*matte(ARGS,indirect,j,q,r);break;}
            w*=fresnel(abs(r.y));r.y=-r.y;prev=j;
        }
    }
    return L/float(samples);
}
[[early_fragment_tests]] fragment Output shade(Raster v [[stage_in]],COMMON,MAP [[texture(0)]],device uint *bits [[buffer(8)]],
                      device const half4 *indirect [[buffer(4)]]){
    float3 eye=s.cam.eye.xyz;if(v.fold)eye.y=2*s.water.x-eye.y;
    float3 d=normalize(v.p-eye),L=0;
    if(v.id==-2)L=glossy(ARGS,indirect,v.p,d);
    else if(v.id!=s.mirror)L=matte(ARGS,indirect,v.id,v.p,d);
    else L=fresnel(abs(d.y))*emission(s,v.p,float3(d.x,-d.y,d.z),1e6f);
    if(v.fold){
        float3 water=eye+d*((s.water.x-eye.y)/d.y);
        L=(L+emission(s,water,d,length(v.p-water)))*fresnel(abs(d.y));
    }
    Output out;out.color=displayRGB(L);
#if LINEAR
    out.radiance=float4(L,1);
#endif
    return out;
}
