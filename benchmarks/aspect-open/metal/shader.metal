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
int fixedHit(constant Params &s,device const Face *fs,device const Node *tree,float3 p,float3 d,int origin,thread float &t,bool anyHit,bool skipFamily=false){
    int win=-1;
    float3 inv=1.f/select(d,float3(1e-25f),abs(d)<1e-25f);
    for(int i=0;i<s.nodes;){
        Node n=tree[i];float3 a=(n.lo.xyz-p)*inv,b=(n.hi.xyz-p)*inv;
        float3 l=min(a,b),h=max(a,b);
        if(max(max(l.x,l.y),max(l.z,1e-6f))>min(min(h.x,h.y),min(h.z,t))){i=int(n.lo.w);continue;}
        ++i;int j=int(n.hi.w);if(j<0||j==origin)continue;
        Face f=fs[j];if(f.moving)continue;if(skipFamily&&f.pad)continue;int k=int(f.ax.x);float x=(f.ax.w-p[k])*inv[k];
        if(x<=1e-6f||x>t||(anyHit&&x>=t)||x>=1e5f)continue;
        float2 q=local(f,p+x*d);
        if(all(q>=f.box.xy)&&all(q<=f.box.zw)){if(anyHit)return j;win=x==t?-3:j;t=x;}
    }
    return win;
}
// A stationary query stores the nearest fixed sheet, including escape.
// Dynamic objects are overlaid from scratch. A tie asks the original tree
// to resolve its own order. Panel queries only need a Boolean.
inline int overlay(constant Params &s,device const Face *fs,device const Node *tree,
                   float3 p,float3 d,int origin,thread float &t,bool shadow,
                   int2 previous,device atomic_uint *audit){
    float limit=t;
    int win=previous.x;
    if(shadow && win!=-1)return win;
    t=as_type<float>(previous.y);
    bool tie=win==-3;
    float3 v=p-s.ball.xyz;
    float a=dot(d,d),b=dot(v,d),c=dot(v,v)-s.ball.w*s.ball.w;
    float det=b*b-a*c;
    if(det>=0){
        float x=(-b-sqrt(det))/a;
        if(x>1e-6f&&x<limit&&x<=t){
            if(shadow)return -2;
            tie=x==t;t=x;win=-2;
        }
    }
    float3 inv=1.f/select(d,float3(1e-25f),abs(d)<1e-25f);
    for(int i=0;i<s.movers;i++){
        int j=s.ids[i];Face f=fs[j];int k=int(f.ax.x);
        float x=(f.ax.w-p[k])*inv[k];
        if(x<=1e-6f||x>=limit||x>t)continue;
        float2 q=local(f,p+x*d);
        if(all(q>=f.box.xy)&&all(q<=f.box.zw)){
            if(shadow)return j;
            tie=x==t;t=x;win=j;
        }
    }
    if(tie){
        if(s.audit)atomic_fetch_add_explicit(audit+4,1u,memory_order_relaxed);
        t=limit;return hit(s,fs,tree,p,d,origin,t,false);
    }
    return win;
}
inline int retained(constant Params &s,device const Face *fs,device const Node *tree,
                    float3 p,float3 d,int j,thread float &t,bool shadow,bool eligible,bool refresh,
                    device int2 *entry,device int *history,device atomic_uint *audit){
    bool use=s.keep&&eligible&&!fs[j].moving;
    if(s.audit)atomic_fetch_add_explicit(audit+(shadow?0:2)+uint(use),1u,memory_order_relaxed);
    if(!use)return hit(s,fs,tree,p,d,j,t,shadow);
    int2 fixed;
    if(s.fill||refresh){
        if(s.audit&&refresh&&!s.fill)atomic_fetch_add_explicit(audit+7,1u,memory_order_relaxed);
        float u=t;
        int id=fixedHit(s,fs,tree,p,d,j,u,shadow);
        fixed=int2(id,as_type<int>(u));*entry=fixed;
    }else fixed=*entry;
    int id=overlay(s,fs,tree,p,d,j,t,shadow,fixed,audit);
    if(s.audit){
        if(id!=fixed.x)atomic_fetch_add_explicit(audit+(shadow?5:6),1u,memory_order_relaxed);
        float u=shadow?.999999f:1e5f;
        int original=hit(s,fs,tree,p,d,j,u,shadow);
        bool wrong=shadow?((original==-1)!=(id==-1)):(original!=id||u!=t);
        if(wrong)atomic_fetch_add_explicit(audit+(shadow?8:9),1u,memory_order_relaxed);
        if(!s.fill&&!refresh){
            int before=*history;
            if(shadow&&before!=-1&&id==-1)atomic_fetch_add_explicit(audit+10,1u,memory_order_relaxed);
            if(shadow&&before==-1&&id!=-1)atomic_fetch_add_explicit(audit+11,1u,memory_order_relaxed);
            if(!shadow&&before!=id)atomic_fetch_add_explicit(audit+12,1u,memory_order_relaxed);
        }
        *history=id;
    }
    return id;
}

inline int freshAperture(constant Params &s,device const Face *fs,device const Node *tree,float3 p,float3 d,int j,thread float &t,device atomic_uint *audit){
        if(s.audit)atomic_fetch_add_explicit(audit,1u,memory_order_relaxed);
        return hit(s,fs,tree,p,d,j,t,true,true);
    }
    #define COMMON constant Params &s [[buffer(0)]],device const Face *fs [[buffer(1)]],device const Node *tree [[buffer(2)]]
// Project each of four disjoint emitter quadrants to the blocker plane.
// Parallel planes give a constant area Jacobian. Selected sheets are disjoint,
// so their clipped areas add exactly for uniform panel measure.
float4 admitted(constant Params &s,float3 p){
    if(!s.family||p.y>=s.plane)return 1;
    float4 A=s.panel[2*s.key],B=s.panel[2*s.key+1];
    float t=(s.plane-p.y)/(A.y-p.y);float2 c=mix(p.xz,A.xz,t),r=t*float2(A.w,B.w);
    float4 loss=0;
    for(int j=0;j<s.family;j++){
        float4 q=(s.strips[j]-c.xyxy)/max(r.xyxy,1e-9f);
        float2 left=saturate(-q.xy)-saturate(-q.zw),right=saturate(q.zw)-saturate(q.xy);
        loss+=float4(left.x,right.x,left.x,right.x)*float4(left.yy,right.yy);
    }
    return saturate(1-loss);
}
kernel void direct(COMMON,device int *history [[buffer(11)]],device int2 *cache [[buffer(9)]],device atomic_uint *audit [[buffer(10)]],device half4 *parts [[buffer(8)]],device half4 *out [[buffer(3)]],device const uint *owner [[buffer(5)]],uint i [[thread_position_in_grid]]){
    if(i>=uint(s.sites))return;
    int j=owner[i];Face f=fs[j];int a=i-f.base,k=int(f.ax.x);
    float3 p=pos(f,(float2(a%f.w,a/f.w)+.001f)/(float2(f.w,f.h)-.998f));
    float4 sub0=0,sub1=0;float3 e[2]={0,0};int m=max(1,s.taps);
    for(int l=0;l<s.lights;l++){
        float4 A=s.panel[2*l],B=s.panel[2*l+1];if(A.y<=p.y)continue;
        // Allocate more angular samples to panels carrying more emitted power.
        if(TIER>=10){
            float peak=0;
            for(int h=0;h<s.lights;h++){
                float4 u=s.panel[2*h],v=s.panel[2*h+1];
                peak=max(peak,u.w*v.w*dot(v.xyz,float3(.2126f,.7152f,.0722f)));
            }
            float flux=A.w*B.w*dot(B.xyz,float3(.2126f,.7152f,.0722f));
            m=flux>=.45f*peak?s.taps:max(2,s.taps/2);
        }
        uint slot=s.keep?(i*s.lights+l)*(s.taps*s.taps+1):0;
        bool aperture=TIER>=13&&s.family&&l==s.key;
        bool eligible=s.keep&&!fs[j].moving&&!(s.mobileLights&(1<<l));
        if(eligible&&aperture)cache[slot]=int2(0);
        eligible=eligible&&!aperture;
        bool refresh=false;
        if(eligible&&s.taps){
            refresh=s.fill||cache[slot].x!=m;
            if(refresh)cache[slot]=int2(m,0);
        }
        float3 scale=B.xyz*(4*A.w*B.w/(M_PI_F*m*m));
        for(int y=0;y<m;y++)for(int x=0;x<m;x++){
            float3 d=A.xyz-p;d.xz+=(2*(float2(x,y)+.5f)/m-1)*float2(A.w,B.w);
            float t=.999999f;if(s.taps&&(aperture?freshAperture(s,fs,tree,p,d,j,t,audit):retained(s,fs,tree,p,d,j,t,true,eligible,refresh,cache+(eligible?slot+1+y*m+x:0),history+(s.audit&&eligible?slot+1+y*m+x:0),audit))!=-1)continue;
            float r=dot(d,d);float3 value=scale*(abs(d[k])*d.y/(r*r));
            if(TIER>=13&&s.family&&l==s.key){
                // Even when the flux rule selects two taps, each quadrant has one.
                float4 mask=float4(int4(0,1,2,3)==int(2*x>=m)+2*int(2*y>=m));
                float4 v=mask*(4*A.w*B.w/(M_PI_F*m*m))*(abs(d[k])*d.y/(r*r));
                if(d[k]>0)sub1+=v;else sub0+=v;
            }else e[d[k]>0]+=value;
        }
    }
    float4 admission=TIER>=13?admitted(s,p):float4(1);
    for(int h=0;h<2;h++){
        float old=0;
        if(TIER>=13&&s.family){
            float4 v=h?sub1:sub0;parts[2*i+h]=half4(v);old=dot(admission,v);
            e[h]+=old*s.panel[2*s.key+1].xyz;
        }
        out[2*i+h]=half4(half3(min(e[h],65000.f)),half(old));
    }
}
float3 outgoing(device const half4 *field,Face f,float3 p,float3 d){
    float2 q=local(f,p);return readE(field,f,q,d[int(f.ax.x)]<0)*finishRGB(f.mat,q+f.ax.w*float2(.31f,-.17f));
}
#if MORE
// One current-frame receiver-side ray. All four corners belong to the
// actual donor chart and side. Misses are explicit, never renormalized.
struct Link { uint first; ushort stride; half u,v,r,g,b; };
static_assert(sizeof(Link)==16,"link layout");
inline Link donor(Face f,float3 p,float3 d){
    float2 q=local(f,p);
    float2 x=saturate((q-f.box.xy)/(f.box.zw-f.box.xy))*float2(f.w-1,f.h-1);
    int2 i=min(int2(x),int2(f.w-2,f.h-2));float2 a=x-float2(i);
    uint b=2*(f.base+i.x+f.w*i.y)+uint(d[int(f.ax.x)]<0);
    float3 c=finishRGB(f.mat,q+f.ax.w*float2(.31f,-.17f));
    return Link{b,ushort(2*f.w),half(a.x),half(a.y),half(c.x),half(c.y),half(c.z)};
}
kernel void onward(constant Params &s [[buffer(0)]],device const half4 *drive [[buffer(3)]],
                   device const Link *links [[buffer(12)]],device const half4 *prev [[buffer(13)]],
                   device half4 *next [[buffer(14)]],uint i [[thread_position_in_grid]]){
    if(i>=uint(2*s.sites))return;
    float3 e=0;
    for(int h=0;h<s.bounce;h++){
        Link a=links[i*s.bounce+h];if(!a.stride)continue;
        uint b=a.first,c=b+a.stride;
        float3 x=mix(float3(prev[b].xyz),float3(prev[b+2].xyz),float(a.u));
        float3 y=mix(float3(prev[c].xyz),float3(prev[c+2].xyz),float(a.u));
        e+=mix(x,y,float(a.v))*float3(a.r,a.g,a.b);
    }
    // Jacobi iteration starts at direct. Adding the original drive once
    // per iteration counts each path length once in the final result.
    next[i]=half4(half3(min(float3(drive[i].xyz)+e/s.bounce,65000.f)),drive[i].w);
}

#endif
kernel void exchange(COMMON,
#if MORE
device Link *links [[buffer(12)]],
#endif
device int *history [[buffer(11)]],device int2 *cache [[buffer(9)]],device atomic_uint *audit [[buffer(10)]],device const half4 *src [[buffer(3)]],device half4 *dst [[buffer(4)]],device const uint *owner [[buffer(5)]],uint i [[thread_position_in_grid]]){
    if(i>=uint(2*s.sites))return;
    int j=owner[i/2];Face f=fs[j];int a=i/2-f.base;
    float3 p=pos(f,(float2(a%f.w,a/f.w)+.001f)/(float2(f.w,f.h)-.998f)),e=0;
    for(int h=0;h<s.bounce;h++){
        float r=(h+.5f)/s.bounce,phi=h*2.39996323f;
        float3 d;d[int(f.ax.x)]=(i&1?1:-1)*sqrt(1-r);
        d[int(f.ax.y)]=sqrt(r)*cos(phi);d[int(f.ax.z)]=sqrt(r)*sin(phi);
        float t=1e5f;int id=retained(s,fs,tree,p,d,j,t,false,true,false,cache+(s.keep?i*s.bounce+h:0),history+(s.audit&&s.keep?i*s.bounce+h:0),audit);
        if(id>=0&&id!=s.mirror)e+=outgoing(src,fs[id],p+t*d,d);
#if MORE
        links[i*s.bounce+h]=(id>=0&&id!=s.mirror)?donor(fs[id],p+t*d,d):Link{};
#endif
    }
    dst[i]=half4(half3(float3(src[i].xyz)+e/s.bounce),src[i].w);
}
float3 normalAt(int i,int lon){
    float a=2*M_PI_F*(i%lon)/lon,b=M_PI_F*((i/lon)*2.f/lon-.5f);
    return float3(cos(a)*cos(b),sin(b),sin(a)*cos(b));
}
kernel void bronze(COMMON,device const half4 *field [[buffer(4)]],device half4 *colors [[buffer(6)]],uint i [[thread_position_in_grid]]){
    int size=s.lon*(1+s.lon/2);if(i>=uint(2*size))return;
    float3 n=normalAt(i%size,s.lon),p=s.ball.xyz+s.ball.w*n,eye=s.cam.eye.xyz;
    if(i>=uint(size))eye.y=2*s.water.x-eye.y;
    float3 d=normalize(p-eye),m=reflect(d,n),L=0;
    if(dot(d,n)<.02f){
        float t=1e5f;int id=hit(s,fs,tree,p,m,-2,t,false);
        if(id>=0&&id!=s.mirror)L=outgoing(field,fs[id],p+t*m,m);
        if(m.y>0)for(int l=0;l<s.lights;l++){
            float4 A=s.panel[2*l],B=s.panel[2*l+1];float h=(A.y-p.y)/m.y;
            if(h<=0||h>=t)continue;
            float2 gap=float2(A.w,B.w)-abs(p.xz+h*m.xz-A.xz);
            float2 v=smoothstep(-.032f*h/max(.1f,m.y),.032f*h/max(.1f,m.y),gap);
            L+=B.xyz*v.x*v.y;
        }
        L*=mix(s.F.xyz,float3(1),pow(saturate(1+dot(n,d)),5.f));
    }
    colors[i]=half4(half3(L),1);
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
#if GLINTS
// Clip a chord of the normalized tangent disk by a + b*y >= 0.
inline void restrictChord(float a,float b,thread float &lo,thread float &hi){
    if(b>0)lo=max(lo,-a/b);
    else if(b<0)hi=min(hi,-a/b);
    else if(a<0)hi=lo;
}
// For D = m + radius*(x*u + y*w), panel admission at height H is
// D.y > 0 and -b*D.y <= g*D.y + H*D.xz <= b*D.y.
// Integrate admitted chord length. Trace a physical blocker ray inside
// each surviving chord. Blockers can still split it between samples.
float3 panelChords(constant Params &s,device const Face *fs,device const Node *tree,
                   float3 p,float3 n,float3 d,float3 m,float3 u,float3 w){
    constexpr int strips=16;
    constexpr float radius=.032010927f; // tan(.032)
    if(m.y<=-radius)return 0;
    float3 total=0;
    float3 slope=radius*w;
    for(int l=0;l<s.lights;l++){
        float4 A=s.panel[2*l],B=s.panel[2*l+1];
        float H=A.y-p.y;float2 g=p.xz-A.xz,b=float2(A.w,B.w);
        if(H<=0||any(abs(g*m.y+H*m.xz)>b*(abs(m.y)+radius)+radius*(abs(g)+H)))continue;
        float2 grad=g*slope.y+H*slope.xz;
        float3 sum=0;float area=0;
        for(int i=0;i<strips;i++){
            float x=(2.f*i+1)/strips-1;
            float r=sqrt(1-x*x),lo=-r,hi=r;area+=2*r;
            float3 base=m+(radius*x)*u;
            restrictChord(base.y,slope.y,lo,hi);
            restrictChord(dot(n,base),dot(n,slope),lo,hi);
            float2 a=g*base.y+H*base.xz;
            for(int k=0;k<2;k++){
                restrictChord(b[k]*base.y-a[k],b[k]*slope.y-grad[k],lo,hi);
                restrictChord(b[k]*base.y+a[k],b[k]*slope.y+grad[k],lo,hi);
            }
            if(hi<=lo)continue;
            float3 h=normalize(base+mix(lo,hi,(i&1)?.7f:.3f)*slope);
            if(h.y<=0)continue;
            float limit=H/h.y;
            if(hit(s,fs,tree,p,h,-2,limit,true)!=-1)continue;
            float mu=max(0.f,dot(h,n)),f=1-sqrt(max(0.f,(1-dot(d,h))*.5f));
            sum+=(hi-lo)*mix(s.F.xyz,float3(1),f*f*f*f*f)*(mu/max(1e-9f,max(-dot(n,d),mu)));
        }
        total+=B.xyz*(sum/area);
    }
    return total;
}
#endif
// Resolve directional discontinuities at the actual pixel. A conservative
// cone test keeps the extra finite-emitter samples local to possible glints.
float3 curved(constant Params &s,device const Face *fs,device const Node *tree,device const half4 *field,float3 eye,float3 ray){
    float3 d=normalize(ray),v=eye-s.ball.xyz;
    float t=-dot(v,d);float3 q=v+t*d;
    float3 n=normalize(q-sqrt(max(0.f,s.ball.w*s.ball.w-dot(q,q)))*d);
    float3 p=s.ball.xyz+s.ball.w*n,m=reflect(d,n);
    float3 u=normalize(cross(m,abs(m.y)<.98f?float3(0,1,0):float3(1,0,0))),w=cross(m,u);
#if GLINTS
    float3 L=panelChords(s,fs,tree,p,n,d,m,u,w);
    int env=1,N=0;
#else
    bool possible=false;
    for(int l=0;l<s.lights&&m.y>-.033f;l++){
        float4 A=s.panel[2*l],B=s.panel[2*l+1];float H=A.y-p.y;float2 g=p.xz-A.xz,b=float2(A.w,B.w);
        possible|=H>0&&all(abs(g*m.y+H*m.xz)<=b*(abs(m.y)+.033f)+.033f*(abs(g)+H));
    }
    float3 L=0;
    int env=(TIER==12||TIER==14)?5:1,N=possible?((TIER==12||TIER==14)?48:12):0;
#endif
    for(int j=0;j<env+N;j++){
        bool panel=j>=env;int k=panel?j-env:j,M=panel?N:env;
        float a=k*2.39996323f,r=M==1?0:.032f*sqrt((k+.5f)/M);
        float3 h=normalize(m+r*(cos(a)*u+sin(a)*w));
        float b=dot(h,n);if(b<=0)continue;
        float g=1-sqrt(max(0.f,(1-dot(d,h))*.5f));
        float3 weight=mix(s.F.xyz,float3(1),g*g*g*g*g)*(b/(M*max(-dot(n,d),b)));
        if(!panel){
            float limit=1e5f;int id=hit(s,fs,tree,p,h,-2,limit,false);
            if(TIER==16&&id==s.mirror){
                float3 landing=p+limit*h;landing.y=s.water.x;
                float mu=abs(h.y),eta=1.333f*1.333f,beta=sqrt(eta-1+mu*mu);
                float a=(mu-beta)/(mu+beta),c=(eta*mu-beta)/(eta*mu+beta);
                weight*=.5f*(a*a+c*c);h.y=-h.y;limit=1e5f;
                id=hit(s,fs,tree,landing,h,s.mirror,limit,false);
                if(h.y>0)for(int l=0;l<s.lights;l++){
                    float4 A=s.panel[2*l],B=s.panel[2*l+1];float t=(A.y-landing.y)/h.y;
                    if(t>0&&t<limit&&all(abs(landing.xz+t*h.xz-A.xz)<=float2(A.w,B.w)))L+=weight*B.xyz;
                }
                if(id>=0&&id!=s.mirror)L+=weight*outgoing(field,fs[id],landing+limit*h,h);
            }else if(id>=0&&id!=s.mirror)L+=weight*outgoing(field,fs[id],p+limit*h,h);
        }else if(h.y>0)for(int l=0;l<s.lights;l++){
            float4 A=s.panel[2*l],B=s.panel[2*l+1];float limit=(A.y-p.y)/h.y;
            if(limit>0&&all(abs(p.xz+limit*h.xz-A.xz)<=float2(A.w,B.w))&&hit(s,fs,tree,p,h,-2,limit,true)==-1)L+=weight*B.xyz;
        }
    }
    return L;
}
float4 bilinear(device const half4 *v,int b,int stride,float2 t){
    return mix(mix(float4(v[b]),float4(v[b+2]),t.x),mix(float4(v[b+stride]),float4(v[b+stride+2]),t.x),t.y);
}
float3 corrected(constant Params &s,device const half4 *field,device const half4 *parts,Face f,float3 p,float2 q,bool plus){
    float2 x=saturate((q-f.box.xy)/(f.box.zw-f.box.xy))*float2(f.w-1,f.h-1);
    int2 i=min(int2(x),int2(f.w-2,f.h-2));float2 t=x-float2(i);
    int b=2*(f.base+i.x+f.w*i.y)+int(plus);
    float4 e=bilinear(field,b,2*f.w,t);
    if(!s.family)return e.xyz;
    float4 weights=bilinear(parts,b,2*f.w,t);
    return e.xyz+s.panel[2*s.key+1].xyz*(dot(admitted(s,p),weights)-e.w);
}
struct Output {
    half4 display [[color(0)]];
#if LINEAR
    float4 radiance [[color(1)]];
#endif
};
fragment Output shade(Raster v [[stage_in]],COMMON,device const half4 *parts [[buffer(8)]],device const half4 *field [[buffer(4)]]){
    float3 eye=s.cam.eye.xyz;if(v.fold)eye.y=2*s.water.x-eye.y;
    float3 d=v.p-eye,L=v.color;
    if(v.id>=0&&v.id!=s.mirror){
        Face f=fs[v.id];float2 q=local(f,v.p);
        L=finishRGB(f.mat,q+f.ax.w*float2(.31f,-.17f));
        if(TIER>0){
            bool plus=d[int(f.ax.x)]<0;float3 E=readE(field,f,q,plus);
            if(TIER>=13)E=corrected(s,field,parts,f,v.p,q,plus);
            L*=max(E,0.f);
        }
    }else if(v.id==-2&&TIER<5)L=s.F.xyz;
    if(v.id==-2&&TIER>=9)L=curved(s,fs,tree,field,eye,d);
    if(v.fold){
        float mu=abs(normalize(d).y),e=1.333f*1.333f,b=sqrt(e-1+mu*mu);
        float a=(mu-b)/(mu+b),c=(e*mu-b)/(e*mu+b);
        L*=.5f*(a*a+c*c);
    }
    float3 x=pow(1.65f*L,float3(1.24f));
    Output out;
    out.display=half4(half3(pow(x/(.74f+x),float3(1.f/2.2f))),1);
#if LINEAR
    out.radiance=float4(L,1);
#endif
    return out;
}
