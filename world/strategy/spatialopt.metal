// Spatial support for the actual World rule. Each sign is valid over a
// continuous launch box and the corresponding moving sphere endpoint.
// These are discrete-law moments. No interpolation of binary classifications.
struct SpatialLaw {
    uint4 state; // complete gather, guard count, guarded faces, references
    float4 guard[4];
    uint face[SP_MAX];
    uint clear[SP_N],openIf[SP_N],dark[SP_N],hinge[SP_N];
    float4 moment[6];
};
// CUT
// Combine different near-contact faces into a sufficient condition on
// the receiver. Each plane can bind translated, noncoplanar geometry.
// For |b|<=B, n.b>=g.b-|n-g|.B. Strengthening never loses a prior term.
inline bool spGuard(device SpatialLaw &c,float3 n,float t,float3 B){
#if SP_GUARD
    for(uint j=0;j<c.state.y;j++){
        float4 g=c.guard[j];
        if(dot(n,g.xyz)<.995f)continue;
        float need=max(g.w,t+dot(abs(n-g.xyz),B));
        if(need>=dot(abs(g.xyz),B))continue;
        c.guard[j].w=need;return true;
    }
    if(c.state.y<4&&t<dot(abs(n),B)){
        uint j=c.state.y;c.guard[j]=float4(n,t);c.state.y=j+1;return true;
    }
#endif
    return false;
}
inline void spGather(device float4 *b,uint2 tid,float3 C,float r){
    uint top=as_type<uint>(b[0].w),end=as_type<uint>(b[1].w),base=as_type<uint>(b[0].x);
    device const float4 *p=b+2*end;
    device DomainCell &cell=reinterpret_cast<device DomainCell*>(b+base+2*tiles)[tid.y*tiles+tid.x];
    device SpatialLaw &c=cell.law;
    c.state=0;
    if(cell.n==11||cell.n==12||r<=0)return;
    if(!cell.n){c.state.x=2;return;}
    float3 o=b[base+2*tid.x].xyz,B=b[base+2*tid.x+1].xyz,D=C-o,x=o;
    float d=length(D),pad=6e-6f*(1+length(o)+d+length(B));
    float span=length(B)+.00031f+pad;
    if(!(d-span>r*1.1f+.001f&&abs(D.z)>span&&span<.19f*d))return;
    float3 l=D-r-pad,h=D+r+pad;
    uint resume=0,stop=end,i=top,visited=0;
    while(true){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;x=o;continue;}
        if(++visited>4096)return;
        float4 low=b[2*i],high=b[2*i+1];
        uint next=as_type<uint>(low.w),ptr=as_type<uint>(high.w);
        if(!domainBox(low.xyz-x-B-pad,high.xyz-x+B+pad,l,h)){i=next;continue;}
        if(ptr&0x80000000u){
            float4 shift=p[ptr&0x7fffffffu];x=o-shift.xyz;
            resume=next;i=as_type<uint>(shift.w);stop=as_type<uint>(b[2*i].w);continue;
        }
        ++i;
        if(!ptr||(ptr&0x40000000u))continue; // descend contour wrappers
        device const float4 *v=p+ptr;
        float eps=pad+4e-6f*length(x);
        float3 A=v[0].xyz-x,e=v[1].xyz-v[0].xyz,f=v[2].xyz-v[0].xyz;
        float3 n=cross(e,f);float L=length(n);
        if(!(L>1e-7f*length(e)*length(f)))return;
        n/=L;float t=dot(n,A),u=dot(abs(n),B)+eps,z=dot(n,D-A);
        if((t>u&&z< -r-eps)||(t< -u&&z>r+eps))continue;
        if(abs(t)>u&&!domainCompileFace(v,x,D,B,r,eps))continue;
        if(c.state.w==SP_MAX)return;
        bool cond=false;
        if(abs(t)<=u&&abs(z)>r+eps){
            float s=z>0?1.f:-1.f;
            cond=spGuard(c,n*s,t*s+eps,B);
        }
        c.state.z+=uint(cond);
        uint a=c.state.w;c.face[a]=ptr|(cond?0x80000000u:0);c.state.w=a+1;
    }
    c.state.x=1;
}
// A sphere endpoint in the local frame is (-cos(phi),sin(phi)*azimuth),
// phi=asin(sin(theta)*d/r)-theta. Half-angle expressions avoid the
// subtraction of nearly equal tangent discriminants.
inline float2 spAngles(float u,float v){
    float c=1/(1+sqrt(1-v*v)),q=v*v*c;
    float z=sqrt(max(0.f,(1-u)*(2-(1+u)*q)*c));
    float s=sqrt(u*(2-u*q)*c);
    return float2(atan2(s,z),atan2(s*v,1-u*q));
}
// SP_RING_OPS
inline float4 spEndpoint(float3 D,float3 B,float r,uint j,float pad){
    float d=length(D),w=length(B)+.00031f+pad;
    float3 k=D/d;
    float s=copysign(1.f,k.z),h=-1/(s+k.z),b=k.x*k.y*h;
    float3 X=float3(1+s*k.x*k.x*h,s*b,-s*k.x),Y=float3(b,s+k.y*k.y*h,-k.y);
    float3 t=emitterRule[j];
    float2 a=spAngles(t.x,r/d),lo=spAngles(t.x,r/(d+w)),hi=spAngles(t.x,r/(d-w));
    float f=a.x-a.y;
    // On either fixed hemisphere the frame is a rotation by normalized
    // (1+s*k.z,-s*k.y,s*k.x,0), up to a fixed reflection. Bound both
    // monotone angle terms independently and pad float reconstruction.
    float error=1.415f*(2*w/(2*d-w))+dot(max(abs(a-lo),abs(hi-a)),float2(1));
#if SP_RING
    error=1.415f*(2*w/(2*d-w))+spRingError(j,f,r/(d+w),r/(d-w));
#endif
    return float4(D+r*(sin(f)*(t.y*X+t.z*Y)-cos(f)*k),error*r+4*pad);
}
struct SpResult {bool possible,conditional,blocked,joined;uint edge;};
// Bound signed incidence under moving receiver and moving endpoint.
// Unknown orientation is represented as both possible signs.
inline void spTest(device const float4 *p,uint ref,float3 x,float3 B,float4 point,float pad,
                   thread SpResult &s){
    bool guard=(ref>>31)!=0;
    device const float4 *v=p+(ref&0x7fffffffu);
    float3 A=v[0].xyz-x,E=point.xyz;
    float eps=pad+4e-6f*length(x),h=point.w;
    float3 n=normalize(cross(v[1].xyz-v[0].xyz,v[2].xyz-v[0].xyz));
    float a=dot(n,A),b=dot(n,E-A),u=dot(abs(n),B)+eps,w=h+eps;
    bool plus=a>=-u&&b>=-w,minus=a<=u&&b<=w;
    if(!(plus||minus))return;
    bool fwd=a>u+.0002f&&b>w+.0004f,rev=a< -u-.0002f&&b< -w-.0004f;
    bool inside=fwd||rev;
    uint weak=0,key=0,count=as_type<uint>(v[0].w);
    for(uint i=0;i<count;i++){
        uint j=i+1==count?0:i+1;
        float3 e=v[j].xyz-v[i].xyz,q=cross(A,e);
        float t=dot(q,E),len=length(e);
        float bound=dot(B,abs(cross(E-A,e)))+h*(length(q)+length(B)*len)
                 +eps*(length(q)+(length(A)+len+length(B))*(length(E)+h+length(B)));
        bool pos=t>bound,neg=t< -bound;
        plus&=!neg;minus&=!pos;
        if(!(plus||minus))return;
        if(inside&&!(fwd?pos:neg)){weak++;key=as_type<uint>(v[count+i].x)^uint(rev);}
        A=v[j].xyz-x;
    }
    s.possible=true;if(!guard)s.conditional=true;
    if(inside&&!weak)s.blocked=true;
#if SP_HINGE
    if(inside&&weak==1&&key>1){
        // Opposite signs of one identical moving edge, all other signs
        // and both depth intervals robust. Their union blocks the family.
        if(s.edge==(key^1u)){s.blocked=true;s.joined=true;}
        s.edge=key;
    }
#endif
}
kernel void spatialBands(constant Frame &a [[buffer(0)]],device float4 *b [[buffer(1)]],
    uint3 tid [[threadgroup_position_in_grid]],uint lane [[thread_index_in_simdgroup]]){
    uint base=as_type<uint>(b[0].x),end=as_type<uint>(b[1].w);
    device const float4 *p=b+2*end;
    device DomainCell &cell=reinterpret_cast<device DomainCell*>(b+base+2*tiles)[tid.y*tiles+tid.x];
    device SpatialLaw &c=cell.law;
    if(!c.state.x)return;
    float3 o=b[base+2*tid.x].xyz,B=b[base+2*tid.x+1].xyz;
    float3 D=a.light[tid.y].xyz-o;
    float r=a.lampOptions[tid.y].w,pad=6e-6f*(1+length(o)+length(D)+length(B));
    float4 m=0,n=0,h=0,k=0,r0=0,r1=0;
    uint bit=1u<<lane;
    for(uint first=0;first<SP_N;first+=SP_BATCH){
        float4 ep[SP_BATCH];SpResult z[SP_BATCH]={};
        for(uint l=0;l<SP_BATCH;l++)ep[l]=spEndpoint(D,B,r,(first+l)*32+lane,pad);
        for(uint i=0;i<c.state.w;i++){
            uint f=c.face[i],group=as_type<uint>(p[(f&0x7fffffffu)+1].w);
            float3 x=o-p[group].xyz;
            for(uint l=0;l<SP_BATCH;l++)if(!z[l].blocked)spTest(p,f,x,B,ep[l],pad,z[l]);
        }
        for(uint l=0;l<SP_BATCH;l++){
            uint i=first+l;SpResult s=z[l];
            uint dark=simd_or(s.blocked?bit:0),hinge=simd_or(s.joined?bit:0);
            uint clear=simd_or(!s.possible?bit:0),open=simd_or(!s.conditional?bit:0);
            if(!lane){c.clear[i]=clear;c.openIf[i]=open;c.dark[i]=dark;c.hinge[i]=hinge;}
            float3 t=emitterRule[i*32+lane];float2 u=sqrt(t.x)*t.yz;
            float4 v=float4(1,u,t.x),q=float4(u.x*u.x-u.y*u.y,2*u.x*u.y,0,0);
            float4 extra=float4(t.x*u,t.x*t.x*u);
#if SP_RING
            spRingMom(i*32+lane,v,q,extra);
#endif
            if(!s.possible){m+=v;n+=q;r0+=extra;}
            if(!s.conditional){h+=v;k+=q;r1+=extra;}
        }
    }
    float4 a0=simd_sum(m),a1=simd_sum(n),b0=simd_sum(h),b1=simd_sum(k);
    float4 c0=simd_sum(r0),c1=simd_sum(r1);
    if(!lane){c.moment[4]=c0;c.moment[5]=c1;c.moment[0]=a0;c.moment[1]=a1;c.moment[2]=b0;c.moment[3]=b1;}
}
