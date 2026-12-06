// A cube bin indexes a conservative set of possible blockers, never sampled
// depth or lighting. The clear test and one-edge cap depend on the actual eye.
struct ApertureTriangle { float4 x,y,z; };

kernel void apertureBuild(uint3 work [[thread_position_in_grid]],uint3 group [[threads_per_threadgroup]],
 constant Frame &a [[buffer(0)]], device const Vertex *v [[buffer(1)]],
 device const uint *ix [[buffer(2)]],constant float4 &offset [[buffer(3)]],
 constant uint &base [[buffer(4)]],device uint *table [[buffer(5)]]){
    uint2 id=work.yz;uint lane=work.x;
    uint t=base+id.x;
    float3 x=float3(v[ix[id.x*3]].p)+offset.xyz;
    float3 y=float3(v[ix[id.x*3+1]].p)+offset.xyz;
    float3 z=float3(v[ix[id.x*3+2]].p)+offset.xyz;
    device ApertureTriangle *tri=reinterpret_cast<device ApertureTriangle *>(table+AP_TILES*(AP_LIMIT+1));
    if(!id.y&&!lane)tri[t]={float4(x,offset.w),float4(y,0),float4(z,0)};
    float r=a.lampOptions[id.y].w;
    if(r<=0)return;
    float3 centre=a.light[id.y].xyz;
    // A blocking point lies at (1-u)*(centre+q)+u*origin, |q| <= r.
    // Subtracting (1-u)*q therefore puts it on the centre-to-origin ray.
    // The enlarged bounds enclose that point even for receivers near the lamp.
    float3 lo=min(x,min(y,z))-centre,hi=max(x,max(y,z))-centre;
    r+=2e-6f*(1+length(centre)+length(lo)+length(hi));
    lo-=r;hi+=r;
    for(uint face=0;face<6;face++){
        uint k=face>>1,u=(k+1)%3,w=(k+2)%3;
        float nearZ=face&1?-hi[k]:lo[k],farZ=face&1?-lo[k]:hi[k];
        if(farZ<=0)continue;
        float2 l=float2(lo[u],lo[w]),h=float2(hi[u],hi[w]);
        float2 low=select(l/farZ,l/max(nearZ,1e-20f),l<0);
        float2 high=select(h/farZ,h/max(nearZ,1e-20f),h>0);
        if(any(low>1.00001f)||any(high< -1.00001f))continue;
        uint2 begin=uint2(clamp((low+.99999f)*(AP_SIDE*.5f),0.f,float(AP_SIDE-1)));
        uint2 end=uint2(clamp((high+1.00001f)*(AP_SIDE*.5f),0.f,float(AP_SIDE-1)));
        float orientation=face&1?-1.f:1.f;
        float3 depth=orientation*(float3(x[k],y[k],z[k])-centre[k]);
        float3 U=float3(x[u],y[u],z[u])-centre[u],V=float3(x[w],y[w],z[w])-centre[w];
        // Cooperate on large projected boxes. Every angular bin sees the
        // same candidate set. Overflow still declines the entire shortcut.
        uint width=1+end.x-begin.x,area=width*(1+end.y-begin.y);
        for(uint pos=lane;pos<area;pos+=group.x){
            uint i=begin.x+pos%width,j=begin.y+pos/width;
            // Test all four side planes against the actual triangle plus
            // the source ball. An angular box alone ignores xyz correlation.
            float2 a=float2(i,j)*(2.f/AP_SIDE)-1,b=a+2.f/AP_SIDE;
            float2 ra=r*sqrt(1+a*a),rb=r*sqrt(1+b*b);
            if(all(U-a.x*depth < -ra.x)||all(V-a.y*depth < -ra.y)||
               all(U-b.x*depth > rb.x)||all(V-b.y*depth > rb.y))continue;
            uint cell=((id.y*6+face)*AP_SIDE+j)*AP_SIDE+i;
            uint n=atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(table)+cell,1,memory_order_relaxed);
            if(n<AP_LIMIT)table[AP_TILES+cell*AP_LIMIT+n]=t;
        }
    }
}

// Integrate w dOmega on k.w >= c, n.w >= 0. Stokes reduces this to
// half the vector arc integral w cross dw on the small and great circles.
// Use atan2 at tangency. The returned moment is divided by pi*sin(radius)^2.
inline float3 apertureMoment(float3 k,float s,float c,float3 n){
    float a=clamp(dot(n,k),-1.f,1.f);
    if(a>=s)return k;
    if(a<=-s)return 0;
    float y=sqrt(max(0.f,s*s-a*a));
    float h=atan2(y,-a*c),t=y/c,u=t*t;
    // The transverse term atan(t)-t/(1+t^2) cancels through first
    // order. Evaluate its series on the admitted interval t<0.128.
    float transverse=t*u*(2.f/3.f+u*(-4.f/5.f+u*(6.f/7.f-u*(8.f/9.f))));
    return ((h*s*s+a*atan(t))*k+transverse*(n-a*k))*(invPi/(s*s));
}

// Return zero for uncertainty, one for clear, two for one opaque edge,
// three for complete blockage. The exact geometric classification is at
// the displaced segment origin. Only the one-edge material integral uses
// a parallel clipping plane through the undisplaced shading point.
inline uint apertureShape(BeamReader g,uint light,float3 origin,float3 centre,float r,thread float3 &clip){
    float3 D=origin-centre,t=abs(D);
    uint k=t.x>=max(t.y,t.z)?0:t.y>=t.z?1:2;
    uint2 ij=uint2(min((1+float2(D[(k+1)%3],D[(k+2)%3])/t[k])*(AP_SIDE*.5f),float(AP_SIDE-1)));
    uint cell=((light*6+2*k+uint(D[k]<0))*AP_SIDE+ij.y)*AP_SIDE+ij.x;
    uint count=g.atlas[cell];
#ifdef BEAM_CHECK
    // Sample receiver-light pairs. Overflow samples inspect the retained
    // append prefix only. These categories overlap and do not imply ownership.
    uint hash=as_type<uint>(origin.x)*747796405u+as_type<uint>(origin.y)*2891336453u+as_type<uint>(origin.z);
    if((hash>>22)==0){
        device const ApertureTriangle *records=reinterpret_cast<device const ApertureTriangle *>(g.atlas+AP_TILES*(AP_LIMIT+1));
        uint base=count>AP_LIMIT?38:33;
        atomic_fetch_add_explicit(g.audit+base,1,memory_order_relaxed);
        atomic_fetch_add_explicit(g.audit+base+1,count,memory_order_relaxed);
        for(uint j=0;j<min(count,uint(AP_LIMIT));j++){
            ApertureTriangle f=records[g.atlas[AP_TILES+cell*AP_LIMIT+j]];
            float3 a=f.x.xyz-origin,b=f.y.xyz-origin,c=f.z.xyz-origin;
            float3 n=cross(b-a,c-a);
            atomic_fetch_add_explicit(g.audit+base+2,1,memory_order_relaxed);
            if(min(dot(D,a),min(dot(D,b),dot(D,c)))>0)
                atomic_fetch_add_explicit(g.audit+base+3,1,memory_order_relaxed);
            if(abs(dot(n,a))<=.001f*length(n)&&all(min(a,min(b,c))<=.001f)&&all(max(a,max(b,c))>=-.001f))
                atomic_fetch_add_explicit(g.audit+base+4,1,memory_order_relaxed);
        }
    }
#endif
    if(count>AP_LIMIT){
#ifdef BEAM_CHECK
        atomic_fetch_add_explicit(g.audit+19,1,memory_order_relaxed);
#endif
        return 0;
    }
    device const ApertureTriangle *tri=reinterpret_cast<device const ApertureTriangle *>(g.atlas+AP_TILES*(AP_LIMIT+1));
    uint shape=1;bool covered=false;
    float pad=1e-6f*(1+length(origin)+length(centre));
    float3 lo=min(origin,centre-r)-pad,hi=max(origin,centre+r)+pad;
    for(uint j=0;j<count;j++){
        ApertureTriangle f=tri[g.atlas[AP_TILES+cell*AP_LIMIT+j]];
        if(any(max(f.x.xyz,max(f.y.xyz,f.z.xyz))<lo)||any(min(f.x.xyz,min(f.y.xyz,f.z.xyz))>hi))continue;
        float3 x=f.x.xyz-origin,y=f.y.xyz-origin,z=f.z.xyz-origin;
        float3 U=y-x,V=z-x,n=cross(U,V);
        float m=length(n),area=length(U)*length(V);
        if(!(m>1e-5f*area))return 0;
        float h=dot(n,x),s=h<0?-1.f:1.f;
        float e=pad*m+4e-7f*area*(length(x)+length(D));
        float beyond=s*dot(n,-D-x);
        if(abs(h)>e&&beyond< -r*m-e)continue;
        float3 A=s*cross(x,y),B=s*cross(y,z),C=s*cross(z,x);
        float3 sizes=float3(length(A),length(B),length(C));
        float3 v=float3(dot(A,-D),dot(B,-D),dot(C,-D));
        float bound=length(x)+length(y)+length(z);
        float margin=pad*bound*(bound+length(D));
        if(abs(h)>e&&any(v< -r*sizes-margin))continue;
        if(!(f.x.w>0&&abs(h)>e+.0002f*m&&beyond>e+(r+.0004f)*m))return 0;
        bool3 full=v>r*sizes+margin;
        if(all(full)){covered=true;continue;}
        if(shape!=1||uint(full.x)+uint(full.y)+uint(full.z)!=2)return 0;
        float3 edge=!full.x?A:!full.y?B:C;
        if(length(edge)<=1e-6f*bound*bound)return 0;
        clip=-normalize(edge);shape=2;
    }
    return covered?3:shape;
}
