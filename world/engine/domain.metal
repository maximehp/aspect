#if SOURCE_METHOD>=44 && SOURCE_METHOD<=46
#define PERSISTENT_LAWS 1
#endif
// Preserve legacy arithmetic for paired comparisons. Short edges lose
// information when formed by crossing two nearly parallel launch vectors.
#if SOURCE_METHOD==34 || SOURCE_METHOD==35 || SOURCE_METHOD==36 || defined(PERSISTENT_LAWS) || SOURCE_METHOD==43
#define STABLE_EDGE 1
#endif
#if defined(STABLE_EDGE) || defined(TEST_LOCAL_EDGES)
#define STABLE_COEFFICIENTS 1
#endif

// Binary visibility only. A convex leaf contributes the intersection of
// its remaining inward halfspaces. A four-input truth table accumulates the
// union. Evaluate this aperture on any endpoint of this same finite light.
struct DomainMask {
    float3 edge[4];
    uint size,truth;
};
inline bool domainBox(float3 lo,float3 hi,float3 l,float3 h){
    // Find a single u in [0,1] satisfying u*l <= hi and u*h >= lo
    // on all axes. l,h bound all displacement vectors to source points.
    float3 u=hi/select(l,float3(1),l==0),v=lo/select(h,float3(1),h==0);
    float3 lower=max(select(float3(0),u,l<0),select(float3(0),v,h>0));
    float3 upper=min(select(float3(1),u,l>0),select(float3(1),v,h<0));
    return !any(((l==0)&(hi<0))|((h==0)&(lo>0)))&&
           max(lower.x,max(lower.y,lower.z))<=min(upper.x,min(upper.y,upper.z));
}
inline uint domainFace(device const float4 *p,float3 o,float3 D,float r,float pad,thread DomainMask &m){
    uint n=as_type<uint>(p[0].w);
#ifdef STABLE_COEFFICIENTS
    float3 x=p[0].xyz-o,y;
    float3 a=cross(p[1].xyz-p[0].xyz,p[2].xyz-p[0].xyz);
#else
    float3 x=p[0].xyz-o,y=p[1].xyz-o,z=p[2].xyz-o;
    float3 a=cross(y-x,z-x);
#endif
    float len=length(a),h=dot(a,x),s=h<0?-1.f:1.f;
    if(!(len>0))return 0;
    float far=s*dot(a,D-x);
    if(abs(h)>pad*len&&far<-(r+pad)*len)return 1;
    uint start=m.size,count=start;
    uint bits=65535;
    for(uint i=0;i<n;i++){
        y=p[i+1==n?0:i+1].xyz-o;
#ifdef STABLE_COEFFICIENTS
        float3 edge=s*cross(x,p[i+1==n?0:i+1].xyz-p[i].xyz);float size=length(edge);
#else
        float3 edge=s*cross(x,y);float size=length(edge);
#endif
        float t=dot(edge,D),eps=pad*(size+(length(x)+length(y))*length(D));
        if(abs(h)>pad*len&&t < -r*size-eps)return 1;
        if(t<=r*size+eps){
            if(count<4&&size>0){
                m.edge[count]=edge/size;
                bits&=count==0?0xaaaa:count==1?0xcccc:count==2?0xf0f0:0xff00;
            }else count=5;
            count++;
        }
        x=y;
    }
    if(abs(h)<=(.0002f+pad)*len||far<=(r+.0004f+pad)*len)return 0;
    if(count==start)return 3;
    if(count>4)return 0;
    if(count==start+1&&start==1){
        float3 u=m.edge[0],v=m.edge[1];
        if(dot(D,u+v)>r*length(u+v)+pad)return 3;
        // Everywhere one predicate dominates. Discard the buried rim.
        float d=dot(D,u-v),b=r*length(u-v)+pad;
        if(abs(d)>b||all(u==v)){if(d<0)m.edge[0]=v;return 1;}
    }
    m.size=count;m.truth|=bits;return 1;
}
inline uint domainFind(BeamReader g,float3 o,float3 D,float r,thread DomainMask &m){
    device const float4 *b=reinterpret_cast<device const float4 *>(g.atlas);
    uint top=as_type<uint>(b[0].w),end=as_type<uint>(b[1].w);
    device const float4 *p=b+2*end;
    float pad=2e-6f*(1+length(o)+length(D));
    float3 x=o,l=D-r-pad,h=D+r+pad;
    uint resume=0,stop=end,i=top,visited=0;
    bool failed=false;
    while(true){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;x=o;continue;}
        if(++visited>384)return 0;
        float4 low=b[2*i],high=b[2*i+1];
        uint next=as_type<uint>(low.w),ptr=as_type<uint>(high.w);
        if(!domainBox(low.xyz-x-pad,high.xyz-x+pad,l,h)){i=next;continue;}
        if(ptr&0x80000000u){
            float4 shift=p[ptr&0x7fffffffu];x=o-shift.xyz;
            resume=next;i=as_type<uint>(shift.w);stop=as_type<uint>(b[2*i].w);continue;
        }
        if(ptr){
            uint state=domainFace(p+ptr,x,D,r,pad,m);
            if(state==3)return 3;
            if(!state)failed=true;
        }
        ++i;
    }
    return failed?0:m.size?2:1;
}
inline bool domainDark(thread const DomainMask &m,float3 seg){
    uint bits=uint(dot(m.edge[0],seg)>=0)+2*uint(dot(m.edge[1],seg)>=0)+
              4*uint(dot(m.edge[2],seg)>=0)+8*uint(dot(m.edge[3],seg)>=0);
    return (m.truth>>bits)&1;
}
// For a fixed polar radius, intersect an endpoint circle with the
// complement of one blocking halfspace. Return its surviving fraction
// and map a uniform azimuth to that arc. Endpoint bias is included.
inline float2 domainInterval(SourceCap a,float3 edge,float z,float s,float t){
    float2 slope=float2(dot(edge,a.X),dot(edge,a.Y));
    float height=dot(edge,.0003f*a.N-t*z*a.k),span=t*s*length(slope);
    if(height<=-span)return 0;
    if(height>=span)return float2(0,1);
    float halfWidth=acos(clamp(-height/span,-1.f,1.f))*(.5f*invPi);
    float start=fract(atan2(-slope.y,-slope.x)*(.5f*invPi)-halfWidth);
    return float2(start,2*halfWidth);
}
#if SOURCE_METHOD==35 || defined(TEST_ARCS)
// Invert the total visible length on one near-endpoint circle. Each
// inequality emits at most two toggles. Adjacent equal events enclose
// zero measure. The mask handles overlaps without double counting.

inline float generalArc(SourceCap a,thread const DomainMask &m,float q,float t,float u,thread float3 &w){
    float z=1-q,s=sqrt(q*(2-q));
    float cut[9];uint flip[9],n=0,bits=0;
    for(uint i=0;i<m.size;i++){
        float2 v=domainInterval(a,m.edge[i],z,s,t);
#if SOURCE_METHOD==35
        // A tangency can create or destroy an entire narrow interval.
        // Negative mass requests an ordinary hardware sample at this ring.
        float3 edge=m.edge[i];
        float h=dot(edge,.0003f*a.N-t*z*a.k);
        float span=t*s*length(float2(dot(edge,a.X),dot(edge,a.Y)));
        if(abs(abs(h)-span)<=2e-6f*(t+.0003f))return -1;
#endif
        uint bit=1u<<i;
        if(v.y<=0){bits|=bit;continue;}
        if(v.y>=1)continue;
        float end=v.x+v.y;
        if(end<1)bits|=bit; // blocked just before zero
        for(uint k=0;k<2;k++){
            float x=k?fract(end):v.x;
            uint j=n++;
            while(j>0&&cut[j-1]>x){cut[j]=cut[j-1];flip[j]=flip[j-1];j--;}
            cut[j]=x;flip[j]=bit;
        }
    }
#if SOURCE_METHOD==35
    if(n){
        if(cut[0]+1-cut[n-1]<=2e-6f)return -1;
        for(uint j=1;j<n;j++)if(cut[j]-cut[j-1]<=2e-6f)return -1;
    }
#endif
    cut[n]=1;flip[n]=0;
    float start=0,mass=0;uint open=0;
    for(uint j=0;j<=n;j++){
        if(((m.truth>>bits)&1)==0){mass+=cut[j]-start;open|=1u<<j;}
        bits^=flip[j];start=cut[j];
    }
    if(mass<=0)return 0;
    float v=u*mass,phi=0;
    start=0;
    for(uint j=0;j<=n;j++){
        if((open>>j)&1){
            float len=cut[j]-start;
            if(len>0){
                phi=start+min(v,len);
                if(v<len)break;
                v-=len;
            }
        }
        start=cut[j];
    }
    phi*=2*M_PI_F;
    w=z*a.k+s*(cos(phi)*a.X+sin(phi)*a.Y);
    return mass;
}
#endif
#if SOURCE_METHOD==36 || defined(PERSISTENT_LAWS)
// One conditional draw from a disjoint set of azimuth spans. The
// returned weight is the fraction of the complete endpoint circle.
inline float bandDraw(SourceCap a,float z,float s,float u,thread const float *cut,
                      uint n,uint spans,float mass,thread float3 &w){
    if(mass<=0)return 0;
    float v=u*mass,phi=0,start=0;
    for(uint j=0;j<=n;j++){
        float len=cut[j]-start;
        if(((spans>>j)&1)&&len>0){
            phi=start+min(v,len);
            if(v<len)break;
            v-=len;
        }
        start=cut[j];
    }
    phi*=2*M_PI_F;
    w=z*a.k+s*(cos(phi)*a.X+sin(phi)*a.Y);
    return mass;
}
// Sweep both sides of an empirical uncertainty band for each moving
// line. At most sixteen events. Where any predicate is uncertain, the
// whole interval belongs to hardware, once even at overlapping seams.
inline float2 splitArc(SourceCap a,thread const DomainMask &m,float q,float t,float u,
                       thread float3 &w,thread float3 &test){
    float z=1-q,s=sqrt(q*(2-q)),eps=2e-6f*(t+.0003f);
    float cut[17];uint flip[17],n=0,bits=0;
    for(uint i=0;i<m.size;i++){
        float3 e=m.edge[i];
        float2 slope=float2(dot(e,a.X),dot(e,a.Y));
        float h=dot(e,.0003f*a.N-t*z*a.k),span=t*s*length(slope);
        float mid=atan2(-slope.y,-slope.x)*(.5f*invPi);
        for(uint k=0;k<2;k++){
            uint bit=1u<<(i+4*k);
            float height=h+(k?eps:-eps);
            if(height<=-span){bits|=bit;continue;}
            if(height>=span)continue;
            float halfWidth=acos(clamp(-height/span,-1.f,1.f))*(.5f*invPi);
            float begin=fract(mid-halfWidth),end=begin+2*halfWidth;
            if(end<1)bits|=bit;
            for(uint b=0;b<2;b++){
                float x=b?fract(end):begin;
                uint j=n++;
                while(j>0&&cut[j-1]>x){cut[j]=cut[j-1];flip[j]=flip[j-1];j--;}
                cut[j]=x;flip[j]=bit;
            }
        }
    }
    cut[n]=1;flip[n]=0;
    uint open=0,unknown=0;float start=0,clearMass=0,rayMass=0;
    for(uint j=0;j<=n;j++){
        float len=cut[j]-start;
        if((bits&15)!=(bits>>4)){unknown|=1u<<j;rayMass+=len;}
        else if(((m.truth>>(bits&15))&1)==0){open|=1u<<j;clearMass+=len;}
        start=cut[j];bits^=flip[j];
    }
    float x=bandDraw(a,z,s,u,cut,n,open,clearMass,w);
    float y=bandDraw(a,z,s,fract(u+.41421356f),cut,n,unknown,rayMass,test);
    return float2(x,y);
}
inline bool bandClear(instance_acceleration_structure scene,float3 origin,float3 seg){
    float len=length(seg);
    if(len<=.0006f)return true;
    intersector<triangle_data,instancing> pick;
    pick.assume_geometry_type(geometry_type::triangle);
    pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
    return pick.intersect(ray(origin,seg/len,.0002f,len-.0004f),scene,255).type==intersection_type::none;
}
#endif
inline float domainArc(SourceCap a,thread const DomainMask &m,float q,float t,float u,thread float3 &w){
    float z=1-q,s=sqrt(q*(2-q));
    float2 A=domainInterval(a,m.edge[0],z,s,t);
    float mass=A.y,v=u*mass;
    if(m.size==2){
        // Express B relative to A's start. Its wrap and main intervals
        // are disjoint. Intersect both with A and invert their joint CDF.
        float2 B=domainInterval(a,m.edge[1],z,s,t);
        float start=fract(B.x-A.x),end=start+B.y;
        float left=min(A.y,max(0.f,end-1));
        mass=left+max(0.f,min(A.y,end)-start);
        v=u*mass;if(v>=left)v+=start-left;
    }
    if(mass<=0)return 0;
    float phi=(A.x+v)*(2*M_PI_F);
    w=z*a.k+s*(cos(phi)*a.X+sin(phi)*a.Y);
    return mass;
}
#if SOURCE_METHOD>=23
#if (SOURCE_METHOD>=30 && SOURCE_METHOD<=36) || SOURCE_METHOD==42 || defined(PERSISTENT_LAWS)
#define CONTOUR 1
#endif
#include "domain_tile.metal"
#endif
#ifdef STABLE_EDGE
// Resolve a sampled binary decision. A normalized plane within two
// microradians of this segment is too marginal to suppress traversal.
// This empirical filter does not bound analytic moments or remapped arcs.
// Zero requests hardware. Three means blocked. Other values are clear.
inline uint sampleSupport(uint shape,thread const DomainMask &m,float3 seg){
    if(shape==1||shape==3||!m.size)return shape;
    float4 v=float4(dot(m.edge[0],seg),dot(m.edge[1],seg),
                    dot(m.edge[2],seg),dot(m.edge[3],seg));
    if(any((abs(v)<=2e-6f*length(seg))&(uint4(0,1,2,3)<m.size)))return 0;
    uint bits=uint(v.x>=0)+2*uint(v.y>=0)+4*uint(v.z>=0)+8*uint(v.w>=0);
    // A retained blocker in an unresolved law (shape zero) certifies
    // darkness only. Passing it still needs a complete hardware query.
    return ((m.truth>>bits)&1u)?3u:shape;
}
#endif
// collective begin
#if defined(ARC_MODE)||defined(ARC_CLEAR)
#include "collective.metal"
#endif
// collective end
// policy begin
#ifdef OPTICAL_POLICY
#include "policy.metal"
#endif
// policy end
inline float3 domainResponse(instance_acceleration_structure scene,ARC_READER g,SourceCap a,float radius,uint light){
    DomainMask m={};
    float3 D=a.d-.0003f*a.N;
#if SOURCE_METHOD>=23
    uint shape=a.inside?0:domainRead(g,light,a.origin,D,radius,m);
#else
    uint shape=a.inside?0:domainFind(g,a.origin,D,radius,m);
#endif
    bool smooth=!a.inside&&a.aa>=.12f&&a.r2<.016f*a.d2&&a.r2>1e-8f*a.d2&&
        a.dist>radius+.002f&&dot(a.N,a.d)>radius&&a.nv>.08f&&
        sign(dot(a.plane,a.V))*dot(a.plane,a.d)>radius*length(a.plane);
    bool strip=shape==2&&m.size==2&&m.truth==0xeeee&&
        dot(m.edge[0]+m.edge[1],a.d)<-radius*length(m.edge[0]+m.edge[1]);
    // Instrumentation hook.
    if(shape==3)return 0;
    if(smooth&&(shape==1
#if SOURCE_METHOD!=22
       ||(shape==2&&(m.size==1||strip))
#endif
       )){
        float s=radius/a.dist,c=1-a.cap;
        float3 moment=shape==1?a.k:apertureMoment(a.k,s,c,-m.edge[0]);
        if(strip)moment-=apertureMoment(a.k,s,c,m.edge[1]);
        float projected=dot(a.N,moment);
        // Keep the exact endpoint path for very narrow differences.
        if(projected>.002f){
            float3 w=normalize(moment);
            return sourceBRDF(a,w)*(.5f*(1+c)*projected/max(1e-8f,dot(a.N,w)));
        }
    }
// collective begin
#ifdef ARC_CLEAR
// policy begin
#ifdef OPTICAL_POLICY
    if(g.primaryClear){
        bool bounded=false;
#if REDUCE_MATERIAL
        // Do not spend a coefficient enclosure on tiny quotas or masks
        // that retain the existing conditioned angular sampler.
        if(shape!=2&&EMITTER_COUNT>=16&&a.nv>.04f)
            bounded=arcBound(a,radius,OPTICAL_POLICY==2?.0025f:.02f);
        if(bounded&&shape==1)return (1-.5f*a.cap)*sourceBRDF(a,a.k);
#if OPTICAL_POLICY!=2 && EMITTER_COUNT>=64
        if(shape==2&&!a.inside&&a.nv>.04f&&dot(a.N,a.d)>radius&&
           sign(dot(a.plane,a.V))*dot(a.plane,a.d)>radius*length(a.plane)&&
           a.cap<.11f*a.aa*max(.06f,1+dot(a.k,a.V)))return policyWarp(scene,a,m);
#endif
#endif
        if(!shape)return policyResidual(scene,g,a,radius,m,bounded,light);
    }
#else
// policy end
    float3 clearResult;
    if(g.primaryClear&&shape==1&&clearIntegral(a,radius,clearResult))return clearResult;
// policy begin
#endif
// policy end
#endif
#ifdef ARC_MODE
    if(g.arcPrimary&&admitArc(a,radius,shape)){
#if ARC_MODE==4
        return integrateVisible<false>(scene,a,m,ARC_RINGS,0);
#else
        if(enqueueArc(g,a,m,light))return 0;
#endif
    }
#endif
// collective end
#if SOURCE_METHOD==32
    if(!shape&&EMITTER_COUNT>8){
        // A dark or variable pilot may be a thin aperture. Spend the
        // entire count there. Shrink only after four strictly positive,
        // nearly equal returns. Missed narrow dark slivers remain a risk.
        float3 lo=INFINITY,hi=0;
        for(uint i=0;i<4;i++){
            float3 v=sourceSample(scene,g,false,a,sourceSite(i,4,sourceHash(sourceHash(light)+37u)));
            lo=min(lo,v);hi=max(hi,v);
        }
        if(any(lo>0)&&all(hi-lo<=.08f*hi)){
            uint n=max(4u,(uint(EMITTER_COUNT)+7u)/8u);
            float3 fast=0;
            for(uint j=0;j<n;j++){
                float t=(j+.5f)/float(n);float3 uv=emitterRule[j];
                fast+=sourceDisk(scene,a,t,sqrt(t)*(uv.y*a.X+uv.z*a.Y));
            }
            return fast/float(n);
        }
    }
#endif
#if SOURCE_METHOD==33
    DomainMask core={};
    device const float4 *atlas=reinterpret_cast<device const float4 *>(g.atlas);
    device const float4 *p=atlas+2*as_type<uint>(atlas[1].w);
    uint prior=0;
#endif
    float3 sum=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){
        float3 rule=emitterRule[j];
#if SOURCE_METHOD==33
        if(!shape)rule=emitterRule[rimOrder[j]];
#endif
        float3 w;
        float3 seg=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        float weight=1;
#ifdef STABLE_EDGE
        bool remap=false;
#if SOURCE_METHOD==35 || SOURCE_METHOD==36 || defined(PERSISTENT_LAWS)
        remap=shape==2;
#elif SOURCE_METHOD==34
        remap=shape==2&&(m.size==1||(m.size==2&&m.truth==0xeeee));
#endif
        uint answer=remap?shape:sampleSupport(shape,m,seg);
        if(answer==3)continue;
        if(!answer){
#else
        if(!shape){
#if SOURCE_METHOD>=24
            // The surviving union proves blockage only. Unmodeled faces
            // still get the same complete hardware query elsewhere.
            if(m.size&&domainDark(m,seg))continue;
#endif
#endif
            if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
            float len=length(seg);
            if(len>.0006f){
                intersector<triangle_data,instancing> pick;
                pick.assume_geometry_type(geometry_type::triangle);
                pick.force_opacity(forced_opacity::opaque);
                pick.accept_any_intersection(true);
#if SOURCE_METHOD==33
                bool known=core.size&&domainDark(core,seg);
                if(known)continue;
                auto hit=pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
                if(hit.type!=intersection_type::none){
                    uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                    uint tri=g.b[batch].first/3+hit.primitive_id;
                    uint key=as_type<uint>(p[as_type<uint>(p[0].x)+tri/4][tri%4]);
                    if(key&&key!=prior){
                        prior=key;
                        float3 x=a.origin-g.b[batch].d.offset.xyz;
                        DomainMask next={};
                        float pad=2e-6f*(1+length(x)+length(D));
                        uint state=domainFace(p+key,x,D,radius,pad,next);
                        if(state==3)return 0;
                        if(state==1&&next.size)core=next;
                    }
                    continue;
                }
#else
                if(pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)continue;
#endif
            }
        }else if(shape==2){
#if SOURCE_METHOD==22 || SOURCE_METHOD==31 || SOURCE_METHOD==32 || SOURCE_METHOD==33 || SOURCE_METHOD==34 || SOURCE_METHOD==35 || SOURCE_METHOD==36 || defined(PERSISTENT_LAWS) || SOURCE_METHOD==42
#ifdef STABLE_EDGE
            if(remap){
#else
#if SOURCE_METHOD==35 || defined(TEST_ARCS)
            if(m.size>0){
#else
            if(m.size==1||(m.size==2&&m.truth==0xeeee)){
#endif
#endif
                float q=rule.x*a.cap;
                float t=a.dist*(1-q)-sqrt(max(0.f,a.r2-a.d2*q*(2-q)));
                float u=fract((j+.5f)*.61803398875f);
#if SOURCE_METHOD==36 || defined(PERSISTENT_LAWS)
                bool simple=m.size==1||(m.size==2&&m.truth==0xeeee);
                if(simple){
                    weight=domainArc(a,m,q,t,u,w);
#ifdef PERSISTENT_LAWS
                    // Nearly coincident roots can leave positive mass
                    // mapped outside support. Test the actual segment.
                    if(weight>0){
                        float3 v=t*w-.0003f*a.N;
                        if(sampleSupport(2,m,v)!=2&&!bandClear(scene,a.origin,v))weight=0;
                    }
#endif
                }
                else{
                    float3 test=0;
                    float2 masses=splitArc(a,m,q,t,u,w,test);
                    if(masses.y>0&&bandClear(scene,a.origin,t*test-.0003f*a.N))
                        sum+=masses.y*sourceBRDF(a,test);
                    weight=masses.x;
                    if(weight>0){
                        float3 v=t*w-.0003f*a.N;
                        if(sampleSupport(2,m,v)!=2&&!bandClear(scene,a.origin,v))weight=0;
                    }
                }
#elif SOURCE_METHOD==35 || defined(TEST_ARCS)
                bool simple=m.size==1||(m.size==2&&m.truth==0xeeee);
                weight=simple?domainArc(a,m,q,t,u,w):generalArc(a,m,q,t,u,w);
#if SOURCE_METHOD==35
                if(!simple&&(weight<0||(weight>0&&sampleSupport(2,m,t*w-.0003f*a.N)!=2))){
                    sum+=sourceDisk(scene,a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y));
                    continue;
                }
#endif
#else
                weight=domainArc(a,m,q,t,u,w);
#endif
                if(weight<=0)continue;
            }
#ifndef STABLE_EDGE
            else
#endif
#endif
#ifndef STABLE_EDGE
            if(domainDark(m,seg))continue;
#endif
        }
        sum+=weight*sourceBRDF(a,w);
    }
    return sum/float(EMITTER_COUNT);
}
