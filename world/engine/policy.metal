// Optional receiver policy for opaque finite packets. The hardware hit
// proposes a face only. It never supplies visibility to another receiver.
#define USE_WITNESS (OPTICAL_POLICY==3 || OPTICAL_POLICY==6)
#define REDUCE_MATERIAL (OPTICAL_POLICY==1 || OPTICAL_POLICY==2 || OPTICAL_POLICY==4 || OPTICAL_POLICY==6)

// A selected patch blocks where every retained affine inequality is
// positive. An empty list means no witness; a negative count covers all.
struct ShadowCut {float4 x,y;int count;};
inline bool shadowContains(ShadowCut c,float3 s){
    return c.count<0||(c.count>0&&dot(c.x.xyz,s)>c.x.w&&
                       (c.count==1||dot(c.y.xyz,s)>c.y.w));
}

// Outside the sphere, its first intersection is on the visible cap.
// For endpoint center-relative Y, |Y|=r and k.Y <= -r*r/d.
// Maximize n.Y on this cap, including the boundary circle. Use
// homogeneous normals to allow sums of constraints on different faces.
inline float capSupport(float3 n,SourceCap a,float r){
    float h=r/a.dist,x=dot(n,a.k),l=length(n);
    return r*(x<=-h*l?l:-h*x+sqrt(max(0.f,1-h*h))*length(n-x*a.k));
}
inline float minGap(float4 p,SourceCap a,float r){
    float3 D=a.d-.0003f*a.N;
    return dot(p.xyz,D)-p.w-capSupport(-p.xyz,a,r);
}
inline bool keepCut(thread ShadowCut &c,float4 p,SourceCap a,float r){
    if(minGap(p,a,r)>0)return true;
    if(minGap(-p,a,r)>=0||c.count==2)return false;
    if(c.count++==0)c.x=p;else c.y=p;
    return true;
}

// The first active lane traces one point on the visible source. All
// active lanes independently project that same indexed convex patch.
// Moving batch translations come from the current hit table.
inline uint2 proposal(instance_acceleration_structure scene,BeamReader g,SourceCap a,uint site){
    uint2 key=0;
    if(simd_is_first()){
        float3 rule=emitterRule[site],w;
        float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        float len=length(s);
        if(len>.0006f){
            intersector<triangle_data,instancing> pick;
            pick.assume_geometry_type(geometry_type::triangle);
            pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
            auto hit=pick.intersect(ray(a.origin,s/len,.0002f,len-.0004f),scene,255);
            if(hit.type!=intersection_type::none){
                uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                uint tri=g.b[batch].first/3+hit.primitive_id;
                device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
                device const float4 *p=b+2*as_type<uint>(b[1].w);
                key=uint2(as_type<uint>(p[as_type<uint>(p[0].x)+tri/4][tri%4]),batch);
            }
        }
    }
    return simd_broadcast_first(key);
}
inline ShadowCut shadowCut(BeamReader g,SourceCap a,float r,uint2 key){
    ShadowCut c={},none={};
    if(!key.x)return none;
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=b+2*as_type<uint>(b[1].w)+key.x;
    uint n=as_type<uint>(p[0].w);
    if(n<3||n>16)return none;
    float3 o=a.origin-g.b[key.y].d.offset.xyz;
    float3 u=p[0].xyz-o,e=p[1].xyz-p[0].xyz,f=p[2].xyz-p[0].xyz;
    float3 N=cross(e,f);
    float area=length(N);
    if(!(area>1e-5f*length(e)*length(f)))return none;
    N/=area;
    float side=dot(N,u)<0?-1.f:1.f;
    N*=side;
    float h=dot(N,u);
    // Empirical floating margin. Decline uncertain launches. This does
    // not replace the paired replay against actual hardware decisions.
    float pad=8e-6f*(1+length(o)+length(a.origin)+length(u)+a.dist)+.001f*r;
    if(!(h>.0002f+pad)||!keepCut(c,float4(N,h+.0004f+pad),a,r))return none;
    for(uint i=0;i<n;i++){
        float3 v=p[(i+1)%n].xyz-p[i].xyz;
        u=p[i].xyz-o;
        float3 w=side*cross(u,v);
        float l=length(w);
        if(!(l>0))return none;
        float margin=pad*(1+length(v)*(a.dist+r)/l);
        if(!keepCut(c,float4(w/l,margin),a,r))return none;
    }
    if(!c.count)c.count=-1;
    return c;
}
inline bool mergeCuts(thread ShadowCut &b,thread ShadowCut &c,SourceCap a,float r){
    if(b.count<0||c.count<0)return true;
    if(b.count!=1||c.count!=1)return false;
    // A positive sum precludes both inequalities failing. Dominance
    // removes a buried boundary even when the union remains incomplete.
    if(minGap(b.x+c.x,a,r)>0)return true;
    if(minGap(b.x-c.x,a,r)>0)c.count=0;
    else if(minGap(c.x-b.x,a,r)>0)b.count=0;
    return false;
}

#if POLICY_TILE
// A single hardware proposal for the entire receiver box. Eliminate
// inactive inequalities before any consumer reads the patch. cap·Y<=h
// includes every front endpoint Y relative to C for every eye in the
// box, expanded for the displaced ray start and rounding near tangency.
inline float tileMax(float3 n,float3 axis,float h,float r){
    float v=dot(n,axis),l=length(n);
    return r*(v<=h*l?l:h*v+sqrt(max(0.f,1-h*h))*length(n-v*axis));
}
kernel void proposeCells(constant Frame &a [[buffer(0)]],device float4 *b [[buffer(1)]],
                         instance_acceleration_structure scene [[buffer(2)]],
                         device const uint *starts [[buffer(3)]],device const HitBatch *hits [[buffer(4)]],
                         uint2 tid [[thread_position_in_grid]]){
    uint base=as_type<uint>(b[0].x);
    device DomainCell &cell=reinterpret_cast<device DomainCell*>(b+base+2*tiles)[tid.y*tiles+tid.x];
    cell.proposal=0;
    if(cell.n!=13)return;
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    uint links=as_type<uint>(p[0].x);
    if(!links)return;
    float3 X=b[base+2*tid.x].xyz,B=b[base+2*tid.x+1].xyz;
    float3 D=a.light[tid.y].xyz-X;
    float r=a.lampOptions[tid.y].w,d=length(D),size=length(B);
    if(r<=0||d<=r+size+.001f)return;
    float3 axis=D/d;
    intersector<triangle_data,instancing> pick;
    pick.assume_geometry_type(geometry_type::triangle);
    pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
    auto hit=pick.intersect(ray(X,axis,.00035f,d-r-.0004f),scene,255);
    if(hit.type==intersection_type::none)return;
    uint batch=starts[hit.instance_id]+hit.geometry_id;
    uint tri=hits[batch].first/3+hit.primitive_id;
    uint ptr=as_type<uint>(p[links+tri/4][tri%4]);
    if(!ptr)return;
    p+=ptr;
    uint n=as_type<uint>(p[0].w);
    if(n<3||n>64)return;
    float3 o=X-hits[batch].d.offset.xyz,u=p[0].xyz-o;
    float3 e=p[1].xyz-p[0].xyz,f=p[2].xyz-p[0].xyz,N=cross(e,f);
    float area=length(N);
    if(!(area>1e-5f*length(e)*length(f)))return;
    N/=area;
    float side=dot(N,u)<0?-1.f:1.f;
    N*=side;
    float pad=8e-6f*(1+length(o)+length(X)+length(u)+d+size)+.001f*r;
    if(dot(N,u)-dot(abs(N),B)<=.0002f+pad)return;
    float hi=min(1.f,(size+.0003f+pad-r)/d+.002f);
    uint2 cuts=0;uint count=0;
    float back=dot(N,D-u)-.0004f-pad;
    if(back+tileMax(N,axis,hi,r)<=0)return;
    if(back<=tileMax(-N,axis,hi,r))cuts[count++]=0;
    for(uint i=0;i<n;i++){
        u=p[i].xyz-o;e=p[(i+1)%n].xyz-p[i].xyz;
        float3 w=side*cross(u,e);
        float err=dot(B,abs(cross(D-u,e)))+r*size*length(e)
                 +pad*(length(w)+(d+r+size)*length(e));
        float v=dot(w,D);
        if(v+tileMax(w,axis,hi,r)<=err)return;
        if(v-tileMax(-w,axis,hi,r)<=err){
            if(count==2)return;
            cuts[count++]=i+1;
        }
    }
    cell.proposal=uint4(ptr,batch,count|(side<0?4u:0u),cuts.x|(cuts.y<<8));
}
inline ShadowCut readProposal(BeamReader g,SourceCap a,float radius,uint light){
    ShadowCut c={},none={};
    if(!g.domainId||a.inside)return none;
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    uint base=as_type<uint>(b[0].x),i=g.domainId-1;
    device const DomainCell &cell=reinterpret_cast<device const DomainCell*>(b+base+2*tiles)[light*tiles+i];
    uint4 key=cell.proposal;
    if(!key.x||any(abs(a.origin-b[base+2*i].xyz)>b[base+2*i+1].xyz))return none;
    device const float4 *p=b+2*as_type<uint>(b[1].w)+key.x;
    float3 o=a.origin-g.b[key.y].d.offset.xyz;
    float side=(key.z&4)?-1.f:1.f;
    float pad=8e-6f*(1+length(o)+length(a.origin)+length(p[0].xyz-o)+a.dist)+.001f*radius;
    for(uint j=0;j<(key.z&3);j++){
        uint edge=(key.w>>(8*j))&255;
        float4 cut;
        if(!edge){
            float3 n=side*normalize(cross(p[1].xyz-p[0].xyz,p[2].xyz-p[0].xyz));
            cut=float4(n,dot(n,p[0].xyz-o)+.0004f+pad);
        }else{
            uint t=edge-1,n=as_type<uint>(p[0].w);
            float3 e=p[edge%n].xyz-p[t].xyz,w=side*cross(p[t].xyz-o,e);
            float l=length(w);
            if(!(l>0))return none;
            cut=float4(w/l,pad*(1+length(e)*(a.dist+radius)/l));
        }
        if(!keepCut(c,cut,a,radius))return none;
    }
    if(!c.count)c.count=-1;
    return c;
}
#endif

// Conditional importance control on a complete known mask. Use the
// same uncertain bands, representatives and displaced endpoints as
// the earlier Warp32 comparison. Keep it out of the strict profile.
inline float3 policyWarp(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m){
    float3 sum=0;
    for(uint j=0;j<32;j++){
        float x=M_PI_F*((j+.5f)/32),q=.5f*a.cap*(1-cos(x));
        float t=a.dist*(1-q)-sqrt(max(0.f,a.r2-a.d2*q*(2-q)));
        float3 w,test;
        float2 mass=splitArc(a,m,q,t,fract((j+.5f)*.61803398875f),w,test);
        mass*=.5f*M_PI_F*sin(x);
        if(mass.x>0){
            float3 s=t*w-.0003f*a.N;
            if(sampleSupport(2,m,s)==2||bandClear(scene,a.origin,s))sum+=mass.x*sourceBRDF(a,w);
        }
        if(mass.y>0&&bandClear(scene,a.origin,t*test-.0003f*a.N))sum+=mass.y*sourceBRDF(a,test);
    }
    return sum/32;
}

inline float3 policyResidual(instance_acceleration_structure scene,BeamReader g,SourceCap a,
                              float radius,thread const DomainMask &m,bool bounded,uint light){
    ShadowCut b={},c={};
#if POLICY_TILE
    b=readProposal(g,a,radius,light);
    if(b.count<0)return 0;
#endif
#if USE_WITNESS && EMITTER_COUNT>=32
    device const float4 *atlas=reinterpret_cast<device const float4*>(g.atlas);
    if(!a.inside&&as_type<uint>(atlas[2*as_type<uint>(atlas[1].w)].x)&&simd_sum(1u)>=8){
        uint2 first=proposal(scene,g,a,0);
        b=shadowCut(g,a,radius,first);
        if(b.count<0)return 0;
        // Ask again only for a sufficiently large surviving cohort
        // with a useful first boundary. The two-probe control ignores
        // this test. Aim the next proposal at the other side of the cut.
        bool more=OPTICAL_POLICY==6||(EMITTER_COUNT>=64&&simd_sum(uint(b.count>0))>=8);
        if(more){
            uint site=EMITTER_COUNT-1;
            if(b.count>0){
                float best=INFINITY;
                for(uint i=0;i<4;i++){
                    uint j=EMITTER_COUNT-1-i;
                    float3 rule=emitterRule[j],w;
                    float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
                    float gap=dot(b.x.xyz,s)-b.x.w;
                    if(b.count==2)gap=min(gap,dot(b.y.xyz,s)-b.y.w);
                    if(gap<best){best=gap;site=j;}
                }
            }
            uint2 second=proposal(scene,g,a,site);
            if(any(first!=second))c=shadowCut(g,a,radius,second);
            if(mergeCuts(b,c,a,radius))return 0;
        }
    }
#endif
    float3 sum=0;
    float cosine=0;
    float3 D=a.d-.0003f*a.N;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){
        float3 rule=emitterRule[j],w;
        float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
        if(shadowContains(b,s)||shadowContains(c,s))continue;
#ifdef POLICY_WALK
        uint state=walkSupport(0,m,s,D,radius);
#else
        uint state=m.size?sampleSupport(0,m,s):0;
#endif
        if(state==3)continue;
        if(!state&&!bandClear(scene,a.origin,s))continue;
        if(bounded)cosine+=saturate(dot(a.N,w));
        else sum+=sourceBRDF(a,w);
    }
    if(bounded)sum=sourceBRDF(a,a.k)*(cosine/dot(a.N,a.k));
    return sum/float(EMITTER_COUNT);
}
