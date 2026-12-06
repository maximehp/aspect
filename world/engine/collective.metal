#ifdef ARC_CLEAR
// Conditional coefficient envelope on a fixed visible subset of one
// spherical source. All quantities are nonnegative on the admitted
// exterior hemisphere. Floating-point evaluation has no interval rounding.
inline float2 arcRange(float u,float c,float s){
    float v=s*sqrt(max(0.f,1-u*u));
    return float2(u<=-c?-1:u*c-v,u>=c?1:u*c+v);
}
inline bool arcBound(SourceCap a,float r,float relative){
    if(a.inside||a.aa<=0||a.aa>1||dot(a.N,a.d)<=r||
       sign(dot(a.plane,a.V))*dot(a.plane,a.d)<=r*length(a.plane)||
       any(a.diffuse<0)||any(a.f0<0)||any(a.f0>1))return false;
    float c=1-a.cap,s=sqrt(a.cap*(2-a.cap));
    float2 nl=arcRange(dot(a.N,a.k),c,s);
    float2 t=1+arcRange(dot(a.V,a.k),c,s);
    if(nl.x<=1e-5f||t.x<=1e-5f)return false;
    float2 nh=saturate((dot(a.N,a.V)+nl)*rsqrt(2*t.yx));
    float2 den=nh*nh*(a.aa-1)+1;
    float2 D=a.aa/max(den*den,1e-12f);
    float2 G=.5f/max(nl*a.gv+a.nv*sqrt(nl*nl*(1-a.aa)+a.aa),1e-7f);
    float2 h=1-saturate(sqrt(.5f*t));
    float2 h5=h*h*h*h*h;
    float3 low=a.f0+(1-a.f0)*h5.y,high=a.f0+(1-a.f0)*h5.x;
    float3 lower=(1-high)*a.diffuse+D.x*G.y*low;
    float3 upper=(1-low)*a.diffuse+D.y*G.x*high;
    return all(upper-lower<=relative*lower);
}

inline bool clearIntegral(SourceCap a,float radius,thread float3 &result){
    if(a.inside||a.nv<=.04f||dot(a.N,a.d)<=radius||
       sign(dot(a.plane,a.V))*dot(a.plane,a.d)<=radius*length(a.plane))return false;
#if ARC_CLEAR==1
    // Range encloses the BRDF coefficient on the admitted full cap.
    // Integrate its projected cosine analytically.
    if(!arcBound(a,radius,.02f))return false;
    result=(1-.5f*a.cap)*sourceBRDF(a,a.k);
#else
    // This lobe-width gate is heuristic. The positive rule matches
    // polynomials through degree two on the uniform spherical cap.
    if(a.cap>=.11f*a.aa*max(.06f,1+dot(a.k,a.V)))return false;
    float q=(2.f/3)*a.cap,s=sqrt(q*(2-q));
    float3 v=(1-q)*a.k,x=s*a.X,y=s*a.Y;
    result=.25f*sourceBRDF(a,a.k)+.1875f*(sourceBRDF(a,v+x)+sourceBRDF(a,v-x)+
                                          sourceBRDF(a,v+y)+sourceBRDF(a,v-y));
#endif
    return true;
}
#endif
#ifdef ARC_MODE
// Opt-in opaque packet path. One linked list per visible camera sample.
// Reserve one slot per eligible light. No cross-pixel reconstruction.
struct ArcJob {
    SourceCap a;
    DomainMask mask;
    uint light,previous;
    uint2 pixel;
    float4 base;
};
static_assert(sizeof(ArcJob)<=320,"host job stride allowance");
constant uint noArc=0xffffffffu;

inline bool admitArc(SourceCap a,float radius,uint shape){
    return shape==2&&!a.inside&&dot(a.N,a.d)>radius&&a.nv>.04f&&
        sign(dot(a.plane,a.V))*dot(a.plane,a.d)>radius*length(a.plane)&&
        a.cap<.11f*a.aa*max(.06f,1+dot(a.k,a.V));
}

// The containing clause has already tested receiver occupancy. All
// unsupported terms, capacity misses and secondary consumers stay inline.
inline bool enqueueArc(thread BeamReader &g,SourceCap a,DomainMask m,uint light){
    uint slot=atomic_fetch_add_explicit(g.arcCount,1u,memory_order_relaxed);
    if(slot>=ARC_LIMIT)return false;
    device ArcJob &job=reinterpret_cast<device ArcJob*>(g.arcStore)[slot];
    job.a=a;job.mask=m;job.light=light;job.previous=g.arcTail;
    job.pixel=uint2(noArc);g.arcTail=slot;
    return true;
}

inline void finishArc(BeamReader g,uint2 pixel,float3 L){
    device ArcJob &head=reinterpret_cast<device ArcJob*>(g.arcStore)[g.arcTail];
    head.base=float4(L,0);head.pixel=pixel;
}

// Uniform solid-angle radial midpoint rule. At each radius integrate
// the direction vector exactly over the clear angular intervals of the
// supplied Boolean mask. Evaluate the remaining material coefficient at
// their combined centroid. That approximation has no general glossy bound.
template<bool Parallel>
inline float3 integrateVisible(instance_acceleration_structure scene,SourceCap a,
                               DomainMask m,uint count,uint lane){
    float4 moment=0;
    float3 correction=0;
    for(uint j=lane;j<count;j+=Parallel?32:1){
        float q=(j+.5f)/float(count)*a.cap;
        float z=1-q,s=sqrt(q*(2-q));
        float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*q*(2-q)));
        float eps=2e-6f*(t+.0003f);
        float cut[17];uint flip[16];
        uint n=0,bits=0;
        for(uint i=0;i<m.size;i++){
            float3 e=m.edge[i];
            float2 b=float2(dot(e,a.X),dot(e,a.Y));
            float mid=atan2(-b.y,-b.x)*(.5f*invPi);
            float h=dot(e,.0003f*a.N-t*z*a.k),span=t*s*length(b);
            for(uint k=0;k<2;k++){
                uint bit=1u<<(i+4*k);
                float height=h+(k?eps:-eps);
                if(height<=-span){bits|=bit;continue;}
                if(height>=span)continue;
                float width=acos(-clamp(height/span,-1.f,1.f))*(.5f*invPi);
                float begin=fract(mid-width),end=begin+2*width;
                if(end<1)bits|=bit;
                for(uint j2=0;j2<2;j2++){
                    float v=j2?fract(end):begin;
                    uint l=n++;
                    while(l>0&&cut[l-1]>v){cut[l]=cut[l-1];flip[l]=flip[l-1];--l;}
                    cut[l]=v;flip[l]=bit;
                }
            }
        }
        cut[n]=1;
        uint opened=0,unknown=0;
        float start=0,mass=0,rayMass=0;
        float2 xy=0;
        for(uint i=0;i<=n;i++){
            float len=cut[i]-start;
            if((bits&15)!=(bits>>4)){unknown|=1u<<i;rayMass+=len;}
            else if(((m.truth>>(bits&15))&1)==0&&len>0){
                opened|=1u<<i;mass+=len;
                float l=start*(2*M_PI_F),h=cut[i]*(2*M_PI_F);
                xy+=float2(sin(h)-sin(l),cos(l)-cos(h));
            }
            start=cut[i];
            if(i<n)bits^=flip[i];
        }
        float u=fract((j+.5f)*.61803398875f);
        if(rayMass>0){
            float3 test;
            bandDraw(a,z,s,fract(u+.41421356f),cut,n,unknown,rayMass,test);
            if(bandClear(scene,a.origin,t*test-.0003f*a.N))
                correction+=rayMass*sourceBRDF(a,test);
        }
        if(mass<=0)continue;
        float3 w;
        bandDraw(a,z,s,u,cut,n,opened,mass,w);
        float3 seg=t*w-.0003f*a.N;
        if(sampleSupport(2,m,seg)!=2){
            if(bandClear(scene,a.origin,seg))correction+=mass*sourceBRDF(a,w);
            continue;
        }
        moment+=float4((s*.5f*invPi)*xy,z*mass,mass);
    }
    if(Parallel){moment=simd_sum(moment);correction=simd_sum(correction);}
    if(moment.w>0){
        float3 v=moment.x*a.X+moment.y*a.Y+moment.z*a.k;
        float3 w=normalize(v);
        correction+=sourceBRDF(a,w)*(dot(v,a.N)/max(1e-8f,dot(w,a.N)));
    }
    return correction/float(count);
}

kernel void arcSize(device uint *args [[buffer(0)]]){
    uint n=min(args[0],uint(ARC_LIMIT));
    args[1]=max(1u,n);args[2]=args[3]=1;
    args[4]=max(1u,(n+31u)/32u);args[5]=args[6]=1;
}
inline float3 weightedArc(instance_acceleration_structure scene,device const ArcJob &job,
                          constant Frame &f,uint lane){
    SourceCap a=job.a;
    float scale=2*invPi/(a.d2*(2-a.cap));
    return f.power[job.light].rgb*scale*integrateVisible<ARC_MODE!=1>(scene,a,job.mask,ARC_RINGS,lane);
}
inline void deliverArc(texture2d<float,access::write> dst,uint2 pixel,float3 L){
    float3 x=pow(1.65f*max(L,0.0f),float3(1.24f));
    dst.write(float4(pow(x/(0.74f+x),float3(1.0f/2.2f)),1),pixel);
}
// A single camera owner reaches this dispatch for each queued pixel.
// Only its final slot writes the display. All other slots belong to its list.
kernel void arcEvaluate(device const uint *count [[buffer(0)]],device const ArcJob *jobs [[buffer(1)]],
                        constant Frame &f [[buffer(2)]],instance_acceleration_structure scene [[buffer(3)]],
                        device float4 *results [[buffer(4)]],texture2d<float,access::write> dst [[texture(0)]],
                        uint tid [[thread_position_in_grid]]){
    uint i=ARC_MODE==1?tid:tid/32,lane=ARC_MODE==1?0:tid%32;
    if(i>=min(*count,uint(ARC_LIMIT)))return;
#if ARC_MODE==3
    uint2 pixel=jobs[i].pixel;
    if(pixel.x==noArc)return;
    float3 L=jobs[i].base.xyz;
    do{L+=weightedArc(scene,jobs[i],f,lane);i=jobs[i].previous;}while(i!=noArc);
    if(!lane)deliverArc(dst,pixel,L);
#else
    float3 value=weightedArc(scene,jobs[i],f,lane);
    if(!lane)results[i]=float4(value,0);
#endif
}
kernel void arcDeliver(device const uint *count [[buffer(0)]],device const ArcJob *jobs [[buffer(1)]],
                       device const float4 *results [[buffer(4)]],texture2d<float,access::write> dst [[texture(0)]],
                       uint i [[thread_position_in_grid]]){
    if(i>=min(*count,uint(ARC_LIMIT)))return;
    uint2 pixel=jobs[i].pixel;
    if(pixel.x==noArc)return;
    float3 L=jobs[i].base.xyz;
    do{L+=results[i].xyz;i=jobs[i].previous;}while(i!=noArc);
    deliverArc(dst,pixel,L);
}
#endif
