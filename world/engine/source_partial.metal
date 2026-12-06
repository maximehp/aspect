// Conditional on a short independent pilot, the control is a constant
// response times the complement of up to two occluder intervals on four
// equal-area rows. Only the control uses this approximation. Every
// residual site traces the ordinary finite segment against the full scene.
inline float2 sourceSquare(float2 v){
    if(all(v==0))return 0;
    bool x=abs(v.x)>abs(v.y);
    float r=x?v.x:v.y;
    float phi=x?(M_PI_F*.25f)*(v.y/r):M_PI_F*.5f-(M_PI_F*.25f)*(v.x/r);
    return r*float2(cos(phi),sin(phi));
}
struct SourceBands {float4 lo,hi;};
inline void sourceCut(float3 edge,SourceCap a,float scale,thread SourceBands &b){
    // Linearize the endpoint direction on the tangent disk. Ignoring
    // radial distortion and variation of the endpoint bias changes only H.
    float4 y=float4(-.75f,-.25f,.25f,.75f);
    float x=dot(edge,a.X)*scale;
    float4 z=dot(edge,a.k-.0003f/a.dist*a.N)+y*(dot(edge,a.Y)*scale);
    if(abs(x)<1e-18f)b.hi=select(b.hi,-1.f,z<0);
    else if(x>0)b.lo=max(b.lo,-z/x);
    else b.hi=min(b.hi,-z/x);
}
inline SourceBands sourceBands(BeamReader g,SourceCap a,uint j,uint batch){
    device const HitBatch &b=g.b[batch];
    float3 off=b.d.offset.xyz-a.origin;
    float3 x=float3(g.v[g.ix[j]].p)+off,y=float3(g.v[g.ix[j+1]].p)+off,z=float3(g.v[g.ix[j+2]].p)+off;
    float s=dot(x,cross(y,z))<0?-1.f:1.f;
    SourceBands result={float4(-1),float4(1)};
    float scale=sqrt(a.r2/a.d2);
    sourceCut(s*cross(x,y),a,scale,result);
    sourceCut(s*cross(y,z),a,scale,result);
    sourceCut(s*cross(z,x),a,scale,result);
    result.lo=min(1.f,result.lo);
    result.hi=max(result.lo,result.hi);
    return result;
}
// At fixed azimuth each projected triangle cuts one radial interval.
// Use a homogeneous direction k + t*tan(alpha)*azimuth. The constant
// launch displacement is approximate and lives only inside the control.
struct RadialCone { float3 u,v,z; };
inline RadialCone radialCone(BeamReader g,SourceCap a,uint j,uint batch){
    device const HitBatch &b=g.b[batch];
    float3 off=b.d.offset.xyz-a.origin;
    float3 x=float3(g.v[g.ix[j]].p)+off,y=float3(g.v[g.ix[j+1]].p)+off,z=float3(g.v[g.ix[j+2]].p)+off;
    float s=dot(x,cross(y,z))<0?-1.f:1.f;
    float3x3 E=transpose(float3x3(s*cross(x,y),s*cross(y,z),s*cross(z,x)));
    float scale=sqrt(a.r2/(a.d2-a.r2));
    return {E*a.X*scale,E*a.Y*scale,E*(a.k-.0003f/a.dist*a.N)};
}
inline float2 radialCut(RadialCone e,float2 dir,float cap){
    float3 f=e.u*dir.x+e.v*dir.y;
    float3 r=-e.z/select(f,float3(1e-24f),abs(f)<1e-24f);
    float3 lo=select(float3(0),r,f>0),hi=select(float3(1),r,f<0);
    float b=min(1.f,min(hi.x,min(hi.y,hi.z)));
    float a=max(0.f,max(lo.x,max(lo.y,lo.z)));
    if(a>=b||any((f==0)&(e.z<0)))return 0;
    float2 t=float2(a,b),u=t*t*((2-cap)/((1-cap)*(1-cap)));
    float2 d=sqrt(1+cap*u);
    return saturate(u/(d*(1+d)));
}
inline float3 radialResidual(instance_acceleration_structure scene,BeamReader g,SourceCap a,
                             uint seed,uint2 ids,uint2 batches,float3 base){
    RadialCone A=radialCone(g,a,ids.x,batches.x),B=A;
    if(ids.y!=uint(-1))B=radialCone(g,a,ids.y,batches.y);
    // Even whole-block predictions leave nonzero independent production work.
    bool full=all(A.z>sqrt(A.u*A.u+A.v*A.v))||all(B.z>sqrt(B.u*B.u+B.v*B.v));
    uint n=full?max(1u,uint(EMITTER_COUNT)/32):uint(EMITTER_COUNT);
#if SOURCE_METHOD == 15
    if(!full)n=max(4u,n/2);
#endif
    float3 total=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<n;j++){
        float2 uv=sourceSite(j,n,seed);
        float phi=uv.y*(2*M_PI_F);
        float2 dir=float2(cos(phi),sin(phi));
        float2 i=radialCut(A,dir,a.cap),h=radialCut(B,dir,a.cap);
        float overlap=max(0.f,min(i.y,h.y)-max(i.x,h.x));
        float visible=1-((i.y-i.x)+(h.y-h.x)-overlap);
        float weight=1;
#if SOURCE_METHOD == 15
        // Allocate one quarter of the mass near projected crossings.
        // Uniform support remains even for geometry absent from the pilot.
        if(visible>0&&visible<1){
            float4 ends=float4(i,h);
            float4 l=max(0.f,ends-.025f),r=min(1.f,ends+.025f);
            if(uv.x<.75f)uv.x*=4.f/3.f;
            else{
                float t=16*uv.x-12;uint b=min(uint(t),3u);
                uv.x=mix(l[b],r[b],fract(t));
            }
            weight=1/(.75f+dot(select(float4(0),.0625f/(r-l),(uv.x>=l)&(uv.x<=r)),float4(1)));
        }
#endif
        bool dark=(uv.x>=i.x&&uv.x<i.y)||(uv.x>=h.x&&uv.x<h.y);
        float3 actual=sourceDisk(scene,a,uv.x,sqrt(uv.x)*(dir.x*a.X+dir.y*a.Y));
        float3 correction=actual-(dark?float3(0):base);
        total+=visible*base+weight*correction;
    }
    return total/float(n);
}
// Inward interval. A blocker edge e requires e.(w-delta/t)>0.
// Divide by cos(theta) and use the worst shift over the entire cap.
// Even incorrect intervals retain an independent excluded-domain check.
inline RadialCone inwardCone(BeamReader g,SourceCap a,uint j,uint batch){
    device const HitBatch &b=g.b[batch];
    float3 off=b.d.offset.xyz-a.origin;
    float3 x=float3(g.v[g.ix[j]].p)+off,y=float3(g.v[g.ix[j+1]].p)+off,z=float3(g.v[g.ix[j+2]].p)+off;
    float3 n=cross(y-x,z-x);
    float h=dot(n,x),s=h<0?-1.f:1.f,r=sqrt(a.r2);
    if(!(abs(h)>.00021f*length(n)&&s*dot(n,a.d-.0003f*a.N-x)>(r+.00041f)*length(n)))
        return {float3(0),float3(0),float3(-1)};
    float3x3 E=transpose(float3x3(s*cross(x,y),s*cross(y,z),s*cross(z,x)));
    float scale=sqrt(a.r2/(a.d2-a.r2));
    float3 shift=E*(.0003f*a.N);
    return {E*a.X*scale,E*a.Y*scale,E*a.k-max(shift/((a.dist-r)*(1-a.cap)),shift/a.dist)};
}
inline float3 surviving(instance_acceleration_structure scene,BeamReader g,bool masked,SourceCap a,
                        uint seed,uint2 ids,uint2 batches){
    if(ids.x==uint(-1))return conventionalSource(scene,g,masked,a,seed);
    RadialCone A=inwardCone(g,a,ids.x,batches.x),B=A;
    if(ids.y!=uint(-1))B=inwardCone(g,a,ids.y,batches.y);
    if(all(A.z>sqrt(A.u*A.u+A.v*A.v))||all(B.z>sqrt(B.u*B.u+B.v*B.v)))
        return sourceSample(scene,g,masked,a,sourceSite(0,1,seed));
    float3 sum=0,repair=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){
        float2 uv=sourceSite(j,EMITTER_COUNT,seed);
        float phi=uv.y*(2*M_PI_F);
        float2 dir=float2(cos(phi),sin(phi));
        float2 i=radialCut(A,dir,a.cap),h=radialCut(B,dir,a.cap);
        float3 axis=dir.x*a.X+dir.y*a.Y;
        if(j==0&&((uv.x>=i.x&&uv.x<i.y)||(uv.x>=h.x&&uv.x<h.y)))
            repair=sourceDisk(scene,a,uv.x,sqrt(uv.x)*axis);
        if(h.x<i.x){float2 temp=i;i=h;h=temp;}
        float start=max(i.y,h.x),w=i.y-i.x,v=max(0.f,h.y-start);
        float mass=1-w-v;
        if(mass<=0)continue;
        float x=uv.x*mass;
        if(x>=i.x)x+=w;
        if(x>=start)x+=v;
        x=saturate(x);
        // The conditional constant term cancels algebraically against
        // its signed correction when sampling uniformly on the remainder.
        sum+=mass*sourceDisk(scene,a,x,sqrt(x)*axis);
    }
    return sum/float(EMITTER_COUNT)+repair;
}
inline float3 partialSource(instance_acceleration_structure scene,BeamReader g,bool masked,
                            SourceCap a,uint seed,uint light,float3 centre,float radius){
    if(a.inside||a.r2>.25f*a.d2)return conventionalSource(scene,g,masked,a,seed);
    float3 base=sourceBRDF(a,a.k);
#if SOURCE_METHOD == 13 || SOURCE_METHOD == 16
    // Even when the conservative list claims coverage or clearance, keep
    // a fresh signed correction. A wrong classification affects variance.
    float3 edge=0;
    uint shape=apertureShape(g,light,a.origin,centre,radius,edge);
#if SOURCE_METHOD == 16
    if(shape==3)return sourceSample(scene,g,masked,a,sourceSite(0,1,seed));
    float n0=dot(a.k,a.N);
    if(shape==1&&a.aa>=.12f&&a.r2<.016f*a.d2&&n0*a.dist>radius&&
       abs(dot(a.plane,a.d))>radius*length(a.plane)&&a.nv>.08f){
        uint count=max(2u,uint(EMITTER_COUNT)/16);
        float3 delta=0;
        for(uint j=0;j<count;j++){
            float2 uv=sourceSite(j,count,seed);
            float phi=uv.y*(2*M_PI_F),q=uv.x*a.cap;
            float3 w=(1-q)*a.k+sqrt(q*(2-q))*(cos(phi)*a.X+sin(phi)*a.Y);
            delta+=sourceSample(scene,g,masked,a,uv)-base*(dot(a.N,w)/n0);
        }
        return (1-a.cap*.5f)*base+delta/float(count);
    }
#else
    if(shape==1||shape==3){
        float3 C=shape==1?base:float3(0);
        uint n=max(1u,uint(EMITTER_COUNT)/32);
        float3 delta=0;
        for(uint j=0;j<n;j++)delta+=sourceSample(scene,g,masked,a,sourceSite(j,n,seed))-C;
        return C+delta/float(n);
    }
#endif
#endif
    uint2 ids=uint2(-1),batches=0;
    const uint pilots=SOURCE_METHOD==16?2:4;
    for(uint i=0;i<pilots;i++){
        float2 uv=sourceSite(i,pilots,seed);
        float phi=uv.y*(2*M_PI_F);
        float3 w;
        float3 seg=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);
        float len=length(seg);
        if(len<=.0006f)continue;
        intersector<triangle_data,instancing> pick;
        pick.assume_geometry_type(geometry_type::triangle);
        pick.force_opacity(forced_opacity::opaque);
        pick.accept_any_intersection(true);
        auto h=pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
        if(h.type==intersection_type::none)continue;
        uint batch=g.starts[h.instance_id]+h.geometry_id;
        uint j=g.b[batch].first+3*h.primitive_id;
        if(ids.x==uint(-1)){ids.x=j;batches.x=batch;}
        else if(j!=ids.x||batch!=batches.x){ids.y=j;batches.y=batch;break;}
    }
    seed=sourceHash(seed+0x3c6ef372u);
#if SOURCE_METHOD==16
    return surviving(scene,g,masked,a,seed,ids,batches);
#elif SOURCE_METHOD>=14
    if(ids.x!=uint(-1))return radialResidual(scene,g,a,seed,ids,batches,base);
    uint n=max(2u,uint(EMITTER_COUNT)/8);
    float3 sum=0;
    for(uint j=0;j<n;j++)sum+=sourceSample(scene,g,masked,a,sourceSite(j,n,seed));
    return sum/float(n);
#else
    SourceBands a0={float4(0),float4(0)},a1=a0;
    if(ids.x!=uint(-1))a0=sourceBands(g,a,ids.x,batches.x);
    if(ids.y!=uint(-1))a1=sourceBands(g,a,ids.y,batches.y);
    float4 overlap=max(0.f,min(a0.hi,a1.hi)-max(a0.lo,a1.lo));
    float mass=1-dot(a0.hi-a0.lo+a1.hi-a1.lo-overlap,float4(.125f));
    uint count=EMITTER_COUNT;
#if SOURCE_METHOD >= 12
    if(mass<=0||mass>=1)count=max(2u,count/8);
#endif
    float3 correction=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<count;j++){
        float2 uv=sourceSite(j,count,seed);
        uint row=min(3u,uint(4*uv.y));
        float4 ends=float4(a0.lo[row],a0.hi[row],a1.lo[row],a1.hi[row]);
        float x=2*uv.x-1,weight=1;
#if SOURCE_METHOD >= 11
        // Half uniform, half split equally over four boundary windows.
        // Evaluate the full mixture density at the generated point,
        // including overlapping, coincident and clipped windows.
        if(mass>0&&mass<1){
            float4 l=max(-1.f,ends-.2f),r=min(1.f,ends+.2f);
            if(uv.x<.5f)x=4*uv.x-1;
            else{
                float t=8*uv.x-4;uint b=min(uint(t),3u);
                x=mix(l[b],r[b],fract(t));
            }
            weight=.5f/(.25f+dot(select(float4(0),.125f/(r-l),(x>=l)&(x<=r)),float4(1)));
        }
#endif
        bool dark=(x>=ends.x&&x<ends.y)||(x>=ends.z&&x<ends.w);
        float2 disk=sourceSquare(float2(x,2*uv.y-1));
        float3 actual=sourceDisk(scene,a,min(1.f,dot(disk,disk)),disk.x*a.X+disk.y*a.Y);
        correction+=weight*(actual-(dark?float3(0):base));
    }
    return mass*base+correction/float(count);
#endif
}
