// Disposable inlined alternative for opaque finite unresolved support.
// The caller keeps native ownership and every admitted contour response.
inline float3 momentValue(SourceCap a,float4 m){
    if(m.w<=0)return 0;
    float3 v=m.x*a.X+m.y*a.Y+m.z*a.k;
    float3 w=normalize(v);
    // Exactly integrate the projected diffuse factor on the sampled
    // support. Freeze Fresnel and specular response at the centroid.
    return sourceBRDF(a,w)*(dot(v,a.N)/max(1e-8f,dot(w,a.N)));
}
inline bool momentEstimate(instance_acceleration_structure scene,BeamReader g,SourceCap a,
                           bool unresolved,thread float3 &value){
    // The whole source must be above both physical and shading horizons.
    // Cap radius relative to highlight width is an empirical screen.
    float r=sqrt(a.r2);
    bool ok=unresolved&&!a.inside&&dot(a.N,a.d)>r&&a.nv>.04f&&
        sign(dot(a.plane,a.V))*dot(a.plane,a.d)>r*length(a.plane)&&
        a.cap<.11f*a.aa*max(.06f,1+dot(a.k,a.V));
    uint lane=0,step=1;
#if POOL
    // Every lane must actually shade. The geometric and chart checks
    // are cheap rejection tests. They cannot prove equal visibility.
    if(!quad_ballot(ok&&g.liveMoment).all())return false;
    float3 mean=quad_sum(a.origin)*.25f;
    float width=quad_max(length(a.origin-mean));
    if(!quad_all(dot(a.X,quad_sum(a.X))>3.96f&&width<r*.12f))return false;
    lane=quad_prefix_exclusive_sum(1u);step=4;
#else
    if(!ok)return false;
#endif
    float4 moment=0;
    uint2 bits=0;
    float nearHit=INFINITY;
    // Adjacent lanes integrate interleaved strata of the same chart.
    #pragma clang loop unroll(disable)
    for(uint j=lane;j<EMITTER_COUNT;j+=step){
        float3 t=emitterRule[j],w;
        float2 lateral=sqrt(t.x)*t.yz;
        float3 seg=sourceSegment(a,t.x,lateral.x*a.X+lateral.y*a.Y,w);
        float len=length(seg);
        if(len>.0006f){
            intersector<triangle_data,instancing> q;
            q.assume_geometry_type(geometry_type::triangle);
            q.force_opacity(forced_opacity::opaque);
#if DEPTH
            q.accept_any_intersection(false);
#else
            q.accept_any_intersection(true);
#endif
            auto hit=q.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
            if(hit.type!=intersection_type::none){
#if DEPTH
                nearHit=min(nearHit,hit.distance);
#endif
                continue;
            }
        }
#if MASK_ONLY
        bits[j>>5]|=1u<<(j&31);
#else
        float h=t.x*a.cap;
        moment+=float4(sqrt(a.cap*(2-h))*lateral,1-h,1);
#endif
    }
#if MASK_ONLY
    // Each bit has exactly one writer, so addition is union.
    bits=quad_sum(bits);
    value=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){
        if(!(bits[j>>5]&(1u<<(j&31))))continue;
        float3 t=emitterRule[j],w;
        sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
        value+=sourceBRDF(a,w);
    }
    value/=float(EMITTER_COUNT);
#else
#if POOL
    moment=quad_sum(moment);
#if DEPTH
    // If the closest observed blocker can shift appreciably across the
    // footprint, discard the estimate and pay for full local evaluation.
    // No lower bound is available on depths of unsampled blockers.
    float z=quad_min(nearHit);
    if(!quad_all(width*max(0.f,a.dist-z)<=.035f*r*z))return false;
#endif
#endif
    value=momentValue(a,moment/float(EMITTER_COUNT));
#endif
    return true;
}
