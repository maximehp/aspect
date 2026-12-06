// Execute the short and full schedules through one trace loop.
// Every lane still consumes its own local material on fallback.
inline float3 fusedResponse(instance_acceleration_structure scene,BeamReader g,SourceCap a){
    float r=sqrt(a.r2);
    bool ok=!a.inside&&dot(a.N,a.d)>r&&a.nv>.04f&&
        sign(dot(a.plane,a.V))*dot(a.plane,a.d)>r*length(a.plane)&&
        a.cap<.11f*a.aa*max(.06f,1+dot(a.k,a.V));
    bool share=quad_ballot(ok&&g.liveMoment).all();
    if(share){
        float3 mean=quad_sum(a.origin)*.25f;
        float width=quad_max(length(a.origin-mean));
        share=quad_all(dot(a.X,quad_sum(a.X))>3.96f&&width<r*.12f);
    }
    uint lane=0,step=1;
    if(share){lane=quad_prefix_exclusive_sum(1u);step=4;}
    float4 moment=0;
    float3 sum=0;
    #pragma clang loop unroll(disable)
    for(uint j=lane;j<EMITTER_COUNT;j+=step){
        float3 t=emitterRule[j],w;
        float2 lateral=sqrt(t.x)*t.yz;
        float3 seg=sourceSegment(a,t.x,lateral.x*a.X+lateral.y*a.Y,w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
        float len=length(seg);
        if(len>.0006f){
            intersector<triangle_data,instancing> q;
            q.assume_geometry_type(geometry_type::triangle);
            q.force_opacity(forced_opacity::opaque);q.accept_any_intersection(true);
            auto hit=q.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
            if(hit.type!=intersection_type::none)continue;
        }
        if(!share||REPAIR)sum+=sourceBRDF(a,w);
        float h=t.x*a.cap;
        moment+=float4(sqrt(a.cap*(2-h))*lateral,1-h,1);
    }
    if(!share)return sum/float(EMITTER_COUNT);
    moment=quad_sum(moment);
#if REPAIR
    // An observed transition means each receiver completes its own
    // missing strata. The already evaluated quarter remains useful.
    if(moment.w>0&&moment.w<EMITTER_COUNT){
        #pragma clang loop unroll(disable)
        for(uint j=0;j<EMITTER_COUNT;j++)if((j&3)!=lane){
            float3 t=emitterRule[j];
            sum+=sourceDisk(scene,a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y));
        }
        return sum/float(EMITTER_COUNT);
    }
#endif
    return momentValue(a,moment/float(EMITTER_COUNT));
}
