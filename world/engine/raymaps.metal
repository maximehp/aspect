// Included after HitBatch. A miss returns zero. Restarted direct and map
// rays conservatively block at layer 64. Query maps have no layer cap.
// After rejection they can test coincident candidates at the same depth.
struct MaskGeometry {
    device const Vertex *v;
    device const uint *ix;
    device const uint *starts;
    device const HitBatch *batches;
};
bool covered(MaskGeometry g,uint instance,uint geometry,uint primitive,float2 uv,float distance,
             float3 w,float3 dx,float3 dy,bool footprint){
    device const HitBatch &b=g.batches[g.starts[instance]+geometry];
    if(b.d.mrc.z<0)return true;
    uint j=b.first+3*primitive;
    Vertex a=g.v[g.ix[j]],u=g.v[g.ix[j+1]],v=g.v[g.ix[j+2]];
    float2 st=float2(a.uv),du=float2(u.uv)-st,dv=float2(v.uv)-st;
    st+=du*uv.x+dv*uv.y;
    if(outsideDomain(st,b.d.mrc.w))return false;
    float alpha;
    if(footprint){
        float3 e=placedEdge(float3(u.p)-float3(a.p),b.d),f=placedEdge(float3(v.p)-float3(a.p),b.d);
        auto grad=aspect::uv_footprint(e,f,du,dv,distance,w,dx,dy);
        alpha=b.base.sample(tex,st,gradient2d(grad.dx,grad.dy)).a;
    }else alpha=b.base.sample(tex,st,level(0)).a;
    return alpha*b.d.base.a>=b.d.mrc.z;
}
#ifdef QUERY_MAPS
struct MapMask {
    MaskGeometry g;
    float3 w,dx,dy;
    bool accept(uint instance,uint geometry,uint primitive,float2 uv,float t) const {
        return covered(g,instance,geometry,primitive,uv,t,w,dx,dy,true);
    }
};
#endif
float acceptedDistance(instance_acceleration_structure scene,MaskGeometry g,bool maskedScene,
 float3 origin,float3 w,float lo,float hi,float3 dx,float3 dy,bool footprint){
    if(hi<=lo)return 0;
#ifdef QUERY_MAPS
    if(footprint&&maskedScene)
        return aspect::masked_distance(scene,origin,w,lo,hi,MapMask{g,w,dx,dy});
#endif
    intersector<triangle_data,instancing> tracer;
    tracer.assume_geometry_type(geometry_type::triangle);
#ifdef LIVE_HARD
    // Binary hard segments need only one admitted hit. A rejected cutout
    // cannot advance t past a coincident opaque layer. Reopen all candidates.
    tracer.accept_any_intersection(true);
    auto h=tracer.intersect(ray(origin,w,lo,hi),scene,255);
    if(h.type==intersection_type::none)return 0;
    if(!maskedScene||covered(g,h.instance_id,h.geometry_id,h.primitive_id,h.triangle_barycentric_coord,
                             h.distance,w,dx,dy,footprint))return h.distance;
    intersection_params params;
    params.assume_geometry_type(geometry_type::triangle);
    params.force_opacity(forced_opacity::non_opaque);
    intersection_query<triangle_data,instancing> q;
    q.reset(ray(origin,w,lo,hi),scene,255,params);
    while(q.next()){
        float distance=q.get_candidate_triangle_distance();
        if(covered(g,q.get_candidate_instance_id(),q.get_candidate_geometry_id(),
                   q.get_candidate_primitive_id(),q.get_candidate_triangle_barycentric_coord(),
                   distance,w,dx,dy,footprint))return distance;
    }
    return 0;
#else
    for(uint layer=0;layer<64;layer++){
        auto h=tracer.intersect(ray(origin,w,lo,hi),scene,255);
        if(h.type==intersection_type::none)return 0;
        if(!maskedScene||layer==63)return h.distance;
        if(covered(g,h.instance_id,h.geometry_id,h.primitive_id,h.triangle_barycentric_coord,
                   h.distance,w,dx,dy,footprint))return h.distance;
        lo=as_type<float>(as_type<uint>(h.distance)+1u);
        if(lo>=hi)return 0;
    }
    return 0;
#endif
}

struct FaceVertex {float4 clip [[position]];uint face;uint layer [[render_target_array_index]];};
struct FacePixel {float4 clip [[position]];uint face [[flat]];};
vertex FaceVertex mapTriangle(uint i [[vertex_id]],uint f [[instance_id]]){
    return {float4(i==1?3:-1,i==2?3:-1,0,1),f,f};
}
struct FaceDepth {float depth [[depth(any)]];};
fragment FaceDepth mapDepth(FacePixel pixel [[stage_in]],constant Frame &a [[buffer(1)]],
 instance_acceleration_structure scene [[buffer(4)]],device const Vertex *v [[buffer(5)]],
 device const uint *ix [[buffer(6)]],device const uint *starts [[buffer(7)]],
 device const HitBatch *batches [[buffer(8)]]){
    uint f=pixel.face%6;
    float step=2.0f/a.shadowSize;
    float2 xy=pixel.clip.xy*float2(step,-step)+float2(-1,1);
    float3 d=worldDir(xy,f),origin=a.light[pixel.face/6].xyz;
    float len=length(d);
    // Bound by the current translated world box, including its far corner.
    float3 halfSize=.5f*a.extent.xyz;
    float farT=length(abs(origin-(a.lo.xyz+halfSize))+halfSize)*1.00001f+.001f;
    float3 center=worldDir(float2(0),f);
    float3 dx=(worldDir(float2(1,0),f)-center)*(step/len);
    float3 dy=(worldDir(float2(0,-1),f)-center)*(step/len);
    float t=acceptedDistance(scene,{v,ix,starts,batches},a.features.w>0,origin,d/len,
                             NEAR_Z*len,farT,dx,dy,true);
    return {t>0?min(1.0f,NEAR_Z*len/t):0.0f};
}
