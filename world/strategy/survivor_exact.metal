inline SXPoint sxPoint(float3 a){
    uint3 u=as_type<uint3>(a);
    return SXPoint{u.x,u.y,u.z};
}
inline int sxInvalid(BeamReader g,float3 o,float3 w,uint batch,uint primitive,bool depth){
    device const HitBatch &b=g.b[batch];
    uint first=b.first+3*primitive;
    float3 a=float3(g.v[g.ix[first]].p),c=float3(g.v[g.ix[first+1]].p);
    float3 d=float3(g.v[g.ix[first+2]].p),t=b.d.offset.xyz;
    SXWords raw={sxPoint(a),sxPoint(c),sxPoint(d),sxPoint(t),sxPoint(o),sxPoint(w)};
    int reason=sxExclude(raw,depth);
    if(!reason||all(t==0.f))return reason;
    SXWords placed={sxPoint(a+t),sxPoint(c+t),sxPoint(d+t),sxPoint(float3(0.f)),sxPoint(o),sxPoint(w)};
    return sxExclude(placed,depth)?reason:0;
}
// A suspect first hit establishes no clearance. Repeat the identical
// interval with candidate inspection, ignoring only that one disproved
// primitive. Keep every other candidate, including near or tied hits.
inline bool sxReopen(instance_acceleration_structure scene,BeamReader g,float3 origin,float3 w,
                     float hi,uint inst,uint geometry,uint primitive,float distance,float2 uv){
    bool depth=distance<.001f;
    if(!depth&&min(min(uv.x,uv.y),1.f-uv.x-uv.y)>1e-5f)return false;
    uint batch=g.starts[inst]+geometry;
    int reason=sxInvalid(g,origin,w,batch,primitive,depth);
    if(!reason)return false;
    intersection_params params;
    params.force_opacity(forced_opacity::non_opaque);
    intersection_query<triangle_data,instancing> q;
    q.reset(ray(origin,w,.0002f,hi),scene,255,params);
    bool clear=true;
    while(q.next()){
        if(inst!=q.get_candidate_instance_id()||geometry!=q.get_candidate_geometry_id()||
           primitive!=q.get_candidate_primitive_id()){clear=false;break;}
    }
    return clear;
}
inline bool sxClear(instance_acceleration_structure scene,BeamReader g,float3 origin,float3 v){
    float len=length(v);
    if(len<=.0006f)return true;
    float3 w=v/len;
    intersector<triangle_data,instancing> query;
    query.assume_geometry_type(geometry_type::triangle);
    query.force_opacity(forced_opacity::opaque);
    query.accept_any_intersection(true);
    auto h=query.intersect(ray(origin,w,.0002f,len-.0004f),scene,255);
    return h.type==intersection_type::none||sxReopen(scene,g,origin,w,len-.0004f,h.instance_id,h.geometry_id,
             h.primitive_id,h.distance,h.triangle_barycentric_coord);
}
