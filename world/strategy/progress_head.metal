// Only two required slots need hit identity in this organization. The
// remaining hardware predicate can be scheduled as boolean traversal.
inline uint2 headContacts(instance_acceleration_structure scene,BeamReader g,SourceCap a,float r,
                          uint light,thread const DomainMask &m,thread float3 &sum){
    uint2 skip=0;
    uint last=0,lead=0,strength=0;
    for(uint j=0;j<2;j++){
        uint bit=1u<<j;
        if(skip.x&bit)continue;
        skip.x|=bit;
        float3 rule=emitterRule[j],w;
        float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
        if(m.size&&sampleSupport(0,m,s)==3)continue;
        float len=length(s);
        if(len>.0006f){
            intersector<triangle_data,instancing> pick;
            pick.assume_geometry_type(geometry_type::triangle);
            pick.force_opacity(forced_opacity::opaque);
            pick.accept_any_intersection(true);
            auto hit=pick.intersect(ray(a.origin,s/len,.0002f,len-.0004f),scene,255);
            if(hit.type!=intersection_type::none){
                uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                uint id=g.b[batch].first/3+hit.primitive_id+1;
                uint2 mask=contactBits(g,a,r,id,last);
                skip|=mask;
                uint score=1+popcount(mask.x)+popcount(mask.y);
                if(score>strength){lead=id;strength=score;}
                continue;
            }
        }
        sum+=sourceBRDF(a,w);
    }
    if(PROGRESS!=13)publishContact(g,light,lead,strength);
    return skip;
}
