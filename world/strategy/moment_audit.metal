// Additional, uncharged visibility checks run only in an instrumented shader.
// Re-evaluate the native spiral at this shading point. Keep the sampled
// support fixed when checking the error due solely to material reduction.
inline void checkMoment(instance_acceleration_structure scene,SourceCap a,uint2 bits,float3 estimate){
    uint key=as_type<uint>(a.origin.x)*0x9e3779b9u+as_type<uint>(a.origin.y)*0x85ebca6bu+as_type<uint>(a.origin.z);
    if((key>>26)!=0)return;
    uint hit=0,miss=0,add=0;
    float3 own=0,pooled=0;
    for(uint j=0;j<EMITTER_COUNT;j++){
        float3 t=emitterRule[j],w;
        float3 seg=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
        float len=length(seg);
        bool clear=true;
        if(len>.0006f){
            intersector<triangle_data,instancing> q;
            q.assume_geometry_type(geometry_type::triangle);
            q.force_opacity(forced_opacity::opaque);q.accept_any_intersection(true);
            clear=q.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type==intersection_type::none;
        }
        bool visible=(bits[j>>5]>>(j&31))&1;
        hit+=clear;miss+=clear&&!visible;add+=!clear&&visible;
        float3 v=uncountedBRDF(a,w)/float(EMITTER_COUNT);
        if(clear)own+=v;
        if(visible)pooled+=v;
    }
    uint count=hit+add-miss;
    // Relative L1 RGB difference in normalized response, before radiometry.
    float material=dot(abs(estimate-pooled),float3(1))/max(1e-6f,dot(pooled,float3(1)));
    float total=dot(abs(estimate-own),float3(1))/max(1e-6f,dot(own,float3(1)));
    if(material>.02f)atomic_fetch_add_explicit(a.count+17,1u,memory_order_relaxed);
    uint values[10]={1,hit,miss,add,uint(hit>0&&!count),uint(!hit&&count>0),
                     uint(material>.01f),uint(material>.1f),uint(total>.01f),uint(total>.1f)};
    for(uint j=0;j<10;j++)if(values[j])atomic_fetch_add_explicit(a.count+5+j,values[j],memory_order_relaxed);
}
