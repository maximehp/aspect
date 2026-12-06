// Diagnostic, never linked into a timed program. Record rows in unused
// storage above the ordinary counter strip. Completion precedes the host read.
inline device float4 *guardRecord(SourceCap a,thread const DomainMask &m,float3 seg,uint j,
                                  uint route,bool actual,float weight){
    uint at=atomic_fetch_add_explicit(a.logs,1u,memory_order_relaxed);
    if(at>=256)return nullptr;
    device float4 *v=reinterpret_cast<device float4*>(a.logs+4)+432*at;
    float l=length(seg);
    v[0]=float4(a.pixel%3840,a.pixel/3840,a.lamp,j);
    v[1]=float4(a.origin,route);v[2]=float4(seg,float(actual));v[3]=float4(seg/l,l-.0004f);
    v[4]=float4(a.d,a.r2);v[5]=float4(a.k,a.cap);v[6]=float4(a.X,a.nv);
    v[7]=float4(a.Y,a.aa);v[8]=float4(a.N,a.gv);v[9]=float4(a.V,weight);
    v[10]=float4(a.plane,a.dist);v[11]=float4(a.diffuse,m.size);v[12]=float4(a.f0,m.truth);
    for(uint i=0;i<m.size;i++)v[13+i]=float4(m.edge[i],dot(m.edge[i],seg));
    return v;
}
// Distinguish three real work types. kind 1 denotes a guard-admitted
// open sample. kind 2 is ordinary hardware. kind 3 is the older simple
// one-edge or strip shortcut which has no per-segment angular guard.
inline bool paidGuard(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,
                      float3 seg,uint j,uint side,uint kind,float weight,float3 w){
    bool omit=kind!=2;
    if(!a.observe&&!a.detail)return omit||bandClear(scene,a.origin,seg);
    bool actual=bandClear(scene,a.origin,seg);
    if(a.observe){
        atomic_fetch_add_explicit(a.count+50+kind,1u,memory_order_relaxed);
        if(omit&&!actual){
            atomic_fetch_add_explicit(a.count+54+kind,1u,memory_order_relaxed);
            guardRecord(a,m,seg,j,10+kind,actual,weight);
        }
    }
    if(a.detail){
        device float4 *v=a.detail+32+3*(2*j+side);
        v[0]=float4(seg,weight);v[1]=float4(seg/length(seg),kind);
        v[2]=float4(sourceBRDF(a,w),float(actual));
    }
    return omit||actual;
}
