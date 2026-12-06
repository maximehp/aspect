// Bank ABI from clearance.metal. Each page has 11 float4 records.
// 0..6 certificate, 7 excluded face and group / distance stamp / result,
// 8..9 candidate launch and offset relative to emitter, 10 writer lock.
// Compute owns records 0..7. Shade reads those and writes a new hint.
// One writer per page via a relaxed exchange, then a pass boundary.
inline void compileLight(device float4 *record,device const float4 *b,
                         device const float4 *p,float3 C,float r,uint2 skip){
    device atomic_uint *lock=reinterpret_cast<device atomic_uint*>(record+10);
    uint fresh=atomic_exchange_explicit(lock,0u,memory_order_relaxed);
    float travel=p[0].z;
    ClearCert prior=*reinterpret_cast<device ClearCert*>(record);
    record[7].w=0;
    if(!fresh)return;
    float3 a=record[8].xyz,h=record[9].xyz;
    float3 end=C+r*h;
    float motion=abs(travel-record[7].z)+2e-6f*(1+travel);
    if(prior.info.x==1&&clearAccept(prior,a,end,motion)){
        record[7].w=1;return;
    }
    ClearCert result=clearExcept(reinterpret_cast<device const uint*>(b),a,end,384,skip.x,skip.y);
    if(!skip.x&&result.info.x==1)skip=result.info.yz;
    *reinterpret_cast<device ClearCert*>(record)=result;
    record[7]=float4(as_type<float2>(skip),travel,result.info.x==1?2.f:-1.f);
}
struct LearnedLight {
    ClearCert proof;
    DomainMask excluded;
    float motion;
    bool ready,complete;
};
inline void prepareLight(device const float4 *record,device const float4 *b,SourceCap a,
                         float r,thread LearnedLight &q){
    q.proof=*reinterpret_cast<device const ClearCert*>(record);
    if(q.proof.info.x!=1)return;
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    float3 origin=a.origin,D=a.d-.0003f*a.N,C=origin+D;
    q.motion=abs(p[0].z-record[7].z)+2e-6f*(1+p[0].z+length(C)+length(origin));
    if(!(length(origin-q.proof.start.xyz)+q.motion<q.proof.start.w))return;
    bool full=length(C-q.proof.end.xyz)+r+q.motion<q.proof.end.w;
    for(uint j=0;j<4;j++){
        float4 p0=q.proof.plane[j];
        if(!(clearGap(p0,origin)>q.motion))return;
        full&=clearGap(p0,C)>q.motion+r*length(p0.xyz);
    }
    uint2 skip=as_type<uint2>(record[7].xy);
    if(skip.x){
        float3 x=origin-p[skip.y].xyz;
        float pad=8e-6f*(1+length(x)+length(origin)+length(D));
        if(domainFace(p+skip.x,x,D,r,pad,q.excluded)!=1)return;
    }
    q.ready=true;q.complete=full;
}
inline bool lightAdmits(thread const LearnedLight &q,float3 x,float3 s){
    if(!q.ready||!clearAccept(q.proof,x,x+s,q.motion))return false;
    if(!q.excluded.size)return true;
    // The omitted face is one conjunction. A strictly exterior side
    // suffices. An ambiguous near-edge segment remains a hardware query.
    for(uint j=0;j<q.excluded.size;j++)
        if(dot(q.excluded.edge[j],s)<-2e-6f*length(s))return true;
    return false;
}
inline void saveLight(device float4 *record,float3 o,float3 h){
    device atomic_uint *lock=reinterpret_cast<device atomic_uint*>(record+10);
    if(!atomic_exchange_explicit(lock,1u,memory_order_relaxed)){
        record[8]=float4(o,0);record[9]=float4(h,0);
    }
}
