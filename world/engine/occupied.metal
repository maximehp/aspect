// Layout shared with occupied.h. The triangle subdivision row i starts
// after i(2n-i) cells. Each square contributes its lower then upper half.
// A final origin containment check in domainRead protects edge roundoff.
inline uint physicalCell(BeamReader g,uint tri,float2 bc){
#ifdef PRIMARY_LAWS
    return 0;
#endif
    device const float4 *b=reinterpret_cast<device const float4 *>(g.atlas);
    uint4 both=as_type<uint4>(b[as_type<uint>(b[0].y)+tri/2]);
    uint2 entry=(tri&1)?both.zw:both.xy;
    uint n=entry.y;
    if(!n||!all(isfinite(bc)))return 0;
    float2 q=saturate(bc)*float(n);
    uint i=min(n-1,uint(q.x)),j=min(n-1-i,uint(q.y));
    return entry.x+i*(2*n-i)+2*j+uint(i+j+1<n&&q.x+q.y>float(i+j+1));
}
inline float2 localWeights(BeamReader g,uint tri,float3 p){
    uint j=3*tri;
    float3 a=float3(g.v[g.ix[j]].p);
    float3 u=float3(g.v[g.ix[j+1]].p)-a,v=float3(g.v[g.ix[j+2]].p)-a;
    float3 n=cross(u,v);
    return float2(dot(n,cross(p-a,v)),dot(n,cross(u,p-a)))/max(1e-30f,dot(n,n));
}
constant uint bank=240*135;
constant uint firstPhysical=(SOURCE_METHOD==41||SOURCE_METHOD>=43)?bank:0;
inline void placeCell(device float4 *b,uint i){
    device const float4 *box=b+as_type<uint>(b[0].z)+2*(i-firstPhysical);
    device float4 *out=b+as_type<uint>(b[0].x)+2*i;
    uint group=as_type<uint>(box[0].w);
    if(!group){out[0]=0;out[1]=0;return;}
    float4 pos=b[as_type<uint>(b[1].x)+6*(group-1)];
    out[0]=float4(box[0].xyz+pos.xyz,1+pos.w);
    out[1]=box[1];
}
// A changed source or receiver invalidates its own law. Another translated
// group can invalidate it only if the previous or current root intersects
// the conservative search volume. Reuse checks repeat the exact broad test.
inline bool stillValid(device const float4 *b,uint2 tid,float4 box,float3 B,
                       float3 l,float3 h,float pad){
    if(tid.x<firstPhysical||box.w!=1||b[as_type<uint>(b[1].z)+tid.y].x)return false;
    device const float4 *g=b+as_type<uint>(b[1].x);
    for(uint i=0;i<as_type<uint>(b[1].y);i++,g+=6){
        if(!g[0].w)continue;
        for(uint j=2;j<6;j+=2)
            if(domainBox(g[j].xyz-box.xyz-B-pad,g[j+1].xyz-box.xyz+B+pad,l,h))return false;
    }
    return true;
}
