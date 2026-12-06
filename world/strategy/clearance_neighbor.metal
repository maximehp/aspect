// Diagnostics only. No selected proposal enters the rendered estimator.
// Probe a common physical source point at actual neighboring launches.
struct NeighborChoice {uint4 id;EdgeProof proof;};
struct NeighborResponse {uint flags;float weight,distance;uint owner;};
static_assert(sizeof(NeighborTap)==64&&sizeof(NeighborChoice)==176&&sizeof(NeighborResponse)==16,"neighbor ABI");
inline float neighborFactor(NeighborTap t,float3 x,float3 center,float radius){
    if(t.o.w<=0)return 0;
    float3 r=x-center;
    if(abs(length(r)-radius)>2e-5f*(1+radius)+1e-6f*length(center))return 0;
    float3 p=t.o.xyz-.0003f*t.n.xyz,d=x-p;
    if(length(x-t.o.xyz)<=.0006f||!(dot(t.h.xyz,d)>=0)||dot(r,t.o.xyz-x)<=0)return 0;
    float3 w=normalize(d);
    return max(0.f,dot(t.n.xyz,w))*max(0.f,-dot(normalize(r),w))/dot(d,d);
}
kernel void neighborSelect(constant Frame &a [[buffer(0)]],device const NeighborTap *taps [[buffer(1)]],
                           device NeighborChoice *out [[buffer(2)]],uint i [[thread_position_in_grid]]){
    uint light=i/32400,best=16,least=65;
    for(uint j=0;j<16;j++){
        NeighborTap t=taps[16*i+j];
        uint n=uint(t.x.w);
        if(n&&n<least&&neighborFactor(t,t.x.xyz,a.light[light].xyz,a.lampOptions[light].w)>0){
            best=j;least=n;
        }
    }
    out[i].id=uint4(best,least,0,0);
}
kernel void neighborBuild(device const NeighborTap *taps [[buffer(1)]],device NeighborChoice *out [[buffer(2)]],
                          device const uint *atlas [[buffer(3)]],constant uint &fixedOnly [[buffer(6)]],uint i [[thread_position_in_grid]]){
    uint j=out[i].id.x;
    if(j>=16)return;
    NeighborTap t=taps[16*i+j];
    EdgeSegment s=edgeSegment(t.o.xyz,t.x.xyz-t.o.xyz);
    EdgeCheck test={};
    out[i].proof=edgeWalk(atlas,s,512,s,fixedOnly!=0,test);
}
template<bool share>
inline NeighborResponse neighborRead(constant Frame &a,device const NeighborTap *taps,
                                    device const NeighborChoice *seeds,instance_acceleration_structure scene,
                                    uint index,bool verify){
    NeighborResponse result={};
    uint i=index/16,j=seeds[i].id.x,light=i/32400;
    // Paid work excludes the known source. Replay its rounded endpoint
    // only in verification, keeping source outcomes separate.
    if(j>=16||(!verify&&(index&15)==j))return result;
    NeighborTap t=taps[index],seed=taps[16*i+j];
    float3 x=seed.x.xyz,v=x-t.o.xyz;
    float value=neighborFactor(t,x,a.light[light].xyz,a.lampOptions[light].w);
    if(!(value>0))return result;
    bool yes=false;
    if(share){
        EdgeProof proof=seeds[i].proof;
        yes=edgeAccept(proof,edgeSegment(t.o.xyz,v));
    }
    bool visible=true;
    if(!yes||verify)visible=bandClear(scene,t.o.xyz,v);
    result.flags=1u+2u*uint(visible)+4u*uint(yes)+8u*uint((index&15)==j)
                 +16u*uint(seed.x.w<=4)+32u*uint(t.x.w==0)+64u*uint(t.x.w>0&&t.x.w<=4)
                 +128u*uint(t.o.w==65)+256u*uint(seed.o.w==65);
    result.weight=visible?value:0;
    result.distance=length(t.o.xyz-seed.o.xyz);
    result.owner=j;
    return result;
}
kernel void neighborHardware(constant Frame &a [[buffer(0)]],device const NeighborTap *taps [[buffer(1)]],
                             device const NeighborChoice *seeds [[buffer(2)]],instance_acceleration_structure scene [[buffer(4)]],
                             device NeighborResponse *answers [[buffer(5)]],uint i [[thread_position_in_grid]]){
    answers[i]=neighborRead<false>(a,taps,seeds,scene,i,false);
}
kernel void neighborShared(constant Frame &a [[buffer(0)]],device const NeighborTap *taps [[buffer(1)]],
                           device const NeighborChoice *seeds [[buffer(2)]],instance_acceleration_structure scene [[buffer(4)]],
                           device NeighborResponse *answers [[buffer(5)]],constant uint &verify [[buffer(6)]],
                           uint i [[thread_position_in_grid]]){
    answers[i]=neighborRead<true>(a,taps,seeds,scene,i,verify!=0);
}
