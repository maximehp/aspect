// Randomized rank-one quadrature. One torus shift preserves the marginal
// area law of each site, including when count came from a separate pilot.
// Avalanche constants are those of the public domain MurmurHash3 finalizer.
inline uint sourceHash(uint x){
    x^=x>>16; x*=0x85ebca6bu; x^=x>>13; x*=0xc2b2ae35u;
    return x^(x>>16);
}
inline float2 sourceSite(uint j,uint count,uint seed){
    float2 shift=float2(uint2(seed,sourceHash(seed+0x9e3779b9u))>>8)*0x1p-24f;
    return fract(shift+float2(float(j)/float(count),fract(float(j)*.38196601125f)));
}
inline float3 conventionalSource(instance_acceleration_structure scene,BeamReader g,
                               bool masked,SourceCap a,uint seed){
    uint count=EMITTER_COUNT;
    float3 pilot=0;
#if SOURCE_METHOD == 2 || SOURCE_METHOD == 3
    // Detect varying throughput, including shadow support. Dark pilot
    // samples are evidence for low effort only. A full-support independent
    // production set corrects even completely missed narrow openings.
    if(count>4){
        float3 lo=INFINITY,hi=0;
        for(uint j=0;j<4;j++){
            float3 v=sourceSample(scene,g,masked,a,sourceSite(j,4,seed));
            lo=min(lo,v);hi=max(hi,v);pilot+=v*.25f;
        }
        seed=sourceHash(seed+0x3c6ef372u);
        bool flat=all(hi-lo<=.08f*hi);
#if SOURCE_METHOD == 3
        // Explicit biased early-stop competitor. Can miss thin support.
        if(flat)return pilot;
#else
        if(flat)count=min(4u,max(1u,count/16u));
#endif
    }
#endif
    float3 sum=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<count;j++)
        sum+=sourceSample(scene,g,masked,a,sourceSite(j,count,seed));
    float3 value=sum/float(count);
#if SOURCE_METHOD == 2 || SOURCE_METHOD == 3
    // Fixed blend, independent of the stopping decision. With independent
    // random shifts this keeps both contributions unbiased in method 2.
    if(EMITTER_COUNT>4)return mix(value,pilot,4.f/(4.f+EMITTER_COUNT));
#endif
    return value;
}
