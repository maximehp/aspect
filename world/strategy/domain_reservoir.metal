// Per-light weighted reservoirs in normalized equal-solid-angle coordinates.
// Re-evaluate previous samples at the new receiver with current visibility.
// Positive target floors keep support under changes in geometry and material.
struct Reservoir { uint generation, owner; float u,v,weight; uint reused; };
struct History {
    device const Reservoir *previous;
    device Reservoir *next;
    uint generation,owner;
    int2 last;
    uint pixel;
};
inline float rnd(uint s){return (float(sourceHash(s)>>9)+.5f)*0x1p-23f;}
inline float importance(float3 L){return dot(L,float3(.2126f,.7152f,.0722f))+.00001f;}
inline float estimate(SourceCap a,float2 uv){
    float t=a.inside?uv.x:uv.x*a.cap;
    float phi=2*M_PI_F*uv.y;
    float3 w=(a.inside?sqrt(1-t):1-t)*a.k+
        (a.inside?sqrt(t):sqrt(t*(2-t)))*(cos(phi)*a.X+sin(phi)*a.Y);
    return importance(sourceBRDF(a,w));
}
struct Pool {float mass,count;float3 result;float2 choice;float target;};
inline void combine(thread Pool &p,float2 uv,float3 value,float inverse,float count,float u,float bound){
    // Weighted sum is the conditional expectation of shading the winner.
    float t=importance(value)+bound;
    float w=inverse*count*t;
    p.mass+=w;p.count+=count;p.result+=value*(inverse*count);
    if(u*p.mass<w){p.choice=uv;p.target=t;}
}
inline float3 ris(instance_acceleration_structure scene,BeamReader g,SourceCap a,uint light,History h){
    uint seed=sourceHash(h.pixel+0x45d9f3bu*light+0x42ab3795u*h.generation);
    Pool p={};
    float bound=DEFENSIVE?.20f*importance(sourceBRDF(a,a.k))+.001f:0.f;
    // Two stratified candidate sets. Select one site per pair proportional
    // to the current unoccluded material response. One current shadow query.
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){
        float2 u=sourceSite(j,EMITTER_COUNT,seed),v=sourceSite(j,EMITTER_COUNT,sourceHash(seed+1));
        float a0=estimate(a,u),a1=estimate(a,v);
        bool pick=rnd(seed+2*j+2)*(a0+a1)<a0;
        float2 q=pick?u:v;
        float inv=.5f*(a0+a1)/(pick?a0:a1);
        combine(p,q,sourceSample(scene,g,false,a,q),inv,1,rnd(seed+2*j+3),bound);
    }
#if USE_HISTORY
    uint mask=0;
    if(h.last.x>=0){
        float angle=2*M_PI_F*rnd(seed+1600);
        for(uint i=0;i<3;i++){
            int2 delta=i==0?int2(0):int2(round((i==1?3.f:-5.f)*float2(cos(angle),sin(angle))));
            int2 xy=h.last+delta;
            if(any(xy<0)||xy.x>=3840||xy.y>=2160)continue;
            Reservoir old=h.previous[light*8294400+xy.x+3840*xy.y];
            if(old.generation+1!=h.generation||old.owner!=h.owner)continue;
            float2 q=float2(old.u,old.v);
            combine(p,q,sourceSample(scene,g,false,a,q),old.weight,float(EMITTER_COUNT)/8,rnd(seed+1601+i),bound);
            mask|=1u<<i;
        }
    }
    h.next[light*8294400+h.pixel]={h.generation,h.owner,p.choice.x,p.choice.y,
                                    p.mass/(p.count*p.target),mask};
#endif
    return p.result/p.count;
}
