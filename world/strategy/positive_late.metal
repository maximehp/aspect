// Postpone all remaining material work until the cheaper sign is known.
// Replay just scalar n=N.w, u=1+V.w. No replay ray or half-vector.
// Valid under posSmooth's front-facing cap test and unit-vector model.
struct PosProjection {float2 k,x,y;};
inline float3 posScalarSite(SourceCap a,PosProjection b,uint i){
    float3 v=emitterRule[i];
    float q=v.x*a.cap;
    float2 h=(1-q)*b.k+sqrt(q*(2-q))*(v.y*b.x+v.z*b.y);
    float n=saturate(h.x),u=max(1e-8f,1+h.y);
    float nh=saturate((n+dot(a.N,a.V))*rsqrt(2*u));
    float d=1-(1-a.aa)*nh*nh;
    float g=n*a.gv+a.nv*sqrt(a.aa+(1-a.aa)*n*n);
    float t=1-saturate(sqrt(.5f*u)),t2=t*t;
    float3 f=a.f0+(1-a.f0)*(t*t2*t2);
    return n*((1-f)*a.diffuse+f*(.5f*a.aa/(max(1e-7f,g)*max(1e-12f,d*d))));
}
inline PosDecision posLate(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,float3 head){
    PosDecision z={};z.cost.draws=2;z.cost.hardware=2;z.cost.materials=2;
    uint2 open=0;
    #pragma clang loop unroll(disable)
    for(uint i=2;i<64;i++){
        float3 v=emitterRule[i],w;
        float3 seg=sourceSegment(a,v.x,sqrt(v.x)*(v.y*a.X+v.z*a.Y),w);++z.cost.draws;
        if(m.size&&sampleSupport(0,m,seg)==3)continue;
        z.cost.hardware+=uint(length(seg)>.0006f);
        if(bandClear(scene,a.origin,seg))open[i>>5]|=1u<<(i&31);
    }
    PosProjection b={float2(dot(a.N,a.k),dot(a.V,a.k)),
                     float2(dot(a.N,a.X),dot(a.V,a.X)),float2(dot(a.N,a.Y),dot(a.V,a.Y))};
    bool minus=popcount(open.x)+popcount(open.y)>=32;
    for(uint pass=0;pass<2;pass++){
        float3 sum=head;
        if(minus){sum=64*posJetClear(a);++z.cost.materials;}
        for(uint j=0;j<2;j++){
            uint bits=(minus?~open[j]:open[j])&(j?~0u:~3u);
            while(bits){
                float3 f=posScalarSite(a,b,j*32+ctz(bits));++z.cost.materials;
                sum+=minus?-f:f;bits&=bits-1;
            }
        }
        if(minus&&(!all(isfinite(sum))||any(sum<0))){minus=false;continue;}
        z.route=minus?13u:12u;z.minus=minus;z.value=sum/64;break;
    }
    return z;
}
