// Independent dense shifted quadrature on the full cap. Never used in paid builds.
inline bool apertureContains(thread const ApertureLaw &r,float p){
#if AP_KIND==3
    return bool((r.live>>min(31u,uint(32*p)))&1u);
#else
    for(uint i=0;i<r.count;i++)
        if(p>=r.piece[i].x&&p<r.piece[i].x+r.piece[i].y)return true;
    return false;
#endif
}
inline void apertureCheck(instance_acceleration_structure scene,SourceCap a,ApertureBand v,
                          uint b,thread const DomainMask &m,thread const ApertureLaw &law,
                          uint seed,thread ApertureRecord &log){
    float3 limit=apertureLimit(a,v);
    log.bound+=limit*(law.mass/AP_BANDS);
    constexpr uint n=1024/AP_BANDS;
    for(uint k=0;k<2;k++){
        uint salt=sourceHash(seed+0xa62dc981u+2*b+k);
        float3 total=0;
        #pragma clang loop unroll(disable)
        for(uint j=0;j<n;j++){
            float2 uv=sourceSite(j,n,salt),p=apertureCircle(uv.y);
            float q=(b+uv.x)/AP_BANDS;
            float3 w;
            float3 seg=sourceSegment(a,q,sqrt(q)*(p.x*a.X+p.y*a.Y),w);
            bool kept=apertureContains(law,uv.y);
#if AP_KIND==1
            kept=kept&&(!m.size||sampleSupport(0,m,seg)!=3);
#endif
            ++log.reference;
            if(!kept)++log.excluded;
            bool facing=dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0;
            if(!bandClear(scene,a.origin,seg))continue;
            if(!kept){++log.falseDead;log.bad=seg;}
            if(!facing)continue;
            ++log.lit;
            float3 f=sourceBRDF(a,w);
            total+=f;
            if(any(f>limit*1.00005f+1e-7f))++log.violations;
        }
        log.ref[k]+=total/(n*AP_BANDS);
    }
}
// For a sampled latitude, test every prior deletion against this final
// monotone survivor and also make an independent full-cap reference.
inline void ringCheck(instance_acceleration_structure scene,SourceCap a,float radius,uint b,float x,
                      thread const ApertureLaw &law,uint seed,thread ApertureRecord &log){
    ApertureBand v=apertureBand(a,radius,b);
    float3 limit=apertureLimit(a,v);
    // With only ring-local proofs, the full continuous cap upper
    // envelope cannot shrink. Keep its original full azimuth factor.
    log.bound+=limit/AP_BANDS;
    constexpr uint n=1024/AP_BANDS;
    for(uint k=0;k<2;k++){
        uint salt=sourceHash(seed+0xa62dc981u+2*b+k);
        float3 total=0;
        #pragma clang loop unroll(disable)
        for(uint j=0;j<n;j++){
            float2 uv=sourceSite(j,n,salt),p=apertureCircle(uv.y);
            float q=(b+uv.x)/AP_BANDS;
            float3 h=sourceDisk(scene,a,q,sqrt(q)*(p.x*a.X+p.y*a.Y));
            total+=h;
            if(any(h>0))++log.lit;
            float3 w;
            float3 seg=sourceSegment(a,x,sqrt(x)*(p.x*a.X+p.y*a.Y),w);
            bool kept=apertureContains(law,uv.y);
            ++log.reference;
            if(!kept)++log.excluded;
            if(!bandClear(scene,a.origin,seg))continue;
            if(!kept){++log.falseDead;log.bad=seg;}
            float3 f=sourceBRDF(a,w);
            log.ring+=f*(.5f/(n*AP_BANDS));
            if(any(f>limit*1.00005f+1e-7f))++log.violations;
        }
        log.ref[k]+=total/(n*AP_BANDS);
    }
}
