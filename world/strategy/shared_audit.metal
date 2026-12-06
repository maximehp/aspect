// Counter bins in disposable draws only. Compare each actual decision
// with the retained prefix at the very same segment and with hardware.
inline void tally(SourceCap a,uint bin,uint x=0,uint z=0){
    device atomic_uint *p=a.count+3*bin;
    if(x)atomic_fetch_add_explicit(p,x,memory_order_relaxed);
    atomic_fetch_add_explicit(p+1,1u,memory_order_relaxed);
    if(z)atomic_fetch_add_explicit(p+2,z,memory_order_relaxed);
}
inline uint checkSegment(instance_acceleration_structure scene,SourceCap a,float3 v,
                         thread const DomainMask &m,thread const DomainMask &prior,
                         uint answer,bool extra){
    bool previous=!m.saved||sampleSupport(0,prior,v)==3;
    uint cls=answer==3?2:answer?1:0,bin=(extra?32:16)+3*uint(previous)+cls;
    bool visible=bandClearRaw(scene,a.origin,v);
    tally(a,bin,answer&&visible!=(answer!=3),visible);
    if(!previous&&cls==1)tally(a,extra?45:44,m.size==0,m.unknown==0);
    return previous?0:(1u<<cls);
}
inline void checkLaunch(instance_acceleration_structure scene,SourceCap a,uint light,float3 D,float r,
                        thread const DomainMask &m,uint shape,thread DomainMask &prior,thread uint &tags){
    if(!m.overflow)return;
    prior.size=m.oldSize;prior.truth=m.oldTruth;
    for(uint i=0;i<4;i++)prior.edge[i]=m.oldEdge[i];
    tally(a,1,shape==3,m.saved);
    tally(a,2,popcount(m.full),popcount(m.unknown));
    if(shape!=3)tally(a,3+uint(m.size!=0),m.unknown==0,(m.full|m.unknown)!=~0u);
    if(shape==3){
        for(uint j=0;j<EMITTER_COUNT;j++){
            float3 s=emitterRule[j],w;
            float3 v=sourceSegment(a,s.x,sqrt(s.x)*(s.y*a.X+s.z*a.Y),w);
            if(dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0&&length(v)>.0006f)
                tags|=checkSegment(scene,a,v,m,prior,3,false);
        }
        tally(a,8+tags);
    }
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^as_type<uint>(a.origin.z)^light);
    if(seed&127)return;
    for(uint j=0;j<64;j++){
        float2 uv=sourceSite(j,64,sourceHash(seed+254943u));
        float phi=uv.y*(2*M_PI_F);
        float3 w,v=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);
        checkSegment(scene,a,v,m,prior,walkSupport(shape,m,v,D,r),true);
    }
}
