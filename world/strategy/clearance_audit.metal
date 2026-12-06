inline void clearBin(SourceCap a,uint k,uint x=0,uint z=0){
    device atomic_uint *p=a.count+3*k;
    if(x)atomic_fetch_add_explicit(p,x,memory_order_relaxed);
    atomic_fetch_add_explicit(p+1,1u,memory_order_relaxed);
    if(z)atomic_fetch_add_explicit(p+2,z,memory_order_relaxed);
}
inline uint clearWhy(thread const ClearRead &q,float3 o,float3 b){
    if(!q.c.info.x||q.c.info.x==3)return 1;
    uint fail=0;
    if(length(o-q.c.start.xyz)>=q.c.start.w)fail|=2;
    if(length(b-q.c.end.xyz)>=q.c.end.w)fail|=8;
    for(uint j=0;j<4;j++){
        if(clearGap(q.c.plane[j],o)<=0)fail|=4;
        if(clearGap(q.c.plane[j],b)<=0)fail|=16;
    }
#if CLEAR_CONTINUE
    uint s=sampleSupport(q.shape,q.obstruction,b-o);
    if(s!=1&&s!=2)fail|=32;
#endif
    return fail;
}
inline void clearAudit(instance_acceleration_structure scene,SourceCap a,uint light,
                       thread const ClearRead &q,thread const ClearRead &p){
    clearBin(a,10);
    uint s=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^as_type<uint>(a.origin.z)^light);
    if(s&127)return;
    uint lit=0,found=0;
    for(uint j=0;j<64;j++){
        float2 uv=sourceSite(j,64,sourceHash(s+254943u));
        float phi=uv.y*(2*M_PI_F);
        float3 w,v=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);
        bool actual=bandClear(scene,a.origin,v);
        bool first=clearUse(q,a.origin,v),next=false;
#if CLEAR_PAIR
        next=clearUse(p,a.origin,v);
#endif
        bool yes=first||next;
        clearBin(a,20+uint(first)+2*uint(next),actual,yes&&!actual);
        lit+=actual;found+=yes&&actual;
        uint fail=clearWhy(q,a.origin,a.origin+v);
        if(fail)clearBin(a,30+ctz(fail),actual);
        for(uint i=0;i<6;i++)if(fail&(1u<<i))clearBin(a,36+i,actual);
    }
    clearBin(a,24+(lit==0?0:lit<=4?1:lit==64?3:2),lit,found);
}
