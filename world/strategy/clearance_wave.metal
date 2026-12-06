// One traversal per active SIMD-group on a real nominal site. Every
// unrecognized segment still runs through the unchanged hardware path.
inline ClearCert clearPublish(ClearCert c){
    c.start=simd_broadcast_first(c.start);
    c.end=simd_broadcast_first(c.end);
    c.info=simd_broadcast_first(c.info);
    for(uint k=0;k<4;k++)c.plane[k]=simd_broadcast_first(c.plane[k]);
    return c;
}
inline float3 clearPoint(SourceCap a,uint j){
    float3 r=emitterRule[j],w;
    return a.origin+sourceSegment(a,r.x,sqrt(r.x)*(r.y*a.X+r.z*a.Y),w);
}
inline float clearInterest(thread const ClearCert &c,device const uint *atlas,float3 o,float3 q){
    if(c.info.x==1){
        // Prefer points outside the previous region but near its frontier.
        float t=c.end.w-length(q-c.end.xyz);
        for(uint j=0;j<4;j++)t=min(t,clearGap(c.plane[j],q));
        return t>0?-1e12f:t;
    }
    if(c.info.x!=3)return 0;
    device const float4 *p=reinterpret_cast<device const float4*>(atlas)+2*atlas[7];
    // Search beyond the last failed face. Prefer robust clearance.
    float4 h=0;
    return clearPolygon(p+c.info.y,p[c.info.z].xyz,o,q,0,h)?
        max(0.f,clearGap(h,q)):-1.f;
}
inline ClearCert clearScout(device const uint *atlas,SourceCap a,uint j,thread const ClearCert &prior){
    ClearCert c={};
    if(simd_is_first()){
        float3 q=clearPoint(a,j);
#if CLEAR_SEEK
        if(j!=0){
            float best=clearInterest(prior,atlas,a.origin,q);
            for(uint k=8;k<64;k+=8){
                float3 x=clearPoint(a,k);
                float t=clearInterest(prior,atlas,a.origin,x);
                if(t>best){best=t;q=x;}
            }
        }
#endif
        c=clearTrace(atlas,a.origin,q,CLEAR_BUDGET);
    }
    return clearPublish(c);
}
struct ClearRead {
    ClearCert c;
    DomainMask obstruction;
    uint shape;
};
inline ClearRead clearPrepare(ClearCert c,device const uint *atlas,float3 o,float3 D,float r){
    ClearRead q={};q.c=c;q.shape=1;
#if CLEAR_CONTINUE
    if(c.info.x==1&&c.info.y){
        device const float4 *p=reinterpret_cast<device const float4*>(atlas)+2*atlas[7];
        q.shape=domainFace(p+c.info.y,o-p[c.info.z].xyz,D,r,
                           2e-6f*(1+length(o)+length(D)),q.obstruction);
        if(q.shape==1&&q.obstruction.size)q.shape=2;
    }
#endif
#if CLEAR_FAST
    if(q.c.info.x==1){
        bool valid=length(o-c.start.xyz)<c.start.w;
        bool done=length(o+D-c.end.xyz)+r+2e-5f*(1+length(o)+length(D))<c.end.w;
        for(uint j=0;j<4;j++){
            valid&=clearGap(c.plane[j],o)>0;
            done&=clearGap(c.plane[j],o+D)>r+2e-5f*(1+length(o)+length(D));
        }
        q.c.info.x=valid?(done?2u:1u):0u;
    }
#endif
    return q;
}
inline bool clearUse(thread const ClearRead &q,float3 o,float3 v){
    if(!q.c.info.x||q.c.info.x==3)return false;
#if CLEAR_CONTINUE
    if(sampleSupport(q.shape,q.obstruction,v)!=1&&sampleSupport(q.shape,q.obstruction,v)!=2)return false;
#endif
    float3 b=o+v;
#if CLEAR_SINGLE
    return all(o==q.c.start.xyz)&&all(b==q.c.end.xyz);
#elif CLEAR_SEED_ONLY
    if(!all(o==q.c.start.xyz)||!all(b==q.c.end.xyz))return false;
#endif
#if CLEAR_FAST
    if(q.c.info.x==2)return true;
    bool ok=length(b-q.c.end.xyz)<q.c.end.w;
    for(uint j=0;j<4;j++)ok&=clearGap(q.c.plane[j],b)>0;
    return ok;
#else
    return clearAccept(q.c,o,b,0);
#endif
}
