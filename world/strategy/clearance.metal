// World-space full-segment exclusion from the World convex-face atlas.
// No material, camera or light dependency. See CLEARANCE.md for scope.
#ifndef ASPECT_CLEARANCE
#define ASPECT_CLEARANCE
#ifndef CLEAR_REFINE
#define CLEAR_REFINE 0
#endif
struct ClearCert {
    float4 start,end;
    float4 plane[4];
    uint4 info;
};
inline float clearGap(float4 p,float3 x){return dot(p.xyz,x)+p.w;}
inline bool clearAccept(thread const ClearCert &c,float3 origin,float3 endpoint,float motion){
    if(c.info.x!=1||!(motion>=0))return false;
    bool ok=length(origin-c.start.xyz)+motion<c.start.w&&length(endpoint-c.end.xyz)+motion<c.end.w;
    for(uint j=0;j<4;j++){
        ok&=clearGap(c.plane[j],origin)>motion;
        ok&=clearGap(c.plane[j],endpoint)>motion;
    }
    return ok;
}
inline float clearRank(float4 p,float3 a,float3 b){
    return min(16.f*clearGap(p,a),clearGap(p,b));
}
inline void clearKeep(thread ClearCert &c,float4 p){
    float3 a=c.start.xyz,b=c.end.xyz;
    // A tighter parallel plane subsumes the old one exactly. Preserve
    // the four most limiting supports. Pay all discards in both radii.
    for(uint j=0;j<4;j++)if(all(c.plane[j].xyz==p.xyz)){
        c.plane[j].w=min(p.w,c.plane[j].w);
        return;
    }
    float score=clearRank(p,a,b);
    for(uint j=0;j<4;j++){
        float4 q=c.plane[j];
        float s=clearRank(q,a,b);
        if(score<s){c.plane[j]=p;score=s;p=q;}
    }
    c.start.w=min(c.start.w,clearGap(p,a));
    c.end.w=min(c.end.w,clearGap(p,b));
}
inline void clearAxis(float3 n,float3 a,float3 b,float3 center,float3 width,
                      float pad,thread float4 &best,thread float &score){
    float len=length(n);
    if(!(len>0))return;
    n/=len;
    if(dot(n,a-center)<0)n=-n;
    float4 p=float4(n,-dot(n,center)-dot(abs(n),width)-pad);
    float s=clearRank(p,a,b);
    if(s>score){best=p;score=s;}
}
inline float clearBox(float3 lo,float3 hi,float3 a,float3 b,float pad,thread float4 &best){
    float3 center=(lo+hi)*.5f,width=(hi-lo)*.5f;
    float score=0;
    for(uint j=0;j<3;j++){
        float3 axis=0;axis[j]=1;
        clearAxis(axis,a,b,center,width,pad,best,score);
        clearAxis(cross(b-a,axis),a,b,center,width,pad,best,score);
    }
    return score;
}
// The supplied direction can be approximate. Compute both supports
// over all actual polygon vertices before accepting the separation.
inline void clearSide(device const float4 *p,uint count,float3 shift,float3 n,float3 a,float3 b,
                      float pad,thread float4 &best,thread float &score){
    float len=length(n);
    if(!(len>0))return;
    n/=len;
    float lo=INFINITY,hi=-INFINITY;
    for(uint j=0;j<count;j++){
        float x=dot(n,p[j].xyz+shift);
        lo=min(lo,x);hi=max(hi,x);
    }
    float4 q=dot(n,a)>hi?float4(n,-hi-pad):float4(-n,lo-pad);
    float s=clearRank(q,a,b);
    if(s>score){best=q;score=s;}
}
inline bool clearPolygon(device const float4 *p,float3 shift,float3 a,float3 b,
                         float pad,thread float4 &best){
    uint count=as_type<uint>(p->w);
    float3 n=cross(p[1].xyz-p[0].xyz,p[2].xyz-p[0].xyz);
    float score=0;
    clearSide(p,count,shift,n,a,b,pad,best,score);
    if(score>0)return true;
    for(uint j=0;j<count;j++){
        float3 edge=p[j+1==count?0:j+1].xyz-p[j].xyz;
        clearSide(p,count,shift,cross(edge,b-a),a,b,pad,best,score);
    }
    return score>0;
}
// skipFace/skipGroup may name ONE convex record handled by the caller.
// For such a certificate the caller must intersect or integrate that
// missing record before taking any positive decision.
inline ClearCert clearExcept(device const uint *atlas,float3 origin,float3 endpoint,
                              uint budget,uint skipFace,uint skipGroup){
    ClearCert c={};
    c.start=float4(origin,1e20f);c.end=float4(endpoint,1e20f);
    for(uint j=0;j<4;j++)c.plane[j]=float4(0,0,0,1e20f);
    device const float4 *b=reinterpret_cast<device const float4*>(atlas);
    uint i=as_type<uint>(b[0].w),end=as_type<uint>(b[1].w);
    device const float4 *p=b+2*end;
    uint stop=end,resume=0,group=0;
    float3 shift=0;
    float scale=1+length(origin)+length(endpoint);
    while(true){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;shift=0;continue;}
        if(c.info.w==budget)return c;
        ++c.info.w;
        float4 low=b[2*i],high=b[2*i+1];
        uint next=as_type<uint>(low.w),ptr=as_type<uint>(high.w);
        float3 lo=low.xyz+shift,hi=high.xyz+shift;
        float pad=2e-6f*(scale+length(shift)+length(lo)+length(hi));
        float4 face=0;
        float score=clearBox(lo,hi,origin,endpoint,pad,face);
        bool leaf=ptr&&!(ptr&0xc0000000u);
#if CLEAR_REFINE
        if(score>.005f*length(endpoint-origin)){
#else
        if(score>0){
#endif
            clearKeep(c,face);i=next;continue;
        }
        if(ptr&0x80000000u){
            group=ptr&0x7fffffffu;
            shift=p[group].xyz;resume=next;
            i=as_type<uint>(p[group].w);stop=as_type<uint>(b[2*i].w);
            continue;
        }
        if(!leaf){++i;continue;} // contour nodes still have all ordinary descendants
        if(ptr==skipFace&&group==skipGroup){++i;continue;}
        float4 exact=0;
        if(clearPolygon(p+ptr,shift,origin,endpoint,pad,exact))clearKeep(c,exact);
        else if(score>0)clearKeep(c,face);
        else{c.info.xyz=uint3(3,ptr,group);return c;}
        ++i;
    }
    c.info.x=1;
    return c;
}
inline ClearCert clearTrace(device const uint *atlas,float3 origin,float3 endpoint,uint budget){
    return clearExcept(atlas,origin,endpoint,budget,0,0);
}
#endif
