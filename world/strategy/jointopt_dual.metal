// Alternative construction from the finite luminous surface. Parameter s
// is the cosine at the sphere centre relative to the axis toward receiver.
// dω = r²(ds dφ)(d s-r)/length³. Return a site in the common solid-angle
// disk and convert its measure. In a mixture either technique may generate
// the same endpoint, including if near a changing apparent silhouette.
inline float3 joSite(SourceCap a,uint j,uint seed,thread bool &rev){
    float2 uv=jointUV(j,seed);
    if(a.inside||a.dist<1.002f*sqrt(a.r2)){rev=false;return float3(uv,1);}
    float d=a.dist,r=sqrt(a.r2),s0=r/d;
    rev=JO_SURFACE==1||((sourceHash(seed^sourceHash(j+0x1c69b3f7u))&1u)!=0);
    float s,len;
    if(rev){
        float x=dot(uv,uv);s=1-(1-s0)*x;
        float y=r*sqrt(max(0.f,1-s*s)),z=d-r*s;
        len=sqrt(y*y+z*z);
        float t=y*y/(len*(len+z)*a.cap);
        uv*=sqrt(t/max(x,1e-20f));
    }else{
        float q=dot(uv,uv)*a.cap;
        float h=d*d*q*(2-q);
        len=d*(1-q)-sqrt(max(0.f,r*r-h));
        s=(d-len*(1-q))/r;
    }
    float weight=(r*r*(1-s0)/a.cap)*max(0.f,d*s-r)/(len*len*len);
    return float3(uv,JO_SURFACE==1?weight:2*weight/(1+weight));
}
inline JointMask joSecond(BeamReader g,SourceCap a,uint2 id,bool side,uint2 first){
    uint2 l=joSend(g,id,!side&&any(id!=first)),r=joSend(g,id,side&&any(id!=first));
    return joMask(g,a,side?l:r);
}
inline float3 joUnion(thread JointMask &a,thread JointMask &b){
    float3 ma=joMeasure(a),mb=joMeasure(b);
    if(ma.x<0){a.live=4;ma=0;}
    if(mb.x<0){b.live=4;mb=0;}
    if(!a.valid||a.live>3)return mb;
    if(!b.valid||b.live>3)return ma;
    float3 p[6];
    for(uint i=0;i<a.live;i++)p[i]=a.cut[i];
    for(uint i=0;i<b.live;i++)p[a.live+i]=b.cut[i];
    float3 overlap=joIntegral(p,a.live+b.live);
    if(overlap.x<0){b.live=4;return ma;}
    return ma+mb-overlap;
}
inline float3 jointDual(instance_acceleration_structure scene,BeamReader g,SourceCap a,uint light){
    uint seed=sourceHash(g.jointPixel^(0x9125a133u*(1+light))^(SOURCE_SEED*0x74a31f69u));
    bool side=((g.jointPixel^(g.jointPixel/3840))&1u)!=0;
    bool rev=false;
#if JO_SURFACE
    float3 s=joSite(a,0,seed,rev);
#else
    float3 s=float3(jointUV(0,seed),1);
#endif
    uint2 id=0;JointMask none={};
    float3 sum=s.z*joTrace(scene,g,a,s.xy,rev,none,none,id);
    JointMask c={},q={},localMask={};
    float3 exact=float3(1,0,0),sampled=0;
#if JO_FIT
    uint2 left=joSend(g,id,!side),right=joSend(g,id,side);
    c=joMask(g,a,side?left:right);
    q=joSecond(g,a,id,side,side?right:left);
    exact-=joUnion(c,q);
    if(!(joInside(c,s.xy)||joInside(q,s.xy)))sampled+=s.z*float3(1,s.xy);
    localMask=joMask(g,a,id);
#endif
    #pragma clang loop unroll(disable)
    for(uint j=1;j<EMITTER_COUNT;j++){
#if JO_SURFACE
        s=joSite(a,j,seed,rev);
#else
        s=float3(jointUV(j,seed),1);
#endif
#if JO_FIT
        if(!(joInside(c,s.xy)||joInside(q,s.xy)))sampled+=s.z*float3(1,s.xy);
        if(localMask.valid){
            float3 w,v=sourceSegment(a,dot(s.xy,s.xy),s.x*a.X+s.y*a.Y,w);
            if(joBlocks(localMask,v))continue;
        }
#endif
        uint2 next=0;sum+=s.z*joTrace(scene,g,a,s.xy,rev,c,q,next);
#if JO_FIT
        if(next.x&&j<8&&j+1<EMITTER_COUNT){
            JointMask h=joMask(g,a,next);
            if(h.valid)localMask=h;
        }
#endif
    }
    float3 result=sum/EMITTER_COUNT;
#if JO_FIT
    if(!a.inside&&dot(a.N,a.k)>.08f){
        float3 diff=exact-sampled/EMITTER_COUNT;
        float2 slope=sqrt(2*a.cap)*float2(dot(a.N,a.X),dot(a.N,a.Y))/dot(a.N,a.k);
        result+=sourceBRDF(a,a.k)*(diff.x+dot(diff.yz,slope));
    }
#endif
    return result;
}
