// Pull the disk polynomial moments back directly to an exposed spherical
// contour. Cost depends on active arcs, independently of nominal ray count.
inline float2 curvedPoint(SourceCap a,float3 q){
    float3 w=normalize(q);
    return float2(dot(a.X,w),dot(a.Y,w))*rsqrt(a.cap*(1+dot(a.k,w)));
}
inline void curvedArc(SourceCap a,float3 c,float3 b,float3 f,float l,float h,float jump,
                      bool rim,thread PosMom &sum){
    if(rim){
        // The source limb maps to the unit disk. The near side reverses
        // orientation. Integrate the complete angular span analytically.
        float2 x=curvedPoint(a,c+b*cos(l)+f*sin(l));
        float p=atan2(x.y,x.x);PosMom v={};posRim(v,p,p-(h-l));
        sum.l+=jump*v.l;sum.q+=jump*v.q;return;
    }
    constexpr float4 nodes=float4(-.861136311594f,-.339981043585f,.339981043585f,.861136311594f);
    constexpr float4 weights=float4(.347854845137f,.652145154863f,.652145154863f,.347854845137f);
    float halfwidth=.5f*(h-l);
    for(uint i=0;i<4;i++){
        float p=.5f*(l+h)+nodes[i]*halfwidth;
        float u=cos(p),v=sin(p);
        float3 q=c+b*u+f*v,dq=f*u-b*v;
        float inv=rsqrt(dot(q,q));float3 w=q*inv;
        float s=1/(a.cap*(1+dot(a.k,w)));
        float2 x=sqrt(s)*float2(dot(w,a.X),dot(w,a.Y));
        // det(x,x') drops the derivative of the radial normalization.
        float j=jump*halfwidth*weights[i]*invPi*s*inv*dot(cross(a.k,w),dq);
        sum.l+=j*float3(.5f,x/3);sum.q+=(j*.25f)*posQuad(x);
    }
}
// Insert the existing sphere-plane arc ownership walk here.
template<uint Panels,uint Count,uint Degree,bool Fast=false,bool Jet=false>
inline float3 curvedRule(instance_acceleration_structure scene,SourceCap a,
        thread const DomainMask &original,device const float2 *angles){
    DomainMask m=original;merged(m);
    bool minus=nominalOpen(m,(a.dist-sqrt(a.r2))*a.k-.0003f*a.N);
    uint lane=simd_prefix_exclusive_sum(1u);bool bad=false;PosMom v={};
    if(!Fast||!posSingle(a,m,v,minus)){
        minus=nominalOpen(m,(a.dist-sqrt(a.r2))*a.k-.0003f*a.N);
        DomainMask target=m;if(minus)target.truth^=65535;
        PosMom part=curvedEdge<Panels>(a,target,lane,bad);
        v=PosMom{simd_sum(part.l),simd_sum(part.q)};
        if(minus)v=posDiff(posFull(),v);
    }
    if(simd_any(bad)||!posValid(v)||(minus&&v.l.x<.0001f))return ringRule<64,true>(scene,a,original,angles);
    PosFit p=Jet?posJetFit(a):posFit(a);float3 result=posLight(p,v,minus);
    if(Count)result+=zoneResidual<Count,true>(scene,a,m);
    if(Degree){
        uint seed=posSeed(a);float3 correction=0;
        for(uint j=lane;j<Degree;j+=32){
            float2 x=posUnit(posLattice(j,max(Degree,1u),seed));
            float3 w,seg=sourceSegment(a,dot(x,x),x.x*a.X+x.y*a.Y,w);
            if(nominalOpen(m,seg))correction+=sourceBRDF(a,w)-posValue(p,x);
        }
        result+=simd_sum(correction)/float(max(Degree,1u));
    }
    return result;
}
