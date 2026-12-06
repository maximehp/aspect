// Compare scalar work, a direct SIMD port and one-edge specialization.
// Every path receives the original mask, never prepared integration data.
template<uint Count,uint Law,uint Layout,uint Inspect=0>
inline float3 posPacked(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,
                         device const float2 *angles){
    uint lane=simd_prefix_exclusive_sum(1u);PosDisk d={};bool minus=false;
    bool good=posBuild(a,m,d);PosMom v={};
    if(good){
        if(Layout==2&&d.count>1){
            PosMom inner={};if(lane<d.count)posInternal(d,lane,inner);
            inner.l=simd_sum(inner.l);inner.q=simd_sum(inner.q);
            v=posRims(d,inner,0,minus);
        }else v=posMoment(d,Law==4?1:Law==5?2:0,Layout==2,minus);
        good=posValid(v);
    }
    if(Inspect==1)return float3(!good,minus,max(0.f,v.l.x));
    if(Inspect==4)return v.l;
    if(Inspect==5)return v.q;
    if(!good)return ringRule<64,true>(scene,a,m,angles);
    PosFit p=posFit(a);
    float3 base=posLight(p,v,minus);PosCost cost={};
    float3 correction=0;
    if(Layout||!lane)correction=posCorrection<Count,Law==1,Law==2,Law!=3>(scene,a,m,d,p,
        Layout?lane:0,Layout?32:1,cost);
    if(Inspect==2)return simd_sum(float3(cost.draws,cost.hardware,cost.materials))+float3(0,0,6);
    if(Inspect==3)return simd_sum(float3(cost.positive,cost.negative,0));
    return base+simd_sum(correction);
}

// One lane per launch. A separate true dispatch avoids 31 inactive lanes.
// Failed construction uses ordinary opaque hardware with explicit samples.
template<uint Count,bool Curve,bool Jet=false>
inline float3 posLane(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &m,
                       device const float2 *angles){
    PosDisk d={};bool minus=false;
    if(posBuild(a,m,d)){
        PosMom v={};
        bool ok=Curve&&posSingle(a,m,v,minus);
        if(!ok)v=posMoment(d,0,true,minus);
        if(posValid(v)){
            PosFit p=Jet?posJetFit(a):posFit(a);PosCost cost={};
            float3 value=posLight(p,v,minus);
            // The mixed curved approximation is priced only without
            // a correction. A disk correction needs the matching base.
            if(!Curve)value+=posCorrection<Count,false,false,true>(scene,a,m,d,p,0,1,cost);
            return value;
        }
    }
    float3 out=0;
    for(uint j=0;j<64;j++){
        float q=(j+.5f)/64;
        out+=sourceDisk(scene,a,q,sqrt(q)*(angles[j].x*a.X+angles[j].y*a.Y));
    }
    return out/64;
}

inline float3 posOrdinary(instance_acceleration_structure scene,SourceCap a,device const float2 *angles){
    float3 sum=0;
    for(uint j=0;j<64;j++){
        float q=(j+.5f)/64;
        sum+=sourceDisk(scene,a,q,sqrt(q)*(angles[j].x*a.X+angles[j].y*a.Y));
    }
    return sum/64;
}

// Amortize edge sorting over quadrature panels. Logical launch = one lane.
// A failed curved construction retains the ordinary disk fallback.
template<uint Panels,bool Jet,uint Count=0,uint Fan=0,bool Inspect=false,bool Single=true>
inline float3 posScalar(instance_acceleration_structure scene,SourceCap a,thread const DomainMask &original,
                       device const float2 *angles){
    DomainMask m=original;merged(m);
    bool minus=false,bad=false;
    PosMom v={};
    float3 delta=Count?posZone<(Count?Count:1),true>(scene,a,m):float3(0);
    if(Fan){
        float3 sum=0;
        for(uint i=0;i<=m.size;i++)sum+=posFan<Panels,(Fan?Fan:1)>(a,m,i,bad);
        if(!bad&&all(isfinite(sum)))return sum+delta;
        return posOrdinary(scene,a,angles);
    }
    bool single=Single&&posSingle(a,m,v,minus);
    if(!single){
        minus=nominalOpen(m,(a.dist-sqrt(a.r2))*a.k-.0003f*a.N);
        DomainMask target=m;if(minus)target.truth^=65535;
        v=PosMom{};
        for(uint i=0;i<=m.size;i++){
            PosMom t=curvedOnce<Panels>(a,target,i,bad);
            v.l+=t.l;v.q+=t.q;
        }
        if(minus)v=posDiff(posFull(),v);
    }
    bool fallback=bad||!posValid(v)||(minus&&v.l.x<.0001f);
    if(Inspect)return float3(fallback,single,minus);
    if(fallback)return posOrdinary(scene,a,angles);
    return posLight(Jet?posJetFit(a):posFit(a),v,minus)+delta;
}
