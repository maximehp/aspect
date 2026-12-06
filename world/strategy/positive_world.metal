// Conditional World lowering. Keep ordinary H outside these exact entry
// conditions. Aggression is an edge budget. Precision is an independent
// response/extent screen and correction budget. Neither screen proves
// appearance. Mandatory hardware fallback remains available.
struct PosDecision {
    uint reason,route;
    bool minus;
    PosCost cost;
    float h;float2 axis;
    float3 value;
};
inline float3 posClear(SourceCap a){
    // One centre and six equally spaced samples at sqrt(2/3). Exact
    // through degree five in area coordinates. No ray segment is made.
    float3 sum=2*sourceBRDF(a,a.k);
    constexpr float x=.816496580927726f,y=.707106781186548f;
    sum+=posResponse(a,float2(x,0))+posResponse(a,float2(-x,0));
    sum+=posResponse(a,float2(.5f*x,y))+posResponse(a,float2(-.5f*x,y));
    sum+=posResponse(a,float2(.5f*x,-y))+posResponse(a,float2(-.5f*x,-y));
    return sum*.125f;
}
// A deterministic relative-error screen under the complete geometric mask.
// Enclose the positive GGX coefficient, multiply by the cosine moment,
// and allow all possible ownership changes in every strip. This is a
// real-arithmetic enclosure, without outward rounding or a hardware proof.
inline bool posRange(SourceCap a,PosMom v,float strip,float3 result,float tolerance){
    float c=1-a.cap,s=sqrt(a.cap*(2-a.cap)),l=sqrt(2*a.cap);
    float nk=dot(a.N,a.k);float2 side=float2(dot(a.N,a.X),dot(a.N,a.Y));
    float2 nl=arcRange(nk,c,s),t=1+arcRange(dot(a.V,a.k),c,s);
    if(nl.x<=1e-5f||t.x<=1e-5f||any(a.diffuse<0)||any(a.f0<0)||any(a.f0>1))return false;
    float2 nh=saturate((dot(a.N,a.V)+nl)*rsqrt(2*t.yx));
    float2 den=nh*nh*(a.aa-1)+1;
    float2 D=a.aa/max(den*den,1e-12f);
    float2 G=.5f/max(nl*a.gv+a.nv*sqrt(nl*nl*(1-a.aa)+a.aa),1e-7f);
    float2 h=1-saturate(sqrt(.5f*t));float2 f=h*h*h*h*h;
    float3 lo=a.f0+(1-a.f0)*f.y,hi=a.f0+(1-a.f0)*f.x;
    float w=nk*(v.l.x-a.cap*(v.q.x+v.q.z))+.5f*(l+s)*dot(side,v.l.yz);
    float delta=.5f*(l-s)*length(side)*v.l.x+min(1.f,strip)*nl.y+4e-6f;
    float3 low=max(0.f,w-delta)*((1-hi)*a.diffuse+lo*(D.x*G.y));
    float3 high=(w+delta)*((1-lo)*a.diffuse+hi*(D.y*G.x));
    return all(result<=(1+tolerance)*low)&&all(result>=(1-tolerance)*high);
}
inline PosDecision posChoose(instance_acceleration_structure scene,SourceCap a,float radius,
                              uint shape,thread const DomainMask &m){
    PosDecision z={};
    z.reason=1;
    if(shape!=1&&shape!=2)return z;
    z.reason=2;
    if((shape==1&&!POS_CLEAR)||(shape==2&&(!POS_PART||m.size>POS_EDGES)))return z;
    z.reason=3;
    if(a.inside||a.dist<=radius+.001f||a.nv<=.04f||dot(a.N,a.d)<=radius||
       sign(dot(a.plane,a.V))*dot(a.plane,a.d)<=radius*length(a.plane))return z;
    z.reason=4;
    if(a.cap>=POS_WIDTH*a.aa*max(.06f,1+dot(a.k,a.V)))return z;
#ifdef POS_KEEP
    // Preserve the previous one-response shortcuts where their cheap
    // admission test succeeds. Charged duplicate test on fallback here.
    bool smooth=a.aa>=.12f&&a.r2<.016f*a.d2&&a.r2>1e-8f*a.d2&&a.dist>radius+.002f&&a.nv>.08f;
    bool strip=m.size==2&&m.truth==0xeeee&&dot(m.edge[0]+m.edge[1],a.d)<-radius*length(m.edge[0]+m.edge[1]);
    z.reason=8;
    if((smooth&&(shape==1||m.size==1||strip))||(shape==1&&arcBound(a,radius,.02f)))return z;
#endif
    if(shape==1){
        z.route=1;
        if(POS_COUNT){
    #ifdef POS_JET
        PosFit p=posJetFit(a);z.cost.materials=1;
#else
        PosFit p=posFit(a);z.cost.materials=6;
#endif
            PosDisk empty={};DomainMask clear={};
            z.value=posApply(p,posFull())+posCorrection<POS_COUNT,POS_FLOOR,false,true>(
                scene,a,clear,empty,p,0,1,z.cost);
        }else{
#ifdef POS_JET
            z.cost.materials=1;z.value=posJetClear(a);
#else
            z.cost.materials=7;z.value=posClear(a);
#endif
            if(POS_BOUND>0&&!posRange(a,posFull(),0,z.value,POS_BOUND)){z.route=0;return z;}
        }
    }else{
        z.reason=5;
        PosDisk d={};
        if(!posBuild(a,m,d))return z;
        bool minus=false;
        PosMom v;
#ifdef POS_ARC
        DomainMask target=m;merged(target);
        if(!posSingle(a,target,v,minus)){
            minus=nominalOpen(target,(a.dist-radius)*a.k-.0003f*a.N);
            if(minus)target.truth^=65535;
            bool bad=false;v=PosMom{};
            for(uint i=0;i<=target.size;i++){
                PosMom t=curvedOnce<4>(a,target,i,bad);
                v.l+=t.l;v.q+=t.q;
            }
            if(bad)return z;
            if(minus)v=posDiff(posFull(),v);
        }
#elif defined(POS_SINGLE)
        if(!posSingle(a,m,v,minus))return z;
#else
        v=posMoment(d,0,true,minus);
#endif
        if(!posValid(v))return z;
        z.reason=6;
        // Keep ordinary ownership near complete disappearance. Recover
        // unresolved slivers rather than interpreting cancellation as zero.
        if(v.l.x<.0001f)return z;
#ifdef POS_JET
        PosFit p=posJetFit(a);z.cost.materials=1;
#else
        PosFit p=posFit(a);z.cost.materials=6;
#endif
        z.minus=minus;z.route=minus?3:2;
        z.value=posLight(p,v,minus)+posCorrection<POS_COUNT,POS_FLOOR,false,true>(
            scene,a,m,d,p,0,1,z.cost);
        if(POS_BOUND>0){
            float strip=0;
            for(uint i=0;i<d.count;i++)strip+=2*invPi*(d.strip[i].y-d.strip[i].x);
            if(!posRange(a,v,strip,z.value,POS_BOUND)){z.route=0;return z;}
        }
    }
    z.reason=7;
    if(!all(isfinite(z.value))){z.route=0;return z;}
    // The full-support estimator must retain both signs. No negative
    // clamping or outcome-dependent fallback before combining light.
    if(!POS_COUNT&&any(z.value<0)){z.route=0;return z;}
    z.reason=0;return z;
}
