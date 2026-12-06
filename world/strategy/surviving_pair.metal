// Two discoveries, two cyclic pieces, then a shifted residual batch.
// Remove a closed connected dead interval from one surviving cyclic arc.
inline float4 pairIntersect(float4 p,float2 cut){
    if(cut.y<=0)return p;
    if(cut.y>=1)return 0;
    // The allowed periodic interval starts after the cut. At most its
    // first two copies overlap the unwrapped chart [0,p.y].
    float start=fract(cut.x+cut.y-p.x);
    float2 lo=float2(start-1,start);
    float2 hi=min(float2(p.y),lo+(1-cut.y));
    lo=max(lo,0.f);float2 width=max(0.f,hi-lo);
    return float4(fract(p.x+lo.x),width.x,fract(p.x+lo.y),width.y);
}
inline float pairDraw(float4 p,float u){
    float t=u*(p.y+p.w);
    return fract(t<p.y||p.w==0?p.x+t:p.z+(t-p.y));
}
inline float2 pairMoment(float l,float m){
    return apertureCircle(l+.5f*m)*(sin(M_PI_F*m)*invPi);
}
struct PairSlice {
    ApertureBand band;
    float3 axis,x,y,bias;
    float distance,minT,pad;
    float2 centre;
};
// Exact extremum in a whole band, or fixed-latitude dot product.
// Return the normalized transverse normal and the threshold in its units.
inline float3 pairPlane(PairSlice v,float3 n,float depth){
    float len=length(n);
    if(!(len>1e-12f))return float3(0,0,1);
    n/=len;
    float h=depth+v.pad+dot(n,v.bias);
    float k=dot(v.axis,n);
    float2 p=float2(dot(v.x,n),dot(v.y,n));
    ApertureBand b=v.band;
    float2 g=(h*b.invT-k*b.z)/max(b.s,float2(1e-20f));
    float t=max(g.x,g.y);
#if PAIR_BAND
    if(b.lo==0&&h*b.invT.x-k>=-1e-6f)return float3(0,0,1);
    float A=k-h*v.distance/b.D,B=h*b.r/b.D;
    if(B>0&&A>B){
        float c=sqrt(max(0.f,(A-B)*(A+B)));
        if(b.x.y*c<=A+1e-5f&&b.x.x*c>=A-1e-5f)t=max(t,-sqrt(b.D)*c/b.r);
    }
#endif
    return float3(p,t+5e-6f);
}
inline float pairCross(float2 a,float2 b){return a.x*b.y-a.y*b.x;}
inline float2 pairFirst(float2 a,float2 b){
    // Both angles are in [0,2pi]. First compare semicircles, then winding.
    bool lo=a.y<0,hi=b.y<0;
    return (lo!=hi?lo:pairCross(a,b)<0)?b:a;
}
struct PairRoots {float2 left,right;bool active;};
inline bool pairSide(PairSlice v,float3 n,float depth,thread PairRoots &r){
    float3 plane=pairPlane(v,n,depth);
    float2 p=plane.xy;float h=plane.z;
    float l2=dot(p,p),l=sqrt(l2);
    if(h<=-l)return true;
    if(!(dot(p,v.centre)>h+4e-6f*l))return false;
#if PAIR_TRIG
    float wide=acos(clamp(h/l,-1.f,1.f))*(.5f*invPi)-4e-6f;
    float d=atan2(pairCross(p,v.centre),dot(p,v.centre))*(.5f*invPi);
    float2 span=wide+float2(d,-d);
    if(min(span.x,span.y)<=0)return false;
    r.left=r.active?min(r.left,span):span;
#else
    // Keep roots in homogeneous circle coordinates. Only the final two
    // need angle conversion, independent of the number of face edges.
    float2 q=float2(dot(p,v.centre),pairCross(v.centre,p));
    float2 d=float2(-q.y,q.x)*sqrt(max(0.f,l2-h*h));
    float2 a=(h*q-d)*float2(1,-1),b=h*q+d;
    if((a.x>0&&abs(a.y)<4e-6f*a.x)||(b.x>0&&abs(b.y)<4e-6f*b.x))return false;
    r.left=r.active?pairFirst(r.left,a):a;
    r.right=r.active?pairFirst(r.right,b):b;
#endif
    r.active=true;
    return true;
}
inline float2 pairShadow(BeamReader g,SourceCap a,PairSlice v,uint id,float phi,thread ApertureRecord &log){
    device const float4 *base=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=base+2*as_type<uint>(base[1].w);
    uint links=as_type<uint>(p[0].x),i=id-1;
    if(!links){++log.nolink;return 0;}
    uint key=as_type<uint>(p[links+i/4][i%4]);
    if(!key){++log.nolink;return 0;}
    uint n=as_type<uint>(p[key].w),group=as_type<uint>(p[key+1].w);
    float3 o=a.origin-p[group].xyz;
    v.centre=apertureCircle(phi);
    v.pad=8e-6f*(1+length(o)+length(a.origin)+a.dist);
    float3 A=p[key].xyz-o;
    float3 e=cross(p[key+1].xyz-p[key].xyz,p[key+2].xyz-p[key].xyz);
    if(length(e)<=1e-10f||v.minT<=.0007f){++log.depth;return 0;}
    float3 N=normalize(e);float h=dot(N,A),s=h<0?-1.f:1.f;
    float lo=v.minT-.0003f;
    PairRoots roots={};
    if(abs(h)<=v.pad||!pairSide(v,s*N,abs(h)*lo/(lo-.0004f),roots)||
       (abs(h)<=.0002f+v.pad&&!pairSide(v,-s*N,-(abs(h)-v.pad)*lo/.0002f,roots))){
        ++log.depth;return 0;
    }
    for(uint j=0;j<n;j++){
        float3 d=p[key+(j+1==n?0:j+1)].xyz-p[key+j].xyz;
        if(!pairSide(v,s*cross(p[key+j].xyz-o,d),0,roots)){++log.side;return 0;}
    }
    if(!roots.active)return float2(0,1);
#if PAIR_TRIG
    float2 span=roots.left;
#else
    float2 span=fract(atan2(float2(roots.left.y,roots.right.y),
                            float2(roots.left.x,roots.right.x))*(.5f*invPi))-4e-6f;
#endif
    if(min(span.x,span.y)<=0)return 0;
    return float2(fract(phi-span.x),min(1.f,span.x+span.y));
}
inline float3 pairResidual(instance_acceleration_structure scene,BeamReader g,SourceCap a,float radius,
                           uint light,DomainMask m,uint seed,bool publish,thread ApertureRecord &log){
    float3 sum=0;uint lead=0,strength=0;
    constexpr uint quota=AP_SAMPLES/AP_BANDS;
    #pragma clang loop unroll(disable)
    for(uint b=0;b<AP_BANDS;b++){
        uint salt=sourceHash(seed^sourceHash(b+1729u));
        float x=(b+sourceSite(0,1,salt).x)/AP_BANDS;
        ApertureBand v=apertureBand(a,radius,b);
#if !PAIR_BAND
        float q=x*a.cap,z=1-q,s=sqrt(q*(2-q));
        float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*s*s));
        v.z=z;v.s=s;v.invT=1/t;
#endif
        PairSlice slice={v,a.k,a.X,a.Y,.0003f*a.N,a.dist,1/v.invT.x,0,float2(0)};
        float4 live=float4(0,1,0,0);
        // Two design-only contacts. Never consume a pilot as a draw from
        // the support it selected. Resolve the current longest arc first.
#if PAIR_DISCOVER
        for(uint j=0;j<2;j++){
            if(!(live.y>0))break;
            float phi=fract(live.x+live.y*(j==0?.5f:(live.y<1?.5f:.0f)));
            float q0=PAIR_BAND?(b+.5f)/AP_BANDS:x;
            float3 w;bool visible;++log.probes;
            uint id=apertureRay(scene,g,a,q0,phi,w,visible,log);
            if(!id)continue;
            voteContact(id,lead,strength);
            float2 cut=pairShadow(g,a,slice,id,phi,log);
            if(!(cut.y>0)){++log.declines;continue;}
            ++log.learned;
            if(j==0)live=float4(fract(cut.x+cut.y),1-cut.y,0,0);
            else live=pairIntersect(live,cut);
        }
#endif
        float mass=live.y+live.w;
        log.mass+=mass/AP_BANDS;log.thin+=mass>0&&mass<.0625f;
        float seam=min(abs(fract(live.x+live.y-live.z+.5f)-.5f),
                       abs(fract(live.z+live.w-live.x+.5f)-.5f));
        log.split+=live.y>0&&live.w>0&&seam>2e-6f;
#if AP_AUDIT
        if(log.verify){
            ApertureLaw law={};
            for(uint j=0;j<2;j++){
                float start=live[j*2],end=start+live[j*2+1];
                aperturePiece(law,start,min(1.f,end));
                if(end>1)aperturePiece(law,0,end-1);
            }
#if PAIR_BAND
            apertureCheck(scene,a,v,b,m,law,seed,log);
#else
            ringCheck(scene,a,radius,b,x,law,seed,log);
#endif
        }
#endif
        if(mass<=0){++log.empty;continue;}
        uint n=max(1u,uint(ceil(quota*mass)));
        uint shift=sourceHash(salt+0x11722fu);
        float3 total=0;
        #pragma clang loop unroll(disable)
        for(uint j=0;j<n;j++){
            float2 u=sourceSite(j,n,shift);
            float phi=pairDraw(live,PAIR_BAND?u.y:u.x);
            float q0=PAIR_BAND?(b+u.x)/AP_BANDS:x;
            float3 w;bool visible;
            apertureRay(scene,g,a,q0,phi,w,visible,log);
            if(visible){total+=sourceBRDF(a,w);++log.shade;}
        }
        sum+=total*(mass/n);
    }
    if(publish)publishContact(g,light,lead,strength);
    return sum/AP_BANDS;
}
