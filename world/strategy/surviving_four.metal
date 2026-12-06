// Four independent polar strata share each observed support. Every edge
// contributes its complete guaranteed dead set, including separated arcs.
// Fold the homogeneous root to one octant. Never evaluate an inverse trig.
inline uint fourOctant(float2 p){
    float2 a=abs(p);
    float x=max(a.x,a.y),y=min(a.x,a.y);
    uint k=uint(y>=.198912367f*x)+uint(y>=.414213562f*x)+uint(y>=.668178638f*x);
    k=a.y>a.x?7-k:k;k=p.x<0?15-k:k;
    return p.y<0?31-k:k;
}
inline uint fourArc(float2 p,float l2,float h){
    float l=sqrt(l2);
    if(h<=-l)return ~0u;
    if(h>=l)return 0;
    float2 d=sqrt(max(0.f,l2-h*h))*float2(-p.y,p.x);
    uint a=fourOctant(h*p-d),b=fourOctant(h*p+d);
    uint n=a==b?(h<0?31:0):((b-a-1)&31);
    uint mask=apertureLow(n),s=(a+1)&31;
    return (mask<<s)|(mask>>((32-s)&31));
}
struct FourBands {
    float4 z0,z1,s0,s1,inv0,inv1,x0,x1;
    float r,D,pad;
};
inline uint4 fourPlane(SourceCap a,FourBands v,float3 n,float4 depth){
    float len=length(n);
    if(!(len>1e-12f))return 0;
    n/=len;
    float4 h=depth+v.pad+.0003f*dot(n,a.N);
    float k=dot(a.k,n);
    float2 p=float2(dot(a.X,n),dot(a.Y,n));
    float4 t=(h*v.inv0-k*v.z0)/max(v.s0,1e-20f);
#if FOUR_BAND
    if(h.x*v.inv0.x-k>=-1e-6f)t.x=2;
    t=max(t,(h*v.inv1-k*v.z1)/v.s1);
    float4 A=k-h*a.dist/v.D,B=h*v.r/v.D;
    float4 c=sqrt(max(float4(0),(A-B)*(A+B)));
    bool4 interior=(B>0)&(A>B)&(v.x1*c<=A+1e-5f)&(v.x0*c>=A-1e-5f);
    t=select(t,max(t,-sqrt(v.D)*c/v.r),interior);
#endif
    t+=8e-6f;
    uint4 mask;
    for(uint j=0;j<4;j++)mask[j]=fourArc(p,dot(p,p),t[j]);
    return mask;
}
inline uint4 fourShadow(BeamReader g,SourceCap a,FourBands v,uint id,thread ApertureRecord &log){
    device const float4 *base=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=base+2*as_type<uint>(base[1].w);
    uint links=as_type<uint>(p[0].x),i=id-1;
    if(!links){++log.nolink;return 0;}
    uint key=as_type<uint>(p[links+i/4][i%4]);
    if(!key){++log.nolink;return 0;}
    uint n=as_type<uint>(p[key].w),group=as_type<uint>(p[key+1].w);
    float3 o=a.origin-p[group].xyz;
    v.pad=8e-6f*(1+length(o)+length(a.origin)+a.dist);
    float3 A=p[key].xyz-o;
    float3 e=cross(p[key+1].xyz-p[key].xyz,p[key+2].xyz-p[key].xyz);
    if(length(e)<=1e-10f){++log.depth;return 0;}
    float3 N=normalize(e);float h=dot(N,A),s=h<0?-1.f:1.f;
    float4 lo=1/v.inv0-.0003f;
    if(abs(h)<=v.pad||any(lo<=.0004f)){++log.depth;return 0;}
    uint4 dead=fourPlane(a,v,s*N,abs(h)*lo/(lo-.0004f));
    if(abs(h)<=.0002f+v.pad)dead&=fourPlane(a,v,-s*N,-(abs(h)-v.pad)*lo/.0002f);
    if(!any(dead!=0)){++log.depth;return 0;}
    for(uint j=0;j<n;j++){
        float3 d=p[key+(j+1==n?0:j+1)].xyz-p[key+j].xyz;
        dead&=fourPlane(a,v,s*cross(p[key+j].xyz-o,d),float4(0));
        if(!any(dead!=0)){++log.side;return 0;}
    }
    return dead;
}
inline float3 fourResidual(instance_acceleration_structure scene,BeamReader g,SourceCap a,float radius,
                           uint light,DomainMask m,uint seed,bool publish,thread ApertureRecord &log){
    float3 sum=0;uint lead=0,strength=0;
    float4 x;uint4 salt;
    FourBands v={};v.r=radius;v.D=a.d2-a.r2;
    for(uint b=0;b<4;b++){
        salt[b]=sourceHash(seed^sourceHash(b+1729u));
        x[b]=(b+sourceSite(0,1,salt[b]).x)*.25f;
#if FOUR_BAND
        ApertureBand y=apertureBand(a,radius,b);
        v.z0[b]=y.z.x;v.z1[b]=y.z.y;v.s0[b]=y.s.x;v.s1[b]=y.s.y;
        v.inv0[b]=y.invT.x;v.inv1[b]=y.invT.y;
        v.x0[b]=y.x.x;v.x1[b]=y.x.y;
#else
        float q=x[b]*a.cap;
        v.z0[b]=1-q;v.s0[b]=sqrt(q*(2-q));
        v.inv0[b]=1/(a.dist*v.z0[b]-sqrt(max(0.f,a.r2-a.d2*v.s0[b]*v.s0[b])));
#endif
    }
    uint4 live=~0u;
    for(uint j=0;j<FOUR_PROBES;j++){
        uint b=(1+2*j)&3;
        if(!live[b]){
            if(!any(live!=0))break;
            b=live.x?0:live.y?1:live.z?2:3;
        }
        ApertureLaw law={};law.live=live[b];
        float phi=apertureDraw(law,fract(.5f+j*.381966f));
        float3 w;bool visible;++log.probes;
        uint id=apertureRay(scene,g,a,FOUR_BAND?(b+.5f)*.25f:x[b],phi,w,visible,log);
        if(id){
            voteContact(id,lead,strength);
            uint4 dead=fourShadow(g,a,v,id,log);
            if(any((dead&live)!=0))++log.learned;else ++log.declines;
            live&=~dead;
        }
    }
    for(uint b=0;b<4;b++){
        ApertureLaw law={};law.live=live[b];law.mass=popcount(law.live)*(1.f/32);
        float mass=law.mass;
        log.mass+=mass*.25f;log.thin+=mass>0&&mass<.0625f;
        log.split+=popcount(law.live&~((law.live<<1)|(law.live>>31)))>1;
#if AP_AUDIT
        if(log.verify){
#if FOUR_BAND
            apertureCheck(scene,a,apertureBand(a,radius,b),b,m,law,seed,log);
#else
            ringCheck(scene,a,radius,b,x[b],law,seed,log);
#endif
        }
#endif
        if(mass<=0){++log.empty;continue;}
        uint n=max(1u,uint(ceil((AP_SAMPLES/4)*mass)));
        uint shift=sourceHash(salt[b]+0x11722fu);
        float3 total=0;
        #pragma clang loop unroll(disable)
        for(uint j=0;j<n;j++){
            float2 u=sourceSite(j,n,shift);
            float phi=apertureDraw(law,FOUR_BAND?u.y:u.x);
            float q=FOUR_BAND?(b+u.x)*.25f:x[b];
            float3 w;bool visible;
            apertureRay(scene,g,a,q,phi,w,visible,log);
            if(visible){total+=sourceBRDF(a,w);++log.shade;}
        }
        sum+=total*(mass/n);
    }
    if(publish)publishContact(g,light,lead,strength);
    return sum*.25f;
}
