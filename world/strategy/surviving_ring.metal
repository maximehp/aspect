// Intersect cyclic constraints around an observed hit. The nearest loss
// on either side gives a connected dead interval without sorting roots.
struct RingSlice {float3 centre,x,y; float t,phi,pad;};
inline bool ringSide(RingSlice v,float3 n,float depth,thread float2 &span){
    float len=length(n);
    if(!(len>0))return false;
    n/=len;
    float2 p=float2(dot(n,v.x),dot(n,v.y));
    float h=depth+v.pad-dot(n,v.centre),a=length(p);
    if(h<=-a)return true;
    if(!(h<a))return false;
    float wide=acos(clamp(h/a,-1.f,1.f))*(.5f*invPi)-4e-6f;
    float d=fract(.5f+v.phi-atan2(p.y,p.x)*(.5f*invPi))-.5f;
    span=min(span,wide+float2(d,-d));
    return min(span.x,span.y)>0;
}
inline float2 ringShadow(BeamReader g,SourceCap a,RingSlice v,uint id,thread ApertureRecord &log){
    // Only opaque supports linked to the current translated atlas are eligible.
    device const float4 *base=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=base+2*as_type<uint>(base[1].w);
    uint links=as_type<uint>(p[0].x),i=id-1;
    if(!links){++log.nolink;return 0;}
    uint key=as_type<uint>(p[links+i/4][i%4]);
    if(!key){++log.nolink;return 0;}
    uint n=as_type<uint>(p[key].w),group=as_type<uint>(p[key+1].w);
    float3 o=a.origin-p[group].xyz;
    v.pad=8e-6f*(1+length(o)+length(a.origin)+v.t);
    float3 A=p[key].xyz-o;
    float3 e=cross(p[key+1].xyz-p[key].xyz,p[key+2].xyz-p[key].xyz);
    if(length(e)<=1e-10f||v.t<=.0007f){++log.depth;return 0;}
    float3 N=normalize(e);float h=dot(N,A),s=h<0?-1.f:1.f;
    float2 span=1;
    // Bound the fractional far trim with the smallest possible length.
    if(abs(h)<=.0002f+v.pad||!ringSide(v,s*N,abs(h)*(v.t-.0003f)/(v.t-.0007f),span)){++log.depth;return 0;}
    for(uint j=0;j<n;j++){
        float3 d=p[key+(j+1==n?0:j+1)].xyz-p[key+j].xyz;
        if(!ringSide(v,s*cross(p[key+j].xyz-o,d),0,span)){++log.side;return 0;}
    }
    return float2(fract(v.phi-span.x),min(1.f,span.x+span.y));
}
// Remove a nonwrapping interval. Capacity leaves the previous superset.
inline void ringRemove(thread ApertureLaw &r,float l,float h){
    for(int j=int(r.count)-1;j>=0;j--){
        float2 p=r.piece[j];float end=p.x+p.y;
        if(p.x>=h||end<=l)continue;
        bool left=p.x<l,right=end>h;
        if(left&&right){
            if(r.count>=8)continue;
            r.piece[r.count++]=float2(h,end-h);
            r.piece[j].y=l-p.x;
        }else if(left)r.piece[j].y=l-p.x;
        else if(right)r.piece[j]=float2(h,end-h);
        else{--r.count;r.piece[j]=r.piece[r.count];}
    }
}
inline void ringSubtract(thread ApertureLaw &r,float2 cut){
#if AP_KIND==3
    r.live&=~apertureCells(cut);
    r.mass=popcount(r.live)*(1.f/32);
    r.count=popcount(r.live&~((r.live<<1)|(r.live>>31)));
#else
    if(cut.y>=1){r.mass=0;r.count=0;return;}
    ringRemove(r,cut.x,min(1.f,cut.x+cut.y));
    if(cut.x+cut.y>1)ringRemove(r,0,cut.x+cut.y-1);
    r.mass=0;
    for(uint i=0;i<r.count;i++)r.mass+=r.piece[i].y;
#endif
}
inline float3 ringResidual(instance_acceleration_structure scene,BeamReader g,SourceCap a,float radius,
                           uint light,DomainMask m,uint seed,bool publish,thread ApertureRecord &log){
    float3 sum=0;uint lead=0,strength=0;
    constexpr uint quota=AP_SAMPLES/AP_BANDS;
    #pragma clang loop unroll(disable)
    for(uint b=0;b<AP_BANDS;b++){
        uint salt=sourceHash(seed^sourceHash(b+1729u));
        float x=(b+sourceSite(0,1,salt).x)/AP_BANDS;
        float q=x*a.cap,z=1-q,s=sqrt(q*(2-q));
        float t=a.dist*z-sqrt(max(0.f,a.r2-a.d2*s*s));
        RingSlice slice={t*z*a.k-.0003f*a.N,t*s*a.X,t*s*a.Y,t,0,0};
        ApertureLaw law={};law.live=~0u;aperturePiece(law,0,1);
        #pragma clang loop unroll(disable)
        for(uint j=0;j<quota&&law.mass>0;j++){
            float u=float(sourceHash(salt+0x47211u+j)>>8)*0x1p-24f;
            float phi=apertureDraw(law,u);
            float3 w;bool visible;
            uint id=apertureRay(scene,g,a,x,phi,w,visible,log);
            if(visible){sum+=law.mass*sourceBRDF(a,w);++log.shade;}
#if AP_RING>1
            if(id){
                voteContact(id,lead,strength);
                slice.phi=phi;
                float2 cut=ringShadow(g,a,slice,id,log);
                float old=law.mass;
                if(cut.y>0)ringSubtract(law,cut);
                if(law.mass<old)++log.learned;else ++log.declines;
            }
#endif
        }
        log.mass+=law.mass/AP_BANDS;
        uint parts=law.count;
#if AP_KIND!=3
        bool lo=false,hi=false;
        for(uint j=0;j<law.count;j++){
            lo|=law.piece[j].x==0;
            hi|=law.piece[j].x+law.piece[j].y>=1;
        }
        if(parts>1&&lo&&hi)--parts;
#endif
        log.split+=parts>1;
        log.thin+=law.mass>0&&law.mass<.0625f;
        log.empty+=law.mass==0;
#if AP_AUDIT
        if(log.verify)ringCheck(scene,a,radius,b,x,law,seed,log);
#endif
    }
    if(publish)publishContact(g,light,lead,strength);
    return sum/AP_SAMPLES;
}
