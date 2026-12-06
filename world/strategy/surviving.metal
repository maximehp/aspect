// Monotone shadow Boolean over up to four inward planes at a shifted launch.
// No geometric complement is assumed clear. See SURVIVING.md.
struct ApertureRecord {
    uint rays,hits,learned,declines,empty,split,probes,shade,nolink,depth,side;
    float mass,positive,negative,thin;
#if AP_AUDIT
    uint verify,lit,excluded,falseDead,violations,reference,cv;
    float3 ref[2],bound,ring,bad;
#endif
};
inline bool apertureMonotone(uint t){
    return !( (t&~(t>>1)&0x5555u)|(t&~(t>>2)&0x3333u)|
              (t&~(t>>4)&0x0f0fu)|(t&~(t>>8)&0x00ffu) );
}
inline void apertureLearn(BeamReader g,SourceCap a,float r,uint raw,thread uint &last,
                          thread DomainMask &m,thread ApertureRecord &log){
    if(!raw||m.truth==65535)return;
    DomainMask q={};float pad=0;
    uint state=survivorFace(g,a,r,raw,last,q,pad);
    if(state==3){m.truth=65535;++log.learned;return;}
    if(state!=1){++log.declines;return;}
    uint used=m.size,required=0;
    for(uint i=0;i<q.size;i++){
        uint k=0;
        while(k<used&&!all(m.edge[k]==q.edge[i]))++k;
        if(k==4){++log.declines;return;}
        if(k==used)m.edge[used++]=q.edge[i];
        required|=1u<<k;
    }
    m.size=used;
    uint bits=65535;
    if(required&1)bits&=0xaaaa;
    if(required&2)bits&=0xcccc;
    if(required&4)bits&=0xf0f0;
    if(required&8)bits&=0xff00;
    if(bits&~m.truth)++log.learned;
    m.truth|=bits;
}
struct ApertureBand {
    float2 z,s,invT,x;
    float lo,step,r,D;
};
inline ApertureBand apertureBand(SourceCap a,float radius,uint b){
    ApertureBand v;
    v.step=a.cap/AP_BANDS;v.lo=b*v.step;v.r=radius;v.D=a.d2-a.r2;
    float2 q=float2(v.lo,min(a.cap,v.lo+v.step));
    v.z=1-q;v.s=sqrt(q*(2-q));
    // The discriminant vanishes at the rim. Factor its small difference.
    float2 root=a.dist*sqrt(max(float2(0),(a.cap-q)*(2-a.cap-q)));
    v.invT=(a.dist*v.z+root)/v.D;
    v.x=radius*v.z/(sqrt(v.D)*max(v.s,float2(1e-20f)));
    return v;
}
// Closed arcs where the edge is positive for EVERY latitude of this band.
// For x=r*cot(theta)/sqrt(D), threshold is sqrt(D)/r times
// -A*x+B*sqrt(x*x-1). Endpoints and at most one maximum suffice.
inline float2 apertureCut(SourceCap a,ApertureBand v,float3 e){
    float h=dot(e,.0003f*a.N)+6e-6f*(1+a.dist+v.r);
    float k=dot(e,a.k),A=k-h*a.dist/v.D,B=h*v.r/v.D;
    float2 g=(h*v.invT-k*v.z)/max(v.s,float2(1e-20f));
    if(v.lo==0&&h*v.invT.x-k>=-1e-6f)return 0;
    float t=max(g.x,g.y);
    if(B>0&&A>B){
        float c=sqrt(max(0.f,(A-B)*(A+B)));
        if(v.x.y*c<=A+1e-5f&&v.x.x*c>=A-1e-5f)t=max(t,-sqrt(v.D)*c/v.r);
    }
    float2 p=float2(dot(e,a.X),dot(e,a.Y));
    float l=length(p);
    t+=4e-6f;
    if(t>=l)return 0;
    if(t<=-l)return float2(0,1);
    float halfArc=max(0.f,acos(clamp(t/l,-1.f,1.f))*(.5f*invPi)-4e-6f);
    return float2(fract(atan2(p.y,p.x)*(.5f*invPi)-halfArc),2*halfArc);
}
struct ApertureLaw {
    float2 piece[9];
    float mass,wide,center;
    float2 moment;
    uint count,live;
};
inline uint apertureLow(uint n){return n==32?~0u:((1u<<(n&31))-1u);}
inline uint apertureCells(float2 cut){
    if(cut.y>=1)return ~0u;
    int lo=int(ceil(32*cut.x)),hi=int(floor(32*(cut.x+cut.y)));
    if(hi<=lo)return 0;
    uint w=apertureLow(uint(hi-lo)),s=uint(lo)&31u;
    return (w<<s)|(w>>((32u-s)&31u));
}
inline uint apertureMix(uint a,uint b,uint mask){return (a&~mask)|(b&mask);}
inline uint apertureTruth(uint t,uint4 v){
    // Shannon expansion on 32 azimuth bins in parallel.
    uint band[8];
    for(uint j=0;j<8;j++){
        uint u=t>>(2*j);
        band[j]=(u&1?~0u:0u)&~v.x;
        band[j]|=(u&2?~0u:0u)&v.x;
    }
    return apertureMix(apertureMix(apertureMix(band[0],band[1],v.y),apertureMix(band[2],band[3],v.y),v.z),
                  apertureMix(apertureMix(band[4],band[5],v.y),apertureMix(band[6],band[7],v.y),v.z),v.w);
}
inline float2 apertureCircle(float p){
    float c,s=sincos((2*M_PI_F)*p,c);
    return float2(c,s);
}
inline void aperturePiece(thread ApertureLaw &r,float l,float h){
    if(!(h>l))return;
    float width=h-l;
    r.piece[r.count++]=float2(l,width);
    r.mass+=width;
    if(width>r.wide){r.wide=width;r.center=(l+h)*.5f;}
#if AP_CV
    r.moment+=apertureCircle((l+h)*.5f)*(sin(M_PI_F*width)*invPi);
#endif
}
inline ApertureLaw apertureLaw(SourceCap a,ApertureBand v,thread const DomainMask &m){
    ApertureLaw r={};
    if(m.truth==65535)return r;
    if(!m.truth||AP_KIND<=1){
        r.live=~0u;aperturePiece(r,0,1);return r;
    }
#if AP_KIND==3
    uint4 dead=0;
    for(uint j=0;j<m.size;j++)dead[j]=apertureCells(apertureCut(a,v,m.edge[j]));
    if(m.truth==0xaaaa)r.live=~dead.x;
    else if(m.truth==0xeeee)r.live=~(dead.x|dead.y);
    else if(m.truth==0x8888)r.live=~(dead.x&dead.y);
    else r.live=~apertureTruth(m.truth,dead);
    r.mass=popcount(r.live)*(1.f/32);
    r.count=popcount(r.live&~((r.live<<1)|(r.live>>31)));
#else
#if AP_CHEAP
    if(m.size==1&&m.truth==0xaaaa){
        float2 e=apertureCut(a,v,m.edge[0]);
        float lo=fract(e.x+e.y);
        // Linearize at the seam so the same validation reader applies.
        if(lo<=e.x)aperturePiece(r,lo,e.x);
        else{aperturePiece(r,0,e.x);aperturePiece(r,lo,1);}
        if(!e.y){r=ApertureLaw{};aperturePiece(r,0,1);}
        return r;
    }
#endif
    float cut[8];uint flip[8],n=0,bits=0;
    for(uint j=0;j<m.size;j++){
        float2 e=apertureCut(a,v,m.edge[j]);uint k=1u<<j;
        if(e.y<=0)continue;
        if(e.y>=1){bits|=k;continue;}
        float end=e.x+e.y;
        if(end>=1){bits|=k;end-=1;}
        for(uint u=0;u<2;u++){
            float x=u?end:e.x;
            uint i=n++;
            while(i&&cut[i-1]>x){cut[i]=cut[i-1];flip[i]=flip[i-1];--i;}
            cut[i]=x;flip[i]=k;
        }
    }
    float start=0;
    bool open=!((m.truth>>bits)&1u);
    for(uint j=0;j<n;j++){
        bits^=flip[j];
        bool next=!((m.truth>>bits)&1u);
        if(open&&!next)aperturePiece(r,start,cut[j]);
        if(!open&&next)start=cut[j];
        open=next;
    }
    if(open)aperturePiece(r,start,1);
#endif
    return r;
}
inline float apertureDraw(thread const ApertureLaw &r,float u){
#if AP_KIND==3
    uint bits=r.live,base=0;
    float t=u*float(popcount(bits));
    uint j=min(uint(t),popcount(bits)-1);
    for(uint width=16;width;width>>=1){
        uint left=popcount(bits&apertureLow(width));
        if(j>=left){j-=left;base+=width;bits>>=width;}
    }
    return (float(base)+fract(t))*(1.f/32);
#else
    float t=u*r.mass;
    for(uint j=0;j<r.count;j++){
        float2 p=r.piece[j];
        if(t<p.y||j+1==r.count)return p.x+clamp(t,0.f,p.y);
        t-=p.y;
    }
    return 0;
#endif
}
inline float apertureMean(SourceCap a,ApertureBand v,thread const ApertureLaw &r){
    float angle=2*atan2(v.s.y-v.s.x,v.z.x+v.z.y);
    float delta=angle<.08f?angle*angle*angle*(1.f/6-angle*angle/120):angle-sin(angle);
    float q=v.lo,w=q+v.step;
    float transverse=.5f*(delta+(q+w-q*w+v.s.x*v.s.y)*sin(angle))/v.step;
    return dot(a.N,a.k)*(1-q-.5f*v.step)*r.mass+
           transverse*dot(float2(dot(a.N,a.X),dot(a.N,a.Y)),r.moment);
}
inline float3 apertureLimit(SourceCap a,ApertureBand v){
    // Per-unit-band upper bound on sourceBRDF. Multiply by surviving
    // azimuth measure before using. Supports the admitted World materials.
    float2 nl=arcRange(dot(a.N,a.k),v.z.y,v.s.y);
    float2 t=1+arcRange(dot(a.V,a.k),v.z.y,v.s.y);
    float nh=t.x>1e-8f?saturate((dot(a.N,a.V)+nl.y)*rsqrt(2*t.x)):1;
    float den=nh*nh*(a.aa-1)+1;
    float D=a.aa/max(den*den,1e-12f);
    float n=max(0.f,nl.x);
    float G=.5f/max(n*a.gv+a.nv*sqrt(n*n*(1-a.aa)+a.aa),1e-7f);
    return max(0.f,nl.y)*(max(a.diffuse,0.f)+D*G);
}
inline uint apertureRay(instance_acceleration_structure scene,BeamReader g,SourceCap a,
                        float q,float azimuth,thread float3 &w,thread bool &visible,
                        thread ApertureRecord &log){
    float2 p=apertureCircle(azimuth);
    float3 segment=sourceSegment(a,q,sqrt(q)*(p.x*a.X+p.y*a.Y),w);
    visible=false;
    if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)return 0;
    float len=length(segment);
    if(len<=.0006f){visible=true;return 0;}
    intersector<triangle_data,instancing> pick;
    pick.assume_geometry_type(geometry_type::triangle);
    pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
    auto hit=pick.intersect(ray(a.origin,segment/len,.0002f,len-.0004f),scene,255);
    ++log.rays;
    if(hit.type==intersection_type::none){visible=true;return 0;}
    ++log.hits;
    uint batch=g.starts[hit.instance_id]+hit.geometry_id;
    return g.b[batch].first/3+hit.primitive_id+1;
}
inline uint apertureSeed(SourceCap a,uint light){
    return sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
        sourceHash(as_type<uint>(a.origin.z)+light));
}
// Aperture reference helpers
inline float3 apertureResidual(instance_acceleration_structure scene,BeamReader g,SourceCap a,float radius,
                               uint light,DomainMask m,uint seed,bool publish,thread ApertureRecord &log){
    if(!apertureMonotone(m.truth))m=DomainMask{};
    if(AP_KIND==0)m=DomainMask{};
    float3 sum=0,model=0;
#if AP_CV
    if(dot(a.N,a.d)>radius&&dot(a.N,a.k)>.15f&&sign(dot(a.plane,a.V))*dot(a.plane,a.d)>radius*length(a.plane))
        model=sourceBRDF(a,a.k)/dot(a.N,a.k);
#endif
    uint last=0,lead=0,strength=0;
    constexpr uint quota=AP_SAMPLES/AP_BANDS;
#if AP_CHEAP
    // Two paid, non-estimating contacts can erase an entire shadow.
    // Aim first at the broadest surviving central arc, then farther out.
    for(uint j=0;j<2&&m.truth!=65535;j++){
        uint b=j?(3u*AP_BANDS)/4:0u;
        ApertureBand v=apertureBand(a,radius,b);
        ApertureLaw law=apertureLaw(a,v,m);
        if(law.mass<=0)continue;
        float3 w;bool visible;++log.probes;
        float phi=apertureDraw(law,fract(.5f+.381966f*j));
        uint id=apertureRay(scene,g,a,(b+.5f)/AP_BANDS,phi,w,visible,log);
        if(id){voteContact(id,lead,strength);apertureLearn(g,a,radius,id,last,m,log);}
    }
#endif
    #pragma clang loop unroll(disable)
    for(uint b=0;b<AP_BANDS;b++){
#if AP_AUDIT
        if(!log.verify&&m.truth==65535)break;
#else
        if(m.truth==65535)break;
#endif
        ApertureBand v=apertureBand(a,radius,b);
        ApertureLaw law=apertureLaw(a,v,m);
#if AP_SEEK
        // Independent design observation. Never count it as quadrature.
        if(law.mass>0&&b<2&&m.size<4){
            float3 w;bool visible;++log.probes;
            uint id=apertureRay(scene,g,a,(b+.5f)/AP_BANDS,law.center,w,visible,log);
            if(id){voteContact(id,lead,strength);apertureLearn(g,a,radius,id,last,m,log);law=apertureLaw(a,v,m);}
        }
#endif
#if AP_AUDIT
        if(log.verify){
            log.cv=any(model!=0);
            apertureCheck(scene,a,v,b,m,law,seed,log);
        }
#endif
        log.mass+=law.mass/AP_BANDS;
        uint components=law.count;
#if AP_KIND!=3
        if(components>1&&law.piece[0].x==0&&
           law.piece[components-1].x+law.piece[components-1].y>=1)--components;
#endif
        log.split+=components>1;
        log.thin+=law.mass>0&&law.mass<.0625f;
        if(!(law.mass>0)){++log.empty;continue;}
#if AP_CHEAP
        uint count=max(1u,uint(ceil(quota*law.mass)));
#else
        constexpr uint count=quota;
#endif
        float3 contribution=0;
        uint next=0,votes=0;
        uint salt=sourceHash(seed^sourceHash(b+1729u));
        #pragma clang loop unroll(disable)
        for(uint j=0;j<count;j++){
            float2 u=sourceSite(j,count,salt);
            float q=(b+u.x)/AP_BANDS,phi=apertureDraw(law,u.y);
#if AP_KIND==1
            float2 sc=apertureCircle(phi);float3 dir;
            float3 seg=sourceSegment(a,q,sqrt(q)*(sc.x*a.X+sc.y*a.Y),dir);
            if(m.size&&sampleSupport(0,m,seg)==3)continue;
#endif
            float3 w;bool visible;
            uint id=apertureRay(scene,g,a,q,phi,w,visible,log);
            if(id)voteContact(id,next,votes);
            float3 value=0;
            if(visible){value=sourceBRDF(a,w);++log.shade;}
            float3 correction=value-model*dot(a.N,w);
            log.positive+=max(0.f,correction.x)*law.mass/(AP_BANDS*count);
            log.negative+=min(0.f,correction.x)*law.mass/(AP_BANDS*count);
            contribution+=correction;
        }
        sum+=law.mass*(contribution/count);
#if AP_CV
        sum+=model*apertureMean(a,v,law);
#endif
        if(next){voteContact(next,lead,strength);
            if(AP_KIND!=0)apertureLearn(g,a,radius,next,last,m,log);
        }
    }
    if(publish)publishContact(g,light,lead,strength);
    return sum/AP_BANDS;
}
