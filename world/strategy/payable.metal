struct PositiveSupport {LiveSet dark,possible;};
inline LiveSet absent(){return LiveSet{};}
inline void addBits(thread LiveSet &a,LiveSet b){for(uint i=0;i<SW;i++)a.w[i]|=b.w[i];}
inline void removeBits(thread LiveSet &a,LiveSet b){for(uint i=0;i<SW;i++)a.w[i]&=~b.w[i];}
inline void cutPair(thread PositiveSupport &b,DiskBank bank,SourceCap a,float3 n,float h,float eps){
    intersectDisk(b.dark,bank,a,n,h+eps);
    LiveSet other=allLive(); intersectDisk(other,bank,a,-n,-h+eps);
    removeBits(b.possible,other);
}
inline PositiveSupport simpleSides(DiskBank bank,SourceCap a,DomainMask m){
    PositiveSupport u={absent(),allLive()};
    if(m.truth!=0xaaaa&&m.truth!=0xeeee&&m.truth!=0x8888)return u;
    float pad=8e-6f*(1+length(a.origin)+a.dist);
    u.dark=allLive();
    cutPair(u,bank,a,m.edge[0],0,pad);
    if(m.truth==0x8888)cutPair(u,bank,a,m.edge[1],0,pad);
    if(m.truth==0xeeee){
        PositiveSupport v={allLive(),allLive()};
        cutPair(v,bank,a,m.edge[1],0,pad);
        addBits(u.dark,v.dark);addBits(u.possible,v.possible);
    }
    return u;
}
inline PositiveSupport faceSet(device const float4 *p,float3 o,float3 D,float r,float pad,DiskBank bank,SourceCap a){
    PositiveSupport zero={},unknown={absent(),allLive()};
    float3 x=p[0].xyz-o,N=cross(p[1].xyz-p[0].xyz,p[2].xyz-p[0].xyz);
    float l=length(N);if(!(l>0))return unknown;
    N/=l;float h=dot(N,x),s=h<0?-1.f:1.f;N*=s;h=abs(h);
    if(h<=pad)return unknown;
    float z=dot(N,D)-h;if(z < -r-pad)return zero;
    PositiveSupport b={allLive(),allLive()};
    if(z<=r+.0004f+pad){
        intersectDisk(b.dark,bank,a,N,h+.0004f+pad);
        LiveSet no=allLive();intersectDisk(no,bank,a,-N,-h+pad);removeBits(b.possible,no);
    }
    if(h<=.0002f+pad)b.dark=absent();
    uint count=as_type<uint>(p[0].w);
    for(uint j=0;j<count;j++){
        float3 y=p[j+1==count?0:j+1].xyz;
        float3 edge=s*cross(x,y-p[j].xyz);y-=o;
        float size=length(edge);if(!(size>0))return unknown;
        float t=dot(edge,D),eps=pad*(size+(length(x)+length(y))*length(D));
        if(t< -r*size-eps)return zero;
        if(t<=r*size+eps)cutPair(b,bank,a,edge/size,0,eps/size);
        x=y;
    }
    return b;
}
inline PositiveSupport coneSet(BeamReader g,SourceCap a,float r,DiskBank bank){
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    uint top=as_type<uint>(b[0].w),end=as_type<uint>(b[1].w);
    device const float4 *p=b+2*end;
    float3 o=a.origin,D=a.d-.0003f*a.N;
    float pad=4e-6f*(1+length(o)+length(D)),rr=r+pad;
    float3 x=o,l=D-rr,h=D+rr;
    uint resume=0,stop=end,i=top,visited=0;
    PositiveSupport u={};
    while(true){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;x=o;continue;}
        if(++visited>SEARCH_LIMIT){u.possible=allLive();break;}
        float4 low=b[2*i],high=b[2*i+1];
        uint next=as_type<uint>(low.w),ptr=as_type<uint>(high.w);
        if(!domainBox(low.xyz-x-pad,high.xyz-x+pad,l,h)){i=next;continue;}
        if(ptr&0x80000000u){float4 shift=p[ptr&0x7fffffffu];x=o-shift.xyz;resume=next;i=as_type<uint>(shift.w);stop=as_type<uint>(b[2*i].w);continue;}
        if(ptr&0x40000000u){++i;continue;}
        if(ptr){
            PositiveSupport v=faceSet(p+ptr,x,D,r,pad,bank,a);
            addBits(u.dark,v.dark);addBits(u.possible,v.possible);
            if(liveCount(u.dark)==EMITTER_COUNT)break;
        }
        ++i;
    }
    return u;
}
inline float4 node(uint j){
    float3 r=emitterRule[j];return float4(1,sqrt(r.x)*r.yz,r.x);
}
inline float3 direction(SourceCap a,float4 v){
    float q=v.w*a.cap;
    return (a.inside?sqrt(max(0.f,1-v.w)):1-q)*a.k+
        sqrt(a.inside?1.f:a.cap*(2-q))*(v.y*a.X+v.z*a.Y);
}
struct Lobe {float3 c,x,y,z;};
inline float3 lobe(Lobe p,float4 v){return v.x*p.c+v.y*p.x+v.z*p.y+v.w*p.z;}
inline Lobe fit(SourceCap a){
    // Integrate 1,x,y,x²+y² exactly on the supplied indexed set.
    // Three symmetric observations at r²=2/3 plus the centre determine
    // the coefficients. No positivity assumption on the residual.
    float r=sqrt(2.f/3.f),h=.86602540378f*r;
    float3 c=sourceBRDF(a,a.k);
    float3 t=sourceBRDF(a,direction(a,float4(1,r,0,r*r)));
    float3 u=sourceBRDF(a,direction(a,float4(1,-r*.5f,h,r*r)));
    float3 v=sourceBRDF(a,direction(a,float4(1,-r*.5f,-h,r*r)));
    return Lobe{c,(2*t-u-v)/(3*r),(u-v)/(2*h),(.5f*(t+u+v)-1.5f*c)};
}
inline float4 selected(device const float4 *basis,LiveSet bits){
    float4 m=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<SW;j++){
        uint w=bits.w[j];
        if(!w)continue;
        m+=basis[257+j*1025+(w&255)]+basis[513+j*1025+((w>>8)&255)]
          +basis[769+j*1025+((w>>16)&255)]+basis[1025+j*1025+(w>>24)];
    }
    return m;
}
inline float3 costExact(SourceCap a,LiveSet b){
    float3 sum=0;
    #pragma clang loop unroll(disable)
    for(uint k=0;k<SW;k++)for(uint w=b.w[k];w;w&=w-1){
        uint j=32*k+ctz(w);
        sum+=sourceBRDF(a,direction(a,node(j)));
    }
    return sum/float(EMITTER_COUNT);
}
inline float3 price(SourceCap a,DiskBank bank,LiveSet open,uint key){
    uint n=liveCount(open);
    if(!n)return 0;
#if RESPONSE==0
    return costExact(a,open);
#else
    // Exact for sparse positives. Decline clipped and narrow lobes.
    bool narrow=a.cap>.18f*a.aa*max(.1f,1+dot(a.k,a.V));
    if(a.inside||n<=4+CORRECT||narrow||dot(a.N,a.d)<=sqrt(a.r2)||
       sign(dot(a.plane,a.V))*dot(a.plane,a.d)<=sqrt(a.r2)*length(a.plane))
        return costExact(a,open);
    device const float4 *basis=reinterpret_cast<device const float4*>(bank.p+(4352+EMITTER_COUNT)*SW);
    Lobe p=fit(a);
    bool subtract=RESPONSE==1||(RESPONSE==3&&n>EMITTER_COUNT/2);
    LiveSet b=open;
    if(subtract)for(uint k=0;k<SW;k++)b.w[k]=~b.w[k];
    float4 mass=(n==EMITTER_COUNT&&subtract)?float4(0):selected(basis,b);
    float3 sum=subtract?lobe(p,basis[0])-lobe(p,mass):lobe(p,mass);
#if CORRECT>0
    // Independent of visibility and discovery. One uniform index per
    // equal stratum. Zero terms stay zero. Seed stability is deliberate.
    constexpr uint width=EMITTER_COUNT/CORRECT;
    float3 diff=0;
    for(uint k=0;k<CORRECT;k++){
        uint j=k*width+(sourceHash(key+k*2654435761u)&(width-1));
        if(open.w[j>>5]&(1u<<(j&31))){
            float4 v=node(j);
            diff+=sourceBRDF(a,direction(a,v))-lobe(p,v);
        }
    }
    sum+=width*diff;
#endif
    return sum/float(EMITTER_COUNT);
#endif
}
inline float3 domainResponse(instance_acceleration_structure scene,ARC_READER g,SourceCap a,float radius,uint light){
    DomainMask m={};
    uint shape=a.inside?0:domainRead(g,light,a.origin,a.d-.0003f*a.N,radius,m);
    if(shape==3)return 0;
    DiskBank bank=makeBank(g,a,radius);
    PositiveSupport u={absent(),allLive()};
    if(shape==1)u.possible=absent();
    else if(bank.valid){
        if(shape==2)u=simpleSides(bank,a,m);
        else{
#if SEARCH_LIMIT>0
            u=coneSet(g,a,radius,bank);
#endif
            addBits(u.dark,initialDark(bank,a,m));
            addBits(u.possible,u.dark);
        }
    }
    LiveSet open=allLive();
    removeBits(open,u.possible);
    uint tried=0,last=0,lead=0,strength=0;
    #pragma clang loop unroll(disable)
    for(uint k=0;k<SW;k++){
        uint rest=u.possible.w[k]&~u.dark.w[k];
        while(rest){
            uint bit=ctz(rest),j=k*32+bit;
            rest&=rest-1;
            float3 t=emitterRule[j],w;
            float3 v=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
            if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
            uint answer=sampleSupport(shape,m,v);
            if(answer==3)continue;
            float l=length(v);
            if(!answer&&l>.0006f){
                intersector<triangle_data,instancing> pick;
                pick.assume_geometry_type(geometry_type::triangle);
                pick.force_opacity(forced_opacity::opaque);
                pick.accept_any_intersection(true);
                auto hit=pick.intersect(ray(a.origin,v/l,.0002f,l-.0004f),scene,255);
                if(hit.type!=intersection_type::none){
                    if(tried++<HINTS&&bank.valid){
                        uint id=g.b[g.starts[hit.instance_id]+hit.geometry_id].first/3+hit.primitive_id+1;
                        LiveSet covered=blockedBy(g,bank,a,radius,id,last);
                        uint score=1+popcount(covered.w[k]&rest);
                        rest&=~covered.w[k];
                        for(uint h=k+1;h<SW;h++){
                            score+=popcount(covered.w[h]&u.possible.w[h]&~u.dark.w[h]);
                            u.dark.w[h]|=covered.w[h];
                        }
                        if(score>strength){lead=id;strength=score;}
                    }
                    continue;
                }
            }
            open.w[k]|=1u<<bit;
        }
    }
    if(g.primaryClear&&!shape)publishContact(g,light,lead,strength);
    return price(a,bank,open,sourceHash(g.positiveKey+light*0x9e3779b9u+SHIFT));
}
