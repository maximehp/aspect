// Rows hold inward-rounded positive support on the actual spiral rule.
// Negative membership conveys no clearance. Unknown survivors still
// use the ordinary shifted, doubly trimmed hardware query.
#define SW ((EMITTER_COUNT+31)/32)
struct LiveSet {uint w[SW];};
struct DiskBank {device const uint *p;float4 inv;bool valid;};
inline LiveSet allLive(){
    LiveSet b={};
    for(uint i=0;i<SW;i++)b.w[i]=~0u;
#if EMITTER_COUNT%32
    b.w[SW-1]=(1u<<(EMITTER_COUNT%32))-1u;
#endif
    return b;
}
inline uint liveCount(LiveSet b){
    uint n=0;for(uint i=0;i<SW;i++)n+=popcount(b.w[i]);return n;
}
inline uint liveFirst(LiveSet b){
    for(uint i=0;i<SW;i++)if(b.w[i])return 32*i+ctz(b.w[i]);
    return EMITTER_COUNT;
}
inline void intersectDisk(thread LiveSet &b,DiskBank bank,SourceCap a,float3 n,float pad){
    float v=pad+.0003f*dot(n,a.N);
    v=max(v*bank.inv.x,v*bank.inv.y)-dot(n,a.k);
    v=max(v*bank.inv.z,v*bank.inv.w);
    float2 u=float2(dot(n,a.X),dot(n,a.Y));
    float len=length(u);
    if(v< -len)return;
    if(!(v<len)){b=LiveSet{};return;}
    float s=1/(abs(u.x)+abs(u.y));float2 w=u*s;
    uint m=uint(clamp(floor(abs(w.x)*16+.5f),0.f,16.f));
    float2 p=copysign(float2(float(m),float(16-m))/16,w);
    int i=int(ceil((v*s+length(w-p)+.00002f)*32))+32;
    if(i>=64){b=LiveSet{};return;}
    uint side=uint(w.x<0)+2*uint(w.y<0);
    uint row=(side*17+m)*64+uint(max(i,0));
    for(uint k=0;k<SW;k++)b.w[k]&=bank.p[row*SW+k];
}
inline DiskBank makeBank(BeamReader g,SourceCap a,float r){
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    float c=1-a.cap,d=a.dist;
    DiskBank bank={reinterpret_cast<device const uint*>(p+as_type<uint>(p[0].y)),0,
                   d>r+.001f&&c>.05f&&a.cap>1e-10f};
    if(bank.valid)bank.inv=1/float4((d-r)*c,d,sqrt(a.cap*(2-a.cap)),sqrt(2*a.cap)/c);
    return bank;
}
inline LiveSet initialDark(DiskBank bank,SourceCap a,thread const DomainMask &m){
    LiveSet z={};
    if(!bank.valid||!m.size||m.size>2)return z;
    float pad=8e-6f*(1+length(a.origin)+a.dist);
    if(m.truth==0xaaaa||m.truth==0xeeee||m.truth==0x8888){
        z=allLive();intersectDisk(z,bank,a,m.edge[0],pad);
        if(m.truth==0x8888)intersectDisk(z,bank,a,m.edge[1],pad);
        if(m.truth==0xeeee){
            LiveSet y=allLive();intersectDisk(y,bank,a,m.edge[1],pad);
            for(uint k=0;k<SW;k++)z.w[k]|=y.w[k];
        }
    }
    return z;
}
inline LiveSet blockedBy(BeamReader g,DiskBank bank,SourceCap a,float r,uint id,thread uint &last){
    if(!bank.valid)return LiveSet{};
#if STREAM_FACE
    // Lower the ordered convex contact directly into the consuming
    // representation. No truth table or four-plane capacity applies.
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    uint i=id-1,key=as_type<uint>(p[as_type<uint>(p[0].x)+i/4][i%4]);
    if(!key||key==last)return LiveSet{};
    last=key;
    float3 o=a.origin-p[as_type<uint>(p[key+1].w)].xyz,D=a.d-.0003f*a.N;
    float pad=8e-6f*(1+length(o)+length(a.origin)+a.dist);
    if(!(a.dist-r>8*pad))return LiveSet{};
    p+=key;
    float3 x=p[0].xyz-o;
    float3 n=cross(p[1].xyz-p[0].xyz,p[2].xyz-p[0].xyz);
    float l=length(n),h=dot(n,x),s=h<0?-1.f:1.f;
    if(!(l>0&&abs(h)>(.0002f+pad)*l&&s*dot(n,D-x)>(r+.0004f+pad)*l))return LiveSet{};
    LiveSet covered=allLive();
    uint count=as_type<uint>(p[0].w);
    for(uint k=0;k<count;k++){
        float3 y=p[k+1==count?0:k+1].xyz;
        float3 edge=s*cross(x,y-p[k].xyz);
        float size=length(edge),t=dot(edge,D);
        y-=o;
        float eps=pad*(size+(length(x)+length(y))*length(D));
        if(!(size>0&&t>=-r*size-eps))return LiveSet{};
        if(t<=r*size+eps)intersectDisk(covered,bank,a,edge/size,pad);
        x=y;
    }
    return covered;
#else
    DomainMask q={};float pad;
    uint shape=survivorFace(g,a,r,id,last,q,pad);
    if(shape==3)return allLive();
    if(shape!=1)return LiveSet{};
    LiveSet covered=allLive();
    for(uint k=0;k<q.size;k++)intersectDisk(covered,bank,a,q.edge[k],pad);
    return covered;
#endif
}
inline uint chooseSite(DiskBank bank,LiveSet b,uint attempt){
    uint chosen=liveFirst(b);
#if INFORMED
    if(attempt){
        uint best=0;
        // Compete a central and two separated survivors. A dense local
        // neighborhood raises the value of discovering a blocking face.
        for(uint c=0;c<3;c++){
            uint start=(c*EMITTER_COUNT/3),j=EMITTER_COUNT;
            for(uint k=start>>5;k<SW;k++){
                uint v=b.w[k]&(k==start/32?(~0u<<(start&31)):~0u);
                if(v){j=k*32+ctz(v);break;}
            }
            if(j==EMITTER_COUNT)continue;
            uint score=0;
            for(uint k=0;k<SW;k++)score+=popcount(b.w[k]&bank.p[(17*4*64+j)*SW+k]);
            if(score>best){best=score;chosen=j;}
        }
    }
#endif
    return chosen;
}
inline float3 surviving(instance_acceleration_structure scene,BeamReader g,SourceCap a,float radius,
                         uint light,thread const DomainMask &m){
    DiskBank bank=makeBank(g,a,radius);
    LiveSet live=allLive(),gone=initialDark(bank,a,m);
    for(uint k=0;k<SW;k++)live.w[k]&=~gone.w[k];
    float3 sum=0;
    uint last=0,lead=0,strength=0;
    uint budget=PROBES;
#if ECONOMIC
    if(EMITTER_COUNT<16||!bank.valid)budget=0;
#endif
    for(uint i=0;i<budget;i++){
        uint left=liveCount(live);
        if(!left)break;
#if ECONOMIC
        if(left<10||(i>=2&&strength<3))break;
#endif
        uint j=chooseSite(bank,live,i);
        live.w[j>>5]&=~(1u<<(j&31));
        float3 rule=emitterRule[j],w;
        float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0||sampleSupport(0,m,s)==3)continue;
        float len=length(s);
        if(len>.0006f){
            intersector<triangle_data,instancing> pick;
            pick.assume_geometry_type(geometry_type::triangle);
            pick.force_opacity(forced_opacity::opaque);
            pick.accept_any_intersection(true);
            auto hit=pick.intersect(ray(a.origin,s/len,.0002f,len-.0004f),scene,255);
            if(hit.type!=intersection_type::none){
                uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                uint id=g.b[batch].first/3+hit.primitive_id+1;
                LiveSet removed=blockedBy(g,bank,a,radius,id,last);
                for(uint k=0;k<SW;k++)live.w[k]&=~removed.w[k];
                uint score=left-liveCount(live);
                if(score>strength){lead=id;strength=score;}
                continue;
            }
        }
        sum+=sourceBRDF(a,w);
    }
    publishContact(g,light,lead,strength);
    // Only ordinary hardware resolves any surviving candidate. Preserve
    // the original weight including all removed zero terms.
#if COMPACT
    for(uint k=0;k<SW;k++)for(uint rest=live.w[k];rest;rest&=rest-1){
        uint j=k*32+ctz(rest);
#else
    for(uint j=0;j<EMITTER_COUNT;j++){
        if(!(live.w[j>>5]&(1u<<(j&31))))continue;
#endif
        float3 rule=emitterRule[j],w;
        float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0||sampleSupport(0,m,s)==3)continue;
        if(bandClear(scene,a.origin,s))sum+=sourceBRDF(a,w);
    }
    return sum/float(EMITTER_COUNT);
}
