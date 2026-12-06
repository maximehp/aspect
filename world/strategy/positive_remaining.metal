// Incomplete visibility. Keep one guaranteed blocked circular segment with
// a closed-form remaining integral and a direct nonuniform sampling map.
// Additional unsupported geometry remains entirely in hardware residuals.
struct PosCap {float2 n;float h;};
inline void posCore(SourceCap a,thread const DomainMask &m,thread PosCap &best){
    if(!m.size)return;
    for(uint j=0;j<m.size;j++)for(uint bits=0;bits<(1u<<m.size);bits++)
        if(((m.truth>>bits)&1u)&&!((m.truth>>(bits|(1u<<j)))&1u))return;
    PosDisk d={};if(!posBuild(a,m,d))return;
    // The source mask is a monotone union of positive conjunctions.
    // Test individually sufficient predicates, then a common opaque core.
    float2 axis=0;
    for(uint i=0;i<d.count;i++){
        float t=d.strip[i].y+1e-5f;
        if((d.truth&(1u<<(1u<<i)))&&t<best.h)best=PosCap{d.n[i],t};
        axis+=d.n[i]*max(.01f,1+t);
    }
    if(d.count<2||length(axis)<1e-5f||!(d.truth&(1u<<((1u<<d.count)-1))))return;
    axis=normalize(axis);float h=-1;
    for(uint i=0;i<d.count;i++){
        float t=d.strip[i].y+1e-5f;
        float c=clamp(dot(axis,d.n[i]),-1.f,1.f);
        if(c<=t)return;
        h=max(h,c*t+sqrt(max(0.f,(1-c*c)*(1-t*t))));
    }
    if(h+1e-5f<best.h)best=PosCap{axis,h+1e-5f};
}
inline float2 posSurvivor(PosCap b,float2 uv,thread float &weight){
    if(b.h>=.30f){weight=1;return posUnit(uv);}
    // z measured along the outward blocking normal. Map [0,1]^2
    // through z+1=(1+h)u^(2/3) and a conditional transverse chord.
    // The leading sqrt(z+1) cancels the derivative singularity.
    float extent=1+b.h,z=extent*pow(uv.x,2.f/3.f)-1;
    weight=(4.f*invPi/3)*extent*sqrt(max(0.f,extent*(1-z)));
    return z*b.n+(2*uv.y-1)*sqrt(max(0.f,1-z*z))*posRot(b.n);
}
inline uint posProbe(instance_acceleration_structure scene,BeamReader g,SourceCap a,float2 x,
                      thread PosCost &c){
    float3 w,seg=sourceSegment(a,dot(x,x),x.x*a.X+x.y*a.Y,w);float len=length(seg);
    ++c.draws;
    if(len<=.0006f)return 0;
    intersector<triangle_data,instancing> pick;
    pick.assume_geometry_type(geometry_type::triangle);
    pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
    ++c.hardware;
    auto hit=pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255);
    if(hit.type==intersection_type::none)return 0;
    uint batch=g.starts[hit.instance_id]+hit.geometry_id;
    return g.b[batch].first/3+hit.primitive_id+1;
}
inline bool posProof(uint id,BeamReader g,SourceCap a,float r,thread uint &last,thread PosCap &b){
    if(!id)return false;
    DomainMask q={};float pad=0;
    uint state=survivorFace(g,a,r,id,last,q,pad);
    if(state==1)posCore(a,q,b);
    return state==3;
}
inline PosDecision posRemaining(instance_acceleration_structure scene,BeamReader g,SourceCap a,
                                float r,thread const DomainMask &m,uint light,bool publish){
    PosDecision z={};z.reason=3;
    if(a.inside||a.dist<=r+.001f||a.nv<=.04f||dot(a.N,a.d)<=r||
       sign(dot(a.plane,a.V))*dot(a.plane,a.d)<=r*length(a.plane))return z;
    z.reason=4;
    if(a.cap>=POS_WIDTH*a.aa*max(.06f,1+dot(a.k,a.V)))return z;
    uint seed=posSeed(a)+light*0x9e3779b9u;
    PosCap b={float2(1,0),1};posCore(a,m,b);
    uint last=0,lead=0;bool blocked=false,lit=false;
    for(uint j=0;j<2;j++){
        float w;float2 x=posSurvivor(b,posLattice(j,2,seed+77),w);
        if(dot(b.n,x)>=b.h)continue;
        uint id=posProbe(scene,g,a,x,z.cost);
        lit|=!id;
        if(!id)continue;
        lead=id;
        if(posProof(id,g,a,r,last,b)){blocked=true;break;}
    }
    if(publish&&lead)publishContact(g,light,lead,1);
    z.reason=0;z.h=b.h;z.axis=b.n;
    if(blocked){z.route=8;z.h=-1;return z;}
    bool dual=POS_DUAL&&lit;
    z.route=(b.h<1?14u:12u)+(dual?1u:0u);
    PosMom v=posFull();bool minus=true;
    if(b.h<0){minus=false;v=posSmall(-b.n,-b.h);}
    else if(b.h<1)v=posDiff(v,posSmall(b.n,b.h));
    PosFit p={};
    if(dual){p=posFit(a);z.cost.materials+=6;z.minus=minus;z.value=posLight(p,v,minus);}
    uint n=max(1u,uint(ceil(POS_QUOTA*clamp(v.l.x,0.f,1.f))));
    // Independent material residual, even when every visibility test is
    // correct. A zero budget here is an explicit approximation.
    if(dual&&POS_MATERIAL){
        for(uint j=0;j<POS_MATERIAL;j++){
            float w;float2 x=posSurvivor(b,posLattice(j,max(1u,uint(POS_MATERIAL)),seed+2171),w);
            ++z.cost.draws;
            if(dot(b.n,x)>=b.h)continue;
            ++z.cost.materials;
            z.value+=(w/float(max(1u,uint(POS_MATERIAL))))*(posResponse(a,x)-posValue(p,x));
        }
    }
    float3 sum=0;
    for(uint j=0;j<n;j++){
        float w;float2 x=posSurvivor(b,posLattice(j,n,seed+5201),w);
        ++z.cost.draws;
        if(dot(b.n,x)>=b.h)continue;
        float3 dir,seg=sourceSegment(a,dot(x,x),x.x*a.X+x.y*a.Y,dir);
        bool open=false;
        if(!m.size||sampleSupport(0,m,seg)!=3){
            z.cost.hardware+=uint(length(seg)>.0006f);
            open=bandClear(scene,a.origin,seg);
        }
        if(open==dual)continue;
        ++z.cost.materials;
        sum+=w*sourceBRDF(a,dir);
    }
    z.value+=(dual?-1.f:1.f)*sum/float(n);
    return z;
}
