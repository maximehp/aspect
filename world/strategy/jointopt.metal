// Opaque binary shadows. The first measured contact along an oriented
// segment gives a proposed depth. No absence of other surfaces is inferred.
struct JointObs {
    float3 sum;
    float hits,depth,valid;
    float2 open,dark;
};
inline float2 jointUV(uint j,uint seed){
    float2 q=sourceSite(j,EMITTER_COUNT,seed);
    float phi=2*M_PI_F*q.y;
    return sqrt(q.x)*float2(cos(phi),sin(phi));
}
inline float jointArea(float h){
    h=clamp(h,-1.f,1.f);
    return (acos(-h)+h*sqrt(max(0.f,1-h*h)))*invPi;
}
struct JointLaw {float2 axis;float offset,area,local,weight;};
inline JointLaw jointFit(SourceCap a,JointObs o,bool take){
    JointLaw law={};
    float r=sqrt(a.r2),w=take?1.f:0.f;
    float3 rel=-a.d+.0003f*a.N;
    float3 centre=simd_sum(w*rel);float lanes=simd_sum(w);
    centre/=max(lanes,1.f);
    float3 ob=rel-centre;
    float total=simd_sum(w*o.valid),nb=simd_sum(w*o.hits);
    float np=total-nb;
    float t=clamp(simd_sum(w*o.depth)/max(nb,1.f),.015f,.995f);
    float3 dark=simd_sum(w*((1-t)*o.hits*ob+t*r*(a.X*o.dark.x+a.Y*o.dark.y)))/max(nb,1.f);
    float3 open=simd_sum(w*((1-t)*(o.valid-o.hits)*ob+t*r*(a.X*o.open.x+a.Y*o.open.y)))/max(np,1.f);
    float3 h=open-dark;
    h-=centre*(dot(centre,h)/max(1e-8f,dot(centre,centre)));
    float m=length(h);h/=max(m,1e-8f);
    float cut=dot(h,.5f*(open+dark));
    float2 d=(t*r)*float2(dot(h,a.X),dot(h,a.Y));
    float den=max(1e-7f,length(d));
    float u=((1-t)*dot(h,ob)-cut)/den;
    law.axis=d/den;law.offset=u;
    law.area=jointArea(u);
    float p=np/max(total,1.f);
    law.local=clamp(p+law.area-jointArea(-cut/den),0.f,1.f);
    float3 meanN=simd_sum(w*a.N)/max(lanes,1.f);
    bool similar=dot(a.N,meanN)>.96f&&length(ob)<.025f*a.dist&&
        dot(a.N,a.d)>r&&sign(dot(a.plane,a.V))*dot(a.plane,a.d)>r*length(a.plane);
    law.weight=float(lanes>=4&&nb>0&&np>0&&m>1e-7f&&den>1e-6f&&similar&&!a.inside);
    return law;
}
inline float3 jointResponse(instance_acceleration_structure scene,BeamReader g,SourceCap a,uint light){
    uint seed=sourceHash(g.jointPixel^(0x9125a133u*(1+light))^(SOURCE_SEED*0x74a31f69u));
    uint side=(g.jointPixel^(g.jointPixel/3840))&1u;
    JointObs o={};
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){
        float2 uv=jointUV(j,seed);float3 w;
        float3 seg=sourceSegment(a,dot(uv,uv),uv.x*a.X+uv.y*a.Y,w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
        float len=length(seg);o.valid++;
        if(len>.0006f){
            bool rev=JO_DIR==1||(JO_DIR==2&&(((g.jointPixel>>1)+j)&1u));
            float3 u=seg/len;
            ray path(rev?a.origin+seg:a.origin,rev?-u:u,rev?.0004f:.0002f,len-(rev?.0002f:.0004f));
            intersector<triangle_data,instancing> hit;
            hit.assume_geometry_type(geometry_type::triangle);
            hit.force_opacity(forced_opacity::opaque);
            hit.accept_any_intersection(JO_ANY!=0);
            auto z=hit.intersect(path,scene,255);
            if(z.type!=intersection_type::none){
                o.hits++;o.dark+=uv;o.depth+=rev?1-z.distance/len:z.distance/len;
                continue;
            }
        }
        o.open+=uv;
        o.sum+=sourceBRDF(a,w);
    }
    float3 value=o.sum/EMITTER_COUNT;
#if JO_FIT
    // Opposite checkerboard training excludes all own shifted sites.
    JointLaw left=jointFit(a,o,!side),right=jointFit(a,o,side);
    JointLaw f=side?left:right;
    if(f.weight>0){
        float3 b=sourceBRDF(a,a.k);
        float predicted=0;
        #pragma clang loop unroll(disable)
        for(uint j=0;j<EMITTER_COUNT;j++)predicted+=float(dot(f.axis,jointUV(j,seed))+f.offset>0);
        float residual=f.area-predicted/EMITTER_COUNT;
        float pooled=f.local-(o.valid-o.hits)/EMITTER_COUNT;
        value+=b*mix(residual,pooled,float(JO_SHRINK));
    }
#endif
    return value;
}
