// Verification only. Independent calls here do not contribute to counted
// rendering rays. All shadow endpoints and launch biases match World.
inline bool sectorHardware(instance_acceleration_structure scene,SourceCap a,float3 v){
    float len=length(v);
    if(len<=.0006f)return true;
    intersector<triangle_data,instancing> h;
    h.assume_geometry_type(geometry_type::triangle);
    h.force_opacity(forced_opacity::opaque);
    h.accept_any_intersection(true);
    return h.intersect(ray(a.origin,v/len,.0002f,len-.0004f),scene,255).type==intersection_type::none;
}
inline void vote(SourceCap a,uint bin,uint x,uint y,uint z){
    device atomic_uint *p=a.count+3*(bin-3584);
    if(x)atomic_fetch_add_explicit(p,x,memory_order_relaxed);
    if(y)atomic_fetch_add_explicit(p+1,y,memory_order_relaxed);
    if(z)atomic_fetch_add_explicit(p+2,z,memory_order_relaxed);
}
inline void additional(instance_acceleration_structure scene,BeamReader g,SourceCap a,
                       uint light,float3 D,float radius,thread const DomainMask &prefix){
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^as_type<uint>(a.origin.z)^light);
    if(seed&127)return;
    // What can be decided before producing source directions? Include
    // every sector that could meet the front cap at this specific launch.
    device const float4 *b=reinterpret_cast<device const float4 *>(g.atlas);
    uint base=as_type<uint>(b[0].x);
    device const DomainCell *cells=reinterpret_cast<device const DomainCell*>(b+base+2*tiles)+
        (SECTORS+1)*light*tiles+(g.domainId-1);
    uint pre=0,post=0,possible=0;
    for(uint k=0;k<SECTORS;k++){
        float4 cap=radius*sectorCap(k);
        float pad=2e-6f*(1+length(a.origin)+length(D));
        if(dot(D,cap.xyz)-length(D)*cap.w>(.0003f+pad)*radius-radius*radius+pad*(1+length(D)))continue;
        uint n=cells[(k+1)*tiles].n;
        uint raw=n==0?1:n==12?3:n<=10?2:0;
        DomainMask m={};
        uint shape=domainRead(g,light,a.origin,D+cap.xyz,cap.w,m,k+1);
        vote(a,3660+4*raw+shape,0,1,0);
        pre|=1u<<raw;post|=1u<<shape;++possible;
    }
    vote(a,3680+pre,possible,1,0);
    vote(a,3700+post,possible,1,0);
    for(uint j=0;j<64;j++){
        float2 uv=sourceSite(j,64,sourceHash(seed+254943u));
        float phi=uv.y*(2*M_PI_F);
        float3 w,v=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);
        uint k=sectorIndex(v-D);
        float4 cap=radius*sectorCap(k);
        DomainMask m={};
        uint shape=domainRead(g,light,a.origin,D+cap.xyz,cap.w,m,k+1);
        float pad=2e-6f*(1+length(a.origin)+length(D));
        uint answer=length(v-D-cap.xyz)+pad<cap.w?sampleSupport(shape,m,v):0;
        bool visible=sectorHardware(scene,a,v);
        if(sampleSupport(0,prefix,v)==3)vote(a,3650,visible,1,0);
        vote(a,3651+answer,answer&&visible!=(answer!=3),1,visible);
    }
}
