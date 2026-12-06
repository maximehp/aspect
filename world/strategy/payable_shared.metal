// Discovery was paid once per receiver bundle. Reduce its active faces
// directly to the two sets consumed below, with no second BVH walk.
inline PositiveSupport tileSet(BeamReader g,SourceCap a,float r,uint light,DiskBank bank){
    PositiveSupport unknown={absent(),allLive()},u={};
    if(!g.domainId)return unknown;
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    uint base=as_type<uint>(b[0].x),i=g.domainId-1;
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    float3 o=a.origin,D=a.d-.0003f*a.N;
    if(any(abs(o-b[base+2*i].xyz)>b[base+2*i+1].xyz))return unknown;
    device const DomainCell &cell=reinterpret_cast<device const DomainCell*>(b+base+2*tiles)[light*tiles+i];
    uint count=cell.n;
    if(count<256)return unknown;
    // History can retire its own face and everything behind the
    // associated edge. The current, rebound anchor is mandatory.
    uint anchor=cell.reserved.z;
    for(uint i=0;i<count-256+uint(anchor!=0);i++){
        uint4 key;
        if(i==count-256)key=uint4(anchor,as_type<uint>(p[anchor+1].w),1,0);
        else key=cell.edge[i];
        if(key.z&0x80000000u)return unknown;
        float3 x=o-p[key.y].xyz;
        float pad=3e-6f*(1+length(x)+length(o)+length(D));
        PositiveSupport v=faceSet(p+key.x,x,D,r,pad,bank,a);
        addBits(u.dark,v.dark);addBits(u.possible,v.possible);
        if(liveCount(u.dark)==EMITTER_COUNT)break;
    }
    return u;
}
