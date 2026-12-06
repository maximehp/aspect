// Offline attribution only. Resume exactly at the first rejected leaf.
// Compare the same candidate union over the tile and at the true launch.
// Keep per-sector multiplicity and an approximate plane family test.
struct Cause {
    uint group[4],full,count[32],key[32],different;
};
inline void addCause(thread Cause &c,device const float4 *p,float3 x,float3 D,
                     float3 B,float r,float pad,float3 shift,uint live){
    uint maybe=0,hit=0;
    walkFace(p,x,D,B,r,pad,maybe,hit);
    c.full|=hit;
    maybe&=live;
    if(!maybe)return;
    float3 n=normalize(cross(p[1].xyz-p[0].xyz,p[2].xyz-p[0].xyz));
    uint axis=abs(n.x)>abs(n.y)?0:1;
    if(abs(n.z)>abs(n[axis]))axis=2;
    if(n[axis]<0)n=-n;
    float h=dot(n,p[0].xyz-x);
    uint type=uint(abs(h)<=dot(abs(n),B)+pad+.0002f)+2*uint(abs(dot(n,D)-h)<=r+pad+.0004f);
    c.group[type]|=maybe;
    int4 grid=int4(round(float4(n,dot(n,p[0].xyz+shift))*10000));
    uint key=sourceHash(as_type<uint>(grid.x)^sourceHash(as_type<uint>(grid.y)^sourceHash(as_type<uint>(grid.z)^sourceHash(as_type<uint>(grid.w)))));
    while(maybe){
        uint j=ctz(maybe);maybe&=maybe-1;
        if(!c.count[j])c.key[j]=key;
        else if(c.key[j]!=key)c.different|=1u<<j;
        c.count[j]++;
    }
}
inline void summarize(SourceCap a,uint base,thread Cause &c,uint live){
    uint unknown=0;
    for(uint t=0;t<4;t++)unknown|=c.group[t];
    unknown&=live&~c.full;
    tally(a,base,popcount(unknown),popcount(live&c.full));
    for(uint t=0;t<4;t++){
        uint only=unknown;
        for(uint j=0;j<4;j++)if(j!=t)only&=~c.group[j];
        tally(a,base+1+t,popcount(unknown&c.group[t]),popcount(only));
    }
    uint hist[4]={};
    for(uint j=0;j<32;j++)if(unknown&(1u<<j)){
        uint n=c.count[j];hist[n==1?0:n<=4?1:n<=8?2:3]++;
    }
    tally(a,base+5,hist[0],hist[1]);tally(a,base+6,hist[2],hist[3]);
    tally(a,base+7,popcount(unknown&c.different),popcount(unknown&~c.different));
}
inline void cause(instance_acceleration_structure scene,BeamReader g,SourceCap a,uint light,float3 D,float r){
    uint seed=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^as_type<uint>(a.origin.z)^light);
    if(seed&1023)return;
    device const float4 *b=reinterpret_cast<device const float4 *>(g.atlas);
    uint end=as_type<uint>(b[1].w),base=as_type<uint>(b[0].x);
    device const float4 *p=b+2*end;
    device const DomainCell &cell=reinterpret_cast<device const DomainCell*>(b+base+2*tiles)[light*tiles+g.domainId-1];
    if((cell.reserved.x|cell.reserved.y)!=~0u)return;
    float3 X=b[base+2*(g.domainId-1)].xyz,B=b[base+2*(g.domainId-1)+1].xyz;
    float3 T=cell.direction.xyz,l=T-r-cell.direction.w,h=T+r+cell.direction.w;
    float pad=cell.direction.w,pointPad=2e-6f*(1+length(a.origin)+length(D));
    uint i=cell.h0,resume=cell.h1,stop=cell.reserved.z,group=cell.reserved.w,visits=cell.held-1;
    uint live=~walkPositive(r*r-(.0003f+pointPad)*r-pointPad*(1+length(D)),D*r);
    Cause tile={},point={};
    uint faces=0;bool blocked=false;
    while(true){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;continue;}
        if(++visits>640)break;
        float4 low=b[2*i],high=b[2*i+1];
        uint next=as_type<uint>(low.w),ptr=as_type<uint>(high.w);
        float3 shift=resume?p[group].xyz:float3(0),x=X-shift;
        if(!domainBox(low.xyz-x-B-pad,high.xyz-x+B+pad,l,h)){i=next;continue;}
        if(ptr&0x80000000u){
            group=ptr&0x7fffffffu;
            resume=next;i=as_type<uint>(p[group].w);stop=as_type<uint>(b[2*i].w);continue;
        }
        if(ptr&0x40000000u){
            uint state=causeOutline(p,ptr&0x3fffffffu,group,x,T,low.xyz-x,high.xyz-x,B,r,pad);
            if(state==2){blocked=true;break;}
            if(state==1){i=next;continue;}
            ++i;continue;
        }
        if(ptr){
            uint k=domainCompileFace(p+ptr,x,T,B,r,pad);
            if(k==2){blocked=true;break;}
            if(k){
                ++faces;
                addCause(tile,p+ptr,x,T,B,r,pad,shift,live);
                addCause(point,p+ptr,a.origin-shift,D,0,r,pointPad,shift,live);
            }
        }
        ++i;
    }
    tally(a,50,visits>640,blocked);
    if(visits>640||blocked)return;
    tally(a,51,popcount(live),faces);
    summarize(a,16,tile,live);summarize(a,24,point,live);
    intersector<triangle_data,instancing> rayQuery;
    rayQuery.assume_geometry_type(geometry_type::triangle);
    rayQuery.force_opacity(forced_opacity::opaque);
    uint3 ids[64];uint distinct=0,instances=0,dark=0;
    for(uint j=0;j<64;j++){
        float2 uv=sourceSite(j,64,sourceHash(seed+254943u));
        float phi=uv.y*(2*M_PI_F);
        float3 w,v=sourceSegment(a,uv.x,sqrt(uv.x)*(cos(phi)*a.X+sin(phi)*a.Y),w);
        float len=length(v);
        if(len<=.0006f)continue;
        auto hit=rayQuery.intersect(ray(a.origin,v/len,.0002f,len-.0004f),scene,255);
        if(hit.type==intersection_type::none)continue;
        dark++;
        uint3 id=uint3(hit.instance_id,hit.geometry_id,hit.primitive_id);
        bool same=false,seen=false;
        for(uint k=0;k<distinct;k++){same|=all(id==ids[k]);seen|=id.x==ids[k].x;}
        if(!same)ids[distinct++]=id;
        instances+=!seen;
    }
    tally(a,52,distinct,instances);
    tally(a,53,distinct>1,instances>1);
    tally(a,54,dark,dark>0&&dark<64);
}
