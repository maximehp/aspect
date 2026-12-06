// For the outside-cap spiral s = t*c*(k + lambda*disk) - shift.
// Divide n.s > h by t*c > 0. Upper-bound (h+n.shift)/(t*c),
// subtract n.k and upper-bound division by lambda. One conservative
// half space remains on the fixed unit disk. Its precomputed bits
// undershoot after both slope and threshold quantization.
inline uint2 diskMask(device const uint2 *table,SourceCap a,float4 inv,float3 n,float h){
    float v=h+.0003f*dot(n,a.N);
    v=max(v*inv.x,v*inv.y)-dot(n,a.k);
    v=max(v*inv.z,v*inv.w);
    float2 u=float2(dot(n,a.X),dot(n,a.Y));
    float l=length(u);
    if(v>=l)return 0;
    if(v< -l)return uint2(~0u);
    float2 w=u/(abs(u.x)+abs(u.y));
    uint m=uint(clamp(floor(abs(w.x)*16+.5f),0.f,16.f));
    float2 p=copysign(float2(float(m),float(16-m))/16,w);
    float t=v/(abs(u.x)+abs(u.y))+length(w-p)+.00002f;
    int i=int(ceil(t*32))+32;
    if(i>=64)return 0;
    uint side=uint(w.x<0)+2*uint(w.y<0);
    return table[(side*17+m)*64+uint(max(i,0))];
}

// If all directed boundary edges turn strictly the same way around
// the candidate line, its winding number cannot vanish. Internal edges
// cancel in the signed sum of the projected triangular boundaries.
// At least one triangle meets the infinite line. A separate pair of
// axial bounds puts every possible intersection inside both trims.
inline uint2 chainCover(BeamReader g,SourceCap a,float r,uint batch,uint primitive,float3 hit,
                         thread uint &prior){
    device const float4 *b=reinterpret_cast<device const float4*>(g.atlas);
    device const float4 *p=b+2*as_type<uint>(b[1].w);
    uint links=as_type<uint>(p[0].x);
    if(!links)return 0;
    uint tri=g.b[batch].first/3+primitive;
    uint key=as_type<uint>(p[links+tri/4][tri%4]);
    if(!key||key==prior)return 0;
    prior=key;
    device const float4 *q=p+key;
    float3 o=a.origin-g.b[batch].d.offset.xyz;
    float3 lo=q[0].xyz-o,hi=q[1].xyz-o,D=a.d-.0003f*a.N;
    float d=a.dist,c=1-a.cap;
    float pad=1e-5f*(1+length(o)+length(a.origin)+length(lo)+length(hi)+d);
    if(!(d-r>8*pad&&c>.05f&&a.cap>1e-10f))return 0;
#if BIT_ECONOMIC
    // Decline a small patch relative to the source's apparent width.
    // This is an economic hypothesis. No skip follows from it.
    if(length(hi-lo)*d < .45f*r*length(lo+hi))return 0;
#endif
    float3 front=select(-hi,lo,D>=0),back=select(-lo,hi,D>=0);
    float3 room=select(float3(-INFINITY),abs(D)-back,front>.0002f+pad);
    uint axis=room.x>=max(room.y,room.z)?0:room.y>=room.z?1:2;
    float3 direction=0;direction[axis]=D[axis]>=0?1.f:-1.f;
    float depth=back[axis],clearance=room[axis];
    if(clearance<=r+.0004f+pad){
        float3 normal=q[2].xyz;
        float offset=dot(o,normal),z=dot(D,normal);
        float l=q[2].w-offset,h=q[3].w-offset;
        if(z<0){normal=-normal;float old=l;l=-h;h=-old;z=-z;}
        if(l>.0002f+pad&&z-h>clearance){direction=normal;depth=h;clearance=z-h;}
    }
    if(clearance+r<=.0004f+pad)return 0;
    float4 inv=1/float4((d-r)*c,d,sqrt(a.cap*(2-a.cap)),sqrt(2*a.cap)/c);
    device const uint2 *table=reinterpret_cast<device const uint2*>(p+as_type<uint>(p[0].y));
    uint2 mask=uint2(~0u);
    if(clearance<=r+.0004f+pad){
        mask=diskMask(table,a,inv,direction,depth+.0004f+pad);
    }
    uint n=as_type<uint>(q[0].w);
    float3 u=q[3].xyz;
    float sign=dot(cross(u-o,q[4].xyz-u),hit)>=0?1.f:-1.f;
    for(uint j=0;j<n&&any(mask!=0u);j++){
        float3 v=q[3+(j+1==n?0:j+1)].xyz,e=v-u;
        float3 w=sign*cross(u-o,e);
        float err=pad*(length(w)+(d+r)*(length(e)+length(u-o)));
        mask&=diskMask(table,a,inv,w,err);
        u=v;
    }
    return mask;
}

// Consume an actual required fallback query. The optical operation is
// unchanged. There are no probes, history entries or displaced directions.
inline uint2 firstSites(instance_acceleration_structure scene,BeamReader g,SourceCap a,float r,
                        thread const DomainMask &m,thread float3 &sum){
    uint2 skip=0;
    uint prior=0;
    for(uint j=0;j<2;j++){
        uint bit=1u<<j;
        if(skip.x&bit)continue;
        skip.x|=bit;
        float3 rule=emitterRule[j],w;
        float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
        if(m.size&&sampleSupport(0,m,s)==3)continue;
        float len=length(s);
        if(len>.0006f){
            intersector<triangle_data,instancing> pick;
            pick.assume_geometry_type(geometry_type::triangle);
            pick.force_opacity(forced_opacity::opaque);pick.accept_any_intersection(true);
            auto hit=pick.intersect(ray(a.origin,s/len,.0002f,len-.0004f),scene,255);
            if(hit.type!=intersection_type::none){
#if BIT_ECONOMIC
                // A second compile only follows a useful result. Avoid
                // spending the wave on a few isolated blocked lanes.
                if((!prior||popcount(skip.x)+popcount(skip.y)>=10)&&simd_sum(1u)>=8)
#endif
                {
                    uint batch=g.starts[hit.instance_id]+hit.geometry_id;
                    skip|=chainCover(g,a,r,batch,hit.primitive_id,s,prior);
                }
                continue;
            }
        }
        sum+=sourceBRDF(a,w);
    }
    return skip;
}
