// Each direction cell stores upper bounds on the nearest reciprocal depth
// at four extrapolated corners, and a lower bound from opaque witnesses.
// See compiler/BEAMS.md for the proof and finite precision scope.
struct BeamCell {atomic_uint nearCorner[4],covered;};
#if BEAM_SIDE > 0
#ifdef BEAM_WITNESS
// Nominate one triangle by hardware traversal. Only a proof over the
// complete cell survives. A miss says nothing about clearance.
kernel void beamBuild(uint3 id [[thread_position_in_grid]],
 constant Frame &a [[buffer(0)]],device const Vertex *v [[buffer(1)]],
 device const uint *ix [[buffer(2)]],instance_acceleration_structure scene [[buffer(3)]],
 device float *cells [[buffer(4)]],device const uint *starts [[buffer(5)]],
 device const HitBatch *batches [[buffer(6)]]) {
    uint cell=(id.z*BEAM_SIDE+id.y)*BEAM_SIDE+id.x;
#ifdef BEAM_RESIDUAL
    // Edge and depth equations survive a failed whole-cell classification.
    // A zero plane disables the proposal, including any stale edge values.
    device float4 *eq=reinterpret_cast<device float4 *>(cells)+4*cell;
    eq[0]=float4(0);
#else
    device float &bound=cells[cell];
    bound=0;
#endif
    float3 origin=a.light[id.z/6].xyz;
    uint k=(id.z%6)/2,u=(k+1)%3,t=(k+2)%3;
    float3 d=0,rad=0;
    d[k]=id.z&1?-1.f:1.f;
    d[u]=(id.x+.5f)*(2.f/BEAM_SIDE)-1;
    d[t]=(id.y+.5f)*(2.f/BEAM_SIDE)-1;
    rad[u]=rad[t]=1.f/BEAM_SIDE;
    intersector<triangle_data,instancing> first;
    first.assume_geometry_type(geometry_type::triangle);
    auto hit=first.intersect(ray(origin,normalize(d),.0004f,INFINITY),scene,255);
    if(hit.type==intersection_type::none)return;
    device const HitBatch &batch=batches[starts[hit.instance_id]+hit.geometry_id];
    if(batch.d.mrc.z>=0)return;
    uint j=batch.first+3*hit.primitive_id;
    float3 p=float3(v[ix[j]].p),b=float3(v[ix[j+1]].p),c=float3(v[ix[j+2]].p);
    float3 n=cross(b-p,c-p);
    float3 o=batch.d.offset.xyz-origin;
    p+=o;b+=o;c+=o;
    float scale=max(1.f,max(length(o),length(max(abs(p),max(abs(b),abs(c))))));
    float pad=2.e-6f*scale;
    float norm=dot(abs(n),float3(1)),area=length(b-p)*length(c-p);
    float den=dot(n,p),margin=pad*norm+3.e-7f*area*scale;
    if(!(norm>1.e-5f*area&&abs(den)>2*margin))return;
    float orient=den>=0?1.f:-1.f;
    float3 e[3]={cross(p,b),cross(b,c),cross(c,p)};
#ifdef BEAM_RESIDUAL
    float center=orient*dot(n,d);
    float err=2.e-6f*norm+3.e-7f*area;
    float variation=dot(abs(n),rad)+err;
    // The nearest possible hit must also lie beyond the donor near plane.
    if(center<=variation||center+variation>=49.f*(abs(den)-margin))return;
    eq[0]=float4(orient*n,-err)/(abs(den)+margin);
    bool whole=true;
    for(uint i=0;i<3;i++){
        eq[1+i]=float4(orient*e[i],-4*pad*scale);
        whole=whole&&(orient*dot(e[i],d)>dot(abs(e[i]),rad)+4*pad*scale);
    }
    // Positive w carries the whole-cell minimum, usable even by a donor
    // with a rounded launch displaced slightly from the ideal lamp ray.
    if(whole)eq[0]=float4(0,0,0,(center-variation)/(abs(den)+margin));
#else
    for(int i=0;i<3;i++)
        if(!(orient*dot(e[i],d)>dot(abs(e[i]),rad)+4*pad*scale))return;
    // Reciprocal depth is affine. Require even the nearest possible
    // corner to clear the lamp exclusion. Store the farthest bound.
    float center=orient*dot(n,d);
    float variation=dot(abs(n),rad)+2.e-6f*norm+3.e-7f*area;
    if(center>variation&&center+variation<2400.f*(abs(den)-margin))
        bound=(center-variation)/(abs(den)+margin);
#endif
}
#else
kernel void beamBuild(uint2 id [[thread_position_in_grid]],uint lane [[thread_index_in_simdgroup]],constant uint &count [[buffer(5)]],
 constant Frame &a [[buffer(0)]],device const Vertex *v [[buffer(1)]],
 device const uint *ix [[buffer(2)]],constant float4 &placement [[buffer(3)]],
 device BeamCell *cells [[buffer(4)]]) {
    bool active=id.x<count;id.x=min(id.x,count-1);
    float3 o=placement.xyz-a.light[id.y].xyz;
    float3 p=float3(v[ix[3*id.x]].p),b=float3(v[ix[3*id.x+1]].p),c=float3(v[ix[3*id.x+2]].p);
    float3 n=cross(b-p,c-p);
    p+=o;b+=o;c+=o;
    float3 lo=min(p,min(b,c)),hi=max(p,max(b,c));
    float den=dot(n,p);
    float orient=den>=0?1.f:-1.f;
    float3 e0=orient*cross(p,b),e1=orient*cross(b,c),e2=orient*cross(c,p);
    float scale=max(1.f,max(length(o),max(length(lo),length(hi))));
    // Inflate triangle projection, directional tests and the plane envelope.
    float pad=2.e-6f*scale;
    float edgePad=4*pad*scale;
    float normalScale=dot(abs(n),float3(1));
    float areaScale=length(b-p)*length(c-p);
    float detPad=pad*normalScale+3.e-7f*areaScale*scale;
    bool regular=normalScale>1.e-5f*areaScale && abs(den)>detPad*2;
    n*=orient;den=abs(den);
    lo-=pad;hi+=pad;
    for(uint f=0;f<6;f++){
        uint k=f>>1,u=(k+1)%3,t=(k+2)%3;
        float signZ=f&1?-1.f:1.f;
        float zMax=f&1?-lo[k]:hi[k],zMin=f&1?-hi[k]:lo[k];

        float2 l=float2(lo[u],lo[t]),h=float2(hi[u],hi[t]);
        bool candidate=active&&zMax>0&&all(l<=zMax)&&all(h>=-zMax);
        if(!simd_any(candidate))continue;
        zMax=max(zMax,1.e-18f);
        float nearZ=max(zMin,1.e-18f);
        float2 mn=l/select(float2(zMax),float2(nearZ),l<0);
        float2 mx=h/select(float2(zMax),float2(nearZ),h>0);
        int2 bottom=int2(clamp((mn+1.f-1.e-5f)*(.5f*BEAM_SIDE),0.f,float(BEAM_SIDE-1)));
        int2 top=int2(clamp((mx+1.f+1.e-5f)*(.5f*BEAM_SIDE),0.f,float(BEAM_SIDE-1)));
        float3 dx=0,dy=0;dx[u]=2.f/BEAM_SIDE;dy[t]=2.f/BEAM_SIDE;
        float3 rad=(dx+dy)*.5f;
        float3 guard=float3(dot(abs(e0),rad),dot(abs(e1),rad),dot(abs(e2),rad))+edgePad;
        uint width=uint(top.x-bottom.x+1),work=candidate?width*uint(top.y-bottom.y+1):0;
        // Flatten long and short spans into one SIMD-wide pool. Every lane
        // must participate in shuffles, including padding in the last group.
#ifdef BEAM_SCALAR
        for(uint a0=0;a0<work;a0++){
            int i=bottom.x+int(a0%width),j=bottom.y+int(a0/width);
#else
        uint end=simd_prefix_inclusive_sum(work);
        uint total=simd_shuffle(end,31);
        for(uint base=0;base<total;base+=32){
            uint a0=min(base+lane,total-1);
            ushort src=0;
            for(ushort bit=16;bit;bit>>=1){
                ushort trial=src+bit;
                if(simd_shuffle(end,ushort(trial-1))<=a0)src=trial;
            }
            uint offset=a0-simd_shuffle(end-work,src);
            uint span=simd_shuffle(width,src);
            int2 btm=simd_shuffle(bottom,src);
            int i=btm.x+int(offset%span),j=btm.y+int(offset/span);
            float3 E0=simd_shuffle(e0,src),E1=simd_shuffle(e1,src),E2=simd_shuffle(e2,src);
            float3 bound=simd_shuffle(guard,src),normal=simd_shuffle(n,src);
            float D=simd_shuffle(den,src),epsilon=simd_shuffle(detPad,src);
            float z0=simd_shuffle(nearZ,src),norm=simd_shuffle(normalScale,src),area=simd_shuffle(areaScale,src);
            bool valid=simd_shuffle(uint(regular),src)!=0;
            if(base+lane>=total)continue;
            float3 e0=E0,e1=E1,e2=E2,guard=bound,n=normal;
            float den=D,detPad=epsilon,nearZ=z0,normalScale=norm,areaScale=area;
            bool regular=valid;
#endif
            float3 dir=0;dir[k]=signZ;
            dir[u]=(i+.5f)*(2.f/BEAM_SIDE)-1;
            dir[t]=(j+.5f)*(2.f/BEAM_SIDE)-1;
            float3 tests=float3(dot(e0,dir),dot(e1,dir),dot(e2,dir));
            if(regular&&any(tests< -guard))continue;
            device BeamCell &cell=cells[((id.y*6+f)*BEAM_SIDE+j)*BEAM_SIDE+i];
            float center=dot(n,dir),ax=dot(n,dx)*.5f,ay=dot(n,dy)*.5f;
            float4 numerator=center+float4(-ax,ax,-ax,ax)+float4(-ay,-ay,ay,ay);
            float4 upper=regular?max((numerator+(2.e-6f*normalScale+3.e-7f*areaScale))/(den-detPad),0.f):float4(1.f/nearZ);
            for(uint k0=0;k0<4;k0++)
                atomic_fetch_max_explicit(&cell.nearCorner[k0],upper[k0]>0?as_type<uint>(upper[k0]):0u,memory_order_relaxed);
            if(regular&&placement.w>0&&all(tests>guard)){
                float low=(center-abs(ax)-abs(ay)-(2.e-6f*normalScale+3.e-7f*areaScale))/(den+detPad);
                if(low>0&&all(upper<2400.f))
                    atomic_fetch_max_explicit(&cell.covered,as_type<uint>(low),memory_order_relaxed);
            }
        }
    }
}
#endif
#endif
#ifdef BEAM_RESIDUAL
// x bounds the reciprocal depth of every possible contact from above.
// y bounds that of one opaque contact from below. Neither implies an owner.
inline float2 beamInterval(device const uint *atlas,uint light,float3 d){
    float3 h=abs(d);
    uint k=h.x>=max(h.y,h.z)?0:h.y>=h.z?1:2;
    float3 dir=d/h[k];
    float2 uv=(float2(dir[(k+1)%3],dir[(k+2)%3])+1.f)*(.5f*BEAM_SIDE);
    uint2 ij=min(uint2(max(uv,0.f)),uint2(BEAM_SIDE-1));
    uint cell=((6*light+2*k+uint(d[k]<0))*BEAM_SIDE+ij.y)*BEAM_SIDE+ij.x;
#ifdef BEAM_WITNESS
    device const float4 *eq=reinterpret_cast<device const float4 *>(atlas)+4*cell;
    float4 plane=eq[0];
    float low=dot(plane,float4(dir,1));
    if(low>0&&plane.w<0){
        float4 q=float4(dir,1);
        if(min(dot(eq[1],q),min(dot(eq[2],q),dot(eq[3],q)))<=0)low=0;
    }
    return float2(0,max(low,0.f));
#else
    device const uint *c=atlas+5*cell;
    float2 t=saturate(uv-float2(ij));
    float upper=mix(mix(as_type<float>(c[0]),as_type<float>(c[1]),t.x),
                    mix(as_type<float>(c[2]),as_type<float>(c[3]),t.x),t.y);
    return float2(upper,as_type<float>(c[4]));
#endif
}
// The donor starts just before NEAR_Z rather than exactly at the lamp.
// Check that its whole forward half-line stays in this convex cone.
inline float2 donorInterval(device const uint *atlas,uint light,float3 offset,float3 w){
    float3 h=abs(w);
    uint k=h.x>=max(h.y,h.z)?0:h.y>=h.z?1:2;
    float signZ=w[k]<0?-1.f:1.f;
    float z=offset[k]*signZ;
    if(z<=0||z>=.0201f)return float2(.0002f,1.e20f);
    uint u=(k+1)%3,t=(k+2)%3;
    float2 uv=(float2(w[u],w[t])/h[k]+1.f)*(.5f*BEAM_SIDE);
    float2 start=(float2(offset[u],offset[t])/z+1.f)*(.5f*BEAM_SIDE);
    float2 ij=floor(uv);
    if(any(ij<0)||any(ij>=BEAM_SIDE)||any(min(uv,start)-ij<.0001f)||any(max(uv,start)-ij>.9999f))
        return float2(.0002f,1.e20f);
    uint cell=((6*light+2*k+uint(signZ<0))*BEAM_SIDE+uint(ij.y))*BEAM_SIDE+uint(ij.x);
#ifdef BEAM_WITNESS
    float low=as_type<float>(atlas[16*cell+3]);
    return float2(.0002f,low>0?(1.00002f/low-z)/h[k]:1.e20f);
#else
    device const uint *c=atlas+5*cell;
    float upper=as_type<float>(max(max(c[0],c[1]),max(c[2],c[3])));
    return float2(upper>0?max(.0002f,(.99998f/upper-z)/h[k]):.0002f,1.e20f);
#endif
}
#endif
struct BeamReader {
    device const uint *atlas;
    device const Vertex *v;
    device const uint *ix,*starts;
    device const HitBatch *b;
#ifdef BINARY_MESH
    instance_acceleration_structure binary;
#endif
#ifdef BEAM_CHECK
    device atomic_uint *audit;
#endif
// collective begin
#ifdef ARC_CLEAR
    bool primaryClear;
#endif
#ifdef ARC_MODE
    device float4 *arcStore;
    device atomic_uint *arcCount;
    uint arcTail;
    bool arcPrimary;
#endif
// collective end
#if SOURCE_METHOD>=23
    uint domainId;
#endif
};
inline bool beamCovered(BeamReader g,uint inst,uint geom,uint tri,float2 bc){
    device const HitBatch &b=g.b[g.starts[inst]+geom];
    if(b.d.mrc.z<0)return true;
    uint j=b.first+3*tri;
    float2 uv=float2(g.v[g.ix[j]].uv)*(1-bc.x-bc.y)+float2(g.v[g.ix[j+1]].uv)*bc.x+float2(g.v[g.ix[j+2]].uv)*bc.y;
    return !outsideDomain(uv,b.d.mrc.w)&&b.d.base.a*b.base.sample(tex,uv,level(0)).a>=b.d.mrc.z;
}
inline bool beamBlocked(instance_acceleration_structure scene,BeamReader g,ray r,bool masked){
#ifdef TURNS
    // A bounding box admits a solver. Only the physical root can block.
    intersection_params params;
    params.force_opacity(forced_opacity::non_opaque);
    intersection_query<triangle_data,instancing> q;
    q.reset(r,scene,255,params);
    while(q.next()){
        uint i=q.get_candidate_instance_id(),j=q.get_candidate_geometry_id(),k=q.get_candidate_primitive_id();
        device const HitBatch &b=g.b[g.starts[i]+j];
        if(b.d.mrc.w < -1){
            device const float4 *data=turnData(g.v,b.d.mrc.w);
#ifdef TURN_LEAVES
            TurnHit t=turnRange(data,r.origin-b.d.offset.xyz,r.direction,r.min_distance,r.max_distance,k,k+1);
#else
            TurnHit t=turnHit(data,r.origin-b.d.offset.xyz,r.direction,r.min_distance,r.max_distance);
#endif
            if(t.t>=r.min_distance&&t.t<=r.max_distance)return true;
        }else if(beamCovered(g,i,j,k,q.get_candidate_triangle_barycentric_coord()))return true;
    }
    return false;
#elif defined(MIXED_OPACITY) && !defined(OPAQUE_DONORS)
    // Hardware admits opaque primitives directly. Only cutouts need UVs.
    intersection_params params;
    params.assume_geometry_type(geometry_type::triangle);
    params.accept_any_intersection(true);
    intersection_query<triangle_data,instancing> q;
    q.reset(r,scene,255,params);
    while(q.next())
        if(beamCovered(g,q.get_candidate_instance_id(),q.get_candidate_geometry_id(),q.get_candidate_primitive_id(),q.get_candidate_triangle_barycentric_coord()))return true;
    return q.get_committed_intersection_type()!=intersection_type::none;
#else
    intersector<triangle_data,instancing> first;
    first.assume_geometry_type(geometry_type::triangle);
    first.accept_any_intersection(true);
#ifdef BEAM_SINGLE
    if(!masked)
#endif
    {
    auto h=first.intersect(r,scene,255);
    if(h.type==intersection_type::none)return false;
    if(!masked||beamCovered(g,h.instance_id,h.geometry_id,h.primitive_id,h.triangle_barycentric_coord))return true;
    }
    // A rejected nearest or arbitrary hit never licenses skipping coplanar owners.
    intersection_params params;
    params.assume_geometry_type(geometry_type::triangle);
    params.force_opacity(forced_opacity::non_opaque);
    intersection_query<triangle_data,instancing> q;
    q.reset(r,scene,255,params);
    while(q.next())
        if(beamCovered(g,q.get_candidate_instance_id(),q.get_candidate_geometry_id(),q.get_candidate_primitive_id(),q.get_candidate_triangle_barycentric_coord()))return true;
    return false;
#endif
}
inline float beamVisibility(instance_acceleration_structure scene,BeamReader g,constant Frame &a,
                            uint light,float3 p,float3 normal,bool onward){
    float3 origin=a.light[light].xyz,d=p+.0003f*normal-origin;
    float len=length(d);
    if(len<=.0006f)return 1;
    uint result=0; // partial, clear, blocked
    float start=.0004f;
#if BEAM_SIDE > 0
#ifdef BEAM_RESIDUAL
    float2 interval=beamInterval(g.atlas,light,d);
    float axial=max(abs(d.x),max(abs(d.y),abs(d.z)));
    float z=axial*(1.f-.0002f/len);
#ifndef BEAM_WITNESS
    if(interval.x*z<.99999f)result=1;
    else start=max(start,.99998f*len/(interval.x*axial));
#endif
    if(interval.y*z>1.00001f)result=2;
#else
    float3 h=abs(d);uint k=h.x>=max(h.y,h.z)?0:h.y>=h.z?1:2;
    float2 uv=(float2(d[(k+1)%3],d[(k+2)%3])/h[k]+1.f)*(.5f*BEAM_SIDE);
    uint2 ij=min(uint2(max(uv,0.f)),uint2(BEAM_SIDE-1));
    uint face=6*light+2*k+uint(d[k]<0);
    float z=h[k]*(1.f-.0002f/len);
#ifdef BEAM_WITNESS
    if(as_type<float>(g.atlas[(face*BEAM_SIDE+ij.y)*BEAM_SIDE+ij.x])*z>1.00001f)result=2;
#else
    float2 t=saturate(uv-float2(ij));
    device const uint *c=g.atlas+5*((face*BEAM_SIDE+ij.y)*BEAM_SIDE+ij.x);
    float upper=mix(mix(as_type<float>(c[0]),as_type<float>(c[1]),t.x),
                    mix(as_type<float>(c[2]),as_type<float>(c[3]),t.x),t.y);
    if(upper*z<.99999f)result=1;
    else if(as_type<float>(c[4])*z>1.00001f)result=2;
#endif
#endif
#endif
#ifndef BEAM_CHECK
    if(result)return result==1;
#endif
#ifdef BINARY_MESH
    ray segment(origin,d/len,start,len-.0002f);
    bool blocked=beamBlocked(g.binary,g,segment,false);
#ifdef BEAM_CHECK
    if(blocked!=beamBlocked(scene,g,segment,false))
        atomic_fetch_add_explicit(g.audit+3+6*uint(onward),1,memory_order_relaxed);
#endif
#else
    bool blocked=beamBlocked(scene,g,ray(origin,d/len,start,len-.0002f),a.features.w>0);
#endif
#ifdef BEAM_CHECK
    uint base=onward?6:0;
#if defined(MIXED_OPACITY) && BEAM_SIDE == 0 && !defined(BINARY_MESH)
    // Recheck exactly the same segment and descriptors, forcing every
    // candidate through the coverage predicate. Separate actual occlusion
    // differences from later owner, shading and rounding changes.
    intersection_params all;
    all.assume_geometry_type(geometry_type::triangle);
    all.force_opacity(forced_opacity::non_opaque);
    intersection_query<triangle_data,instancing> verify;
    verify.reset(ray(origin,d/len,start,len-.0002f),scene,255,all);
    bool hit=false;
    while(verify.next()){
        if(beamCovered(g,verify.get_candidate_instance_id(),verify.get_candidate_geometry_id(),
                       verify.get_candidate_primitive_id(),verify.get_candidate_triangle_barycentric_coord())){
            hit=true;
            break;
        }
    }
    if(hit!=blocked)atomic_fetch_add_explicit(g.audit+base+3,1,memory_order_relaxed);
#endif
#ifdef BEAM_RESIDUAL
    bool original=beamBlocked(scene,g,ray(origin,d/len,.0004f,len-.0002f),a.features.w>0);
    if(!result&&start>.0004f){
        atomic_fetch_add_explicit(g.audit+12+uint(onward),1,memory_order_relaxed);
        if(start>.5f*len)atomic_fetch_add_explicit(g.audit+14+uint(onward),1,memory_order_relaxed);
    }
    if(!result&&original!=blocked)atomic_fetch_add_explicit(g.audit+base+3,1,memory_order_relaxed);
    blocked=original;
#endif
    atomic_fetch_add_explicit(g.audit+base+result,1,memory_order_relaxed);
    if(result&&blocked!=(result==2))
        atomic_fetch_add_explicit(g.audit+base+3+result,1,memory_order_relaxed);
#endif
    return result?float(result==1):float(!blocked);
}

#ifdef BEAM_BATCH
// A fixed permutation changes lane coherence while preserving every segment.
// Each consecutive group of 32 samples one short chord of a real triangle.
// Store receiver positions separately so query timing excludes generation.
kernel void beamEndpoints(uint i [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 device const Vertex *v [[buffer(1)]],device const uint *ix [[buffer(2)]],
 device const HitBatch *batch [[buffer(3)]],device const uint *sizes [[buffer(4)]],
 constant uint &n [[buffer(5)]],device float4 *points [[buffer(6)]]) {
    uint g=i>>5;
    uint b=((g*2654435761u)>>4)%n;
    uint j=batch[b].first+3*(((g*2246822519u)>>4)%sizes[b]);
    float3 p=float3(v[ix[j]].p),q=float3(v[ix[j+1]].p),r=float3(v[ix[j+2]].p);
    float t=.2f+float(i&31)/128.f;
    float3 pos=p+(q-p)*t+(r-p)*.3f+batch[b].d.offset.xyz;
    uint light=g%a.lightCount;
    float3 d=a.light[light].xyz-pos;
    points[i]=float4(pos+d*(.0003f/max(length(d),.001f)),float(light));
}
kernel void beamBatch(uint i [[thread_position_in_grid]],constant Frame &a [[buffer(0)]],
 device const Vertex *v [[buffer(1)]],device const uint *ix [[buffer(2)]],
 instance_acceleration_structure scene [[buffer(3)]],device const uint *atlas [[buffer(4)]],
 device const uint *starts [[buffer(5)]],device const HitBatch *batch [[buffer(6)]],
 device const float4 *points [[buffer(7)]],device uint *output [[buffer(8)]],
 constant uint &shuffle [[buffer(9)]]) {
    uint j=shuffle?(i*2654435761u)&1048575u:i;
    float4 p=points[j];
    BeamReader g={atlas,v,ix,starts,batch
#ifdef BINARY_MESH
        ,scene
#endif
    };
    output[j]=uint(beamVisibility(scene,g,a,uint(p.w),p.xyz,float3(0),false));
}
#endif
